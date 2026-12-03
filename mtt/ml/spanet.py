# coding: utf-8
# SPANet - Alex

"""
SPANet jet assignment for the semileptonic ttbar reconstruction (resolved regime).

Follows the pattern of the topmass analysis (uhh-cms/topmass, branch dev_Hartmut,
`alljets/ml/spanet.py`):

  * `train` only writes the SPANet training file (h5) for one fold,
  * the network is trained outside of columnflow with SPANet and exported to ONNX,
  * `evaluate` loads the ONNX networks, takes the SPANet jet assignment and computes the
    ttbar observables (`TTbarSPANet.*`) plus the raw SPANet outputs (`SPANet.*`).

The h5 layout matches `SPANet/event_files/semi_leptonic_ttbar.yaml`, see
`mtt.production.ttbar_reco_uic_spanet` for the input definitions and
docs/spanet_reconstruction.md for the full workflow.
"""

from __future__ import annotations

import os
import re
from typing import Any

import law
import order as od

from columnflow.ml import MLModel
from columnflow.util import maybe_import, dev_sandbox
from columnflow.columnar_util import Route, set_ak_column, EMPTY_FLOAT
from law.target.file import get_path

from mtt.production.util import lv_mass
from mtt.production.ttbar_reco_uic_spanet import (
    SPANET_MOMENTA_FEATURES, SPANET_MET_FEATURES, SPANET_LOG_FEATURES, SPANET_LEPTON_SLOT,
    SPANET_REGRESSIONS, TTBAR_OBSERVABLE_NAMES,
    spanet_jets, spanet_momenta, spanet_met, spanet_targets_to_slots,
    ttbar_observables, lepton_charge_from_events,
)

ak = maybe_import("awkward")
np = maybe_import("numpy")
h5py = maybe_import("h5py")
onnxruntime = maybe_import("onnxruntime")

logger = law.logger.get_logger(__name__)


# collection names of the evaluation output
RECO_COLLECTION = "TTbarSPANet"
RAW_COLLECTION = "SPANet"

# extra reco columns built with the SPANet-regressed neutrino
REG_OBSERVABLE_NAMES = (
    [f"top_lep_reg_{var}" for var in ("pt", "eta", "phi", "mass")] +
    [f"reg_{var}" for var in ("pt", "eta", "phi", "mass")]
)

# raw SPANet outputs and truth comparison
RAW_INT_COLUMNS = [
    # assigned Momenta slots (jets at 1..max_njets, lepton at 0), -1 if not assigned
    "ht_b", "ht_q1", "ht_q2", "lt_b", "lt_l",
    # 0: unmatched (no complete truth), 1: wrong, 2: correct (q1/q2 may be swapped)
    "ht_correct", "lt_correct", "is_correct",
    # same truth comparison for the chi2 assignment (TTbar.jet_idxs_had/lep)
    "chi2_ht_correct", "chi2_lt_correct", "chi2_is_correct",
    # number of b-tagged jets among the hadronic / leptonic assignment
    "n_bjet_had", "n_bjet_lep",
]
RAW_FLOAT_COLUMNS = [
    "ht_assignment_prob", "lt_assignment_prob",
    "ht_detection_prob", "lt_detection_prob",
    "nu_reg_px", "nu_reg_py", "nu_reg_pz",
]
RAW_BOOL_COLUMNS = ["is_evaluated"]


class SPANetSemiLep(MLModel):
    """
    SPANet assignment of the jets of semileptonic ttbar decays (resolved regime only).

    Parameters (via `--ml-model-settings`):

      - *max_njets*: number of AK4 jets fed to SPANet (default 10); changes the h5 layout
      - *partial_events*: also write events with only some partons matched (default True)
      - *onnx_dir*: directory holding `spanet_f{fold}of{folds}.onnx`
        (default `$MTT_BASE/data/spanet`); not significant for output paths
      - *onnx_file*: single ONNX file used for all folds (testing); not significant
      - *m_top*: top mass used to choose the neutrino candidate (default 172.5)
      - *batch_size*: number of events per ONNX inference call (default 5000); not significant
    """

    # SPANet feature transforms are done by the network except for `log_normalize`
    # features, whose log(1 + x) must be applied by hand unless the ONNX was exported with
    # `--input-log-transform`
    insignificant_parameters = {"onnx_dir", "onnx_file", "batch_size", "input_log_transform"}

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

        params = self.parameters
        self.max_njets = int(params.get("max_njets", 10))
        self.partial_events = law.util.flag_to_bool(params.get("partial_events", True))
        self.onnx_dir = params.get("onnx_dir", "$MTT_BASE/data/spanet")
        self.onnx_file = params.get("onnx_file", None)
        self.m_top = float(params.get("m_top", 172.5))
        self.batch_size = int(params.get("batch_size", 5000))
        # True if the ONNX already contains the log transform (exported with --input-log-transform)
        self.input_log_transform = law.util.flag_to_bool(params.get("input_log_transform", False))

    #
    # parameters / naming
    #

    def parameter_pairs(self, only_significant: bool = False) -> list[tuple[str, Any]]:
        # the ONNX location only selects the networks used in evaluate and must not change
        # the output paths
        pairs = super().parameter_pairs(only_significant=only_significant)
        if only_significant:
            pairs = [(name, value) for name, value in pairs if name not in self.insignificant_parameters]
        return pairs

    @property
    def parameters_repr(self) -> str:
        # no hash at all if only insignificant parameters are set
        if not self.parameter_pairs(only_significant=True):
            return ""
        return super().parameters_repr

    #
    # columns and variables
    #

    def setup(self) -> None:
        # add plotting variables for the produced columns once per config
        tag = f"{self.cls_name}_variables_added"
        if self.config_inst.has_tag(tag):
            return

        def add(name, expression, binning, x_title, unit="1", null_value=EMPTY_FLOAT):
            if self.config_inst.has_variable(name):
                return
            self.config_inst.add_variable(
                name=name,
                expression=expression,
                binning=binning,
                unit=unit,
                x_title=x_title,
                null_value=null_value,
            )

        reco = RECO_COLLECTION
        raw = RAW_COLLECTION
        add("spanet_ttbar_mass", f"{reco}.mass", (100, 400, 4400), r"$m({t}\overline{t})^{SPANet}$", "GeV")
        add("spanet_ttbar_mass_1k", f"{reco}.mass", (14, 300, 1000), r"$m({t}\overline{t})^{SPANet}$", "GeV")
        add("spanet_ttbar_reg_mass", f"{reco}.reg_mass", (100, 400, 4400),
            r"$m({t}\overline{t})^{SPANet, reg. \nu}$", "GeV")
        add("spanet_top_had_mass", f"{reco}.top_had_mass", (50, 0, 500), r"$m(t_{had})^{SPANet}$", "GeV")
        add("spanet_top_lep_mass", f"{reco}.top_lep_mass", (50, 0, 500), r"$m(t_{lep})^{SPANet}$", "GeV")
        add("spanet_top_lep_reg_mass", f"{reco}.top_lep_reg_mass", (50, 0, 500),
            r"$m(t_{lep})^{SPANet, reg. \nu}$", "GeV")
        add("spanet_cos_theta_star", f"{reco}.cos_theta_star", (100, -1, 1), r"${cos}(\theta^{*})^{SPANet}$")
        add("spanet_abs_cos_theta_star", f"{reco}.abs_cos_theta_star", (50, 0, 1),
            r"$|{cos}(\theta^{*})|^{SPANet}$")
        add("spanet_delta_y", f"{reco}.delta_y", (50, -2.5, 2.5), r"$\Delta|y|^{SPANet}$")
        add("spanet_tanh_y", f"{reco}.tanh_y", (50, -1, 1), r"$\tanh(\Delta|y|)^{SPANet}$")
        add("spanet_cos_phi", f"{reco}.cos_phi", (50, -1, 1), r"${cos}(\varphi)^{SPANet}$")
        add("spanet_cos_phi_tilde", f"{reco}.cos_phi_tilde", (50, -1, 1), r"${cos}(\tilde{\varphi})^{SPANet}$")
        add("spanet_ht_assignment_prob", f"{raw}.ht_assignment_prob", (20, 0, 1),
            r"SPANet $t_{had}$ assignment prob.", null_value=-1)
        add("spanet_lt_assignment_prob", f"{raw}.lt_assignment_prob", (20, 0, 1),
            r"SPANet $t_{lep}$ assignment prob.", null_value=-1)
        add("spanet_ht_detection_prob", f"{raw}.ht_detection_prob", (20, 0, 1),
            r"SPANet $t_{had}$ detection prob.", null_value=-1)
        add("spanet_is_correct", f"{raw}.is_correct", (4, -1.5, 2.5),
            "SPANet assignment (0: unmatched, 1: wrong, 2: correct)", null_value=-1)
        add("spanet_chi2_is_correct", f"{raw}.chi2_is_correct", (4, -1.5, 2.5),
            r"$\chi^2$ assignment (0: unmatched, 1: wrong, 2: correct)", null_value=-1)

        self.config_inst.add_tag(tag)

    def sandbox(self, task: law.Task) -> str:
        return dev_sandbox("bash::$MTT_BASE/sandboxes/venv_spanet.sh")

    def datasets(self, config_inst: od.Config) -> set[od.Dataset]:
        return {config_inst.get_dataset("tt_sl_powheg")}

    def training_producers(self, analysis_inst: od.Analysis, requested_producers) -> list[str]:
        # `default` provides Lepton/NeutrinoCandidates/TTbar (chi2), `uic_spanet` the truth targets
        return ["default", "uic_spanet"]

    def uses(self, config_inst: od.Config) -> set[Route | str]:
        return {
            "channel_id",
            "Jet.pt", "Jet.eta", "Jet.phi", "Jet.mass",
            "BJet.pt", "BJet.eta", "BJet.phi", "BJet.mass",
            "Lepton.pt", "Lepton.eta", "Lepton.phi", "Lepton.mass",
            "Electron.charge", "Muon.charge",
            "PuppiMET.pt", "PuppiMET.phi",
            "NeutrinoCandidates.pt", "NeutrinoCandidates.eta",
            "NeutrinoCandidates.phi", "NeutrinoCandidates.mass",
            "FatJetTopTagDeltaRLepton.pt",
            "TTbar.jet_idxs_had", "TTbar.jet_idxs_lep",
            "SPANetTarget.*",
        }

    def produces(self, config_inst: od.Config) -> set[Route | str]:
        return (
            {f"{RECO_COLLECTION}.{name}" for name in TTBAR_OBSERVABLE_NAMES + REG_OBSERVABLE_NAMES} |
            {f"{RAW_COLLECTION}.{name}" for name in RAW_INT_COLUMNS + RAW_FLOAT_COLUMNS + RAW_BOOL_COLUMNS}
        )

    #
    # training: write the SPANet h5 file
    #

    def requires(self, task: law.Task) -> dict[str, Any]:
        """
        Merged ML events of the training folds. `mtt.columnflow_patches` replaces
        `MLTraining.requires` so that only the model requirements remain, hence the events are
        requested here (same as in the unpatched columnflow task: all folds for the workflow,
        all folds != branch for a branch).
        """
        from columnflow.tasks.ml import MergeMLEvents

        branch = getattr(task, "branch", -1)
        is_workflow = branch is None or branch < 0
        extra = {"tree_index": -1} if is_workflow else {}
        return {
            "events": {
                config_inst.name: {
                    dataset_inst.name: [
                        MergeMLEvents.req(
                            task,
                            config=config_inst.name,
                            dataset=dataset_inst.name,
                            fold=fold,
                            **extra,
                        )
                        for fold in range(self.folds)
                        if is_workflow or fold != branch
                    ]
                    for dataset_inst in dataset_insts
                }
                for config_inst, dataset_insts in self.used_datasets.items()
            },
        }

    def output(self, task: law.Task) -> law.FileSystemDirectoryTarget:
        # branch b trains on all folds != b, i.e. its network must be applied to fold b
        return task.target(f"spanet_f{task.branch}of{self.folds}", dir=True)

    @staticmethod
    def _is_resolved(events: ak.Array) -> np.ndarray:
        return ak.to_numpy(ak.num(events.FatJetTopTagDeltaRLepton.pt, axis=1) == 0)

    def _build_inputs(
        self,
        events: ak.Array,
    ) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], ak.Array, ak.Array]:
        """Raw SPANet input features (as stored in the h5 file) plus the jets used."""
        jet, jet_is_b = spanet_jets(events, self.max_njets)
        momenta = spanet_momenta(jet, jet_is_b, events.Lepton, events.channel_id, self.max_njets)
        met = spanet_met(events.PuppiMET.pt, events.PuppiMET.phi)
        return momenta, met, jet, jet_is_b

    def _targets(self, events: ak.Array) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
        """Truth targets as `Momenta` slots (-1 if unmatched) and neutrino regressions (NaN if missing)."""
        t = events.SPANetTarget
        targets = {
            "ht/b": spanet_targets_to_slots(t.jet_b_had, self.max_njets),
            "ht/q1": spanet_targets_to_slots(t.jet_q1, self.max_njets),
            "ht/q2": spanet_targets_to_slots(t.jet_q2, self.max_njets),
            "lt/b": spanet_targets_to_slots(t.jet_b_lep, self.max_njets),
            "lt/l": np.where(ak.to_numpy(t.lepton_matched), SPANET_LEPTON_SLOT, -1).astype(np.int64),
        }
        regressions = {}
        for h5_name, col in SPANET_REGRESSIONS.items():
            value = ak.to_numpy(t[col]).astype(np.float32)
            regressions[h5_name] = np.where(value == EMPTY_FLOAT, np.nan, value).astype(np.float32)
        return targets, regressions

    def _create_h5_datasets(self, fout: h5py.File) -> dict[str, h5py.Dataset]:
        chunk = 1000

        def create(path, shape, dtype):
            return fout.create_dataset(
                path, (0,) + shape, dtype=dtype, maxshape=(None,) + shape, chunks=(chunk,) + shape,
            )

        n_slots = self.max_njets + 1
        ds = {"INPUTS/Momenta/MASK": create("INPUTS/Momenta/MASK", (n_slots,), "?")}
        for name in SPANET_MOMENTA_FEATURES:
            ds[f"INPUTS/Momenta/{name}"] = create(f"INPUTS/Momenta/{name}", (n_slots,), "f4")
        for name in SPANET_MET_FEATURES:
            ds[f"INPUTS/Met/{name}"] = create(f"INPUTS/Met/{name}", (), "f4")
        for name in ("ht/b", "ht/q1", "ht/q2", "lt/b", "lt/l"):
            ds[f"TARGETS/{name}"] = create(f"TARGETS/{name}", (), "i8")
        for name in SPANET_REGRESSIONS:
            ds[f"REGRESSIONS/EVENT/{name}"] = create(f"REGRESSIONS/EVENT/{name}", (), "f4")
        return ds

    def train(
        self,
        task: law.Task,
        input: dict[str, Any],
        output: law.FileSystemDirectoryTarget,
    ) -> None:
        output.makedirs()
        h5_target = output.child("train.h5", type="f")

        stats = {"all": 0, "resolved": 0, "written": 0, "complete": 0, "ht_complete": 0, "lt_complete": 0}
        index = 0
        with h5py.File(get_path(h5_target), "w") as fout:
            h5_datasets = self._create_h5_datasets(fout)

            # events come via the model requirements (patched MLTraining) or, without the
            # patch, via the standard "events" requirement
            event_inputs = input["model"]["events"] if "events" in input.get("model", {}) else input["events"]
            for dataset_inputs in event_inputs[self.config_inst.name].values():
                for inp in dataset_inputs:
                    events = ak.from_parquet(get_path(inp["mlevents"]))
                    stats["all"] += len(events)

                    momenta, met, _, _ = self._build_inputs(events)
                    targets, regressions = self._targets(events)

                    ht_complete = (targets["ht/b"] >= 0) & (targets["ht/q1"] >= 0) & (targets["ht/q2"] >= 0)
                    lt_complete = (targets["lt/b"] >= 0) & (targets["lt/l"] >= 0)
                    complete = ht_complete & lt_complete
                    any_matched = np.any(np.stack([t >= 0 for t in targets.values()], axis=1), axis=1)

                    resolved = self._is_resolved(events) & momenta["MASK"][:, SPANET_LEPTON_SLOT]
                    keep = resolved & (any_matched if self.partial_events else complete)

                    stats["resolved"] += int(np.sum(resolved))
                    stats["written"] += int(np.sum(keep))
                    stats["complete"] += int(np.sum(keep & complete))
                    stats["ht_complete"] += int(np.sum(keep & ht_complete))
                    stats["lt_complete"] += int(np.sum(keep & lt_complete))

                    n_keep = int(np.sum(keep))
                    if not n_keep:
                        continue

                    values = {f"INPUTS/Momenta/{name}": arr[keep] for name, arr in momenta.items()}
                    values.update({f"INPUTS/Met/{name}": arr[keep] for name, arr in met.items()})
                    values.update({f"TARGETS/{name}": arr[keep] for name, arr in targets.items()})
                    values.update({f"REGRESSIONS/EVENT/{name}": arr[keep] for name, arr in regressions.items()})

                    for path, ds in h5_datasets.items():
                        ds.resize(index + n_keep, axis=0)
                        ds[index:index + n_keep] = values[path]
                    index += n_keep

        task.publish_message(
            f"wrote {stats['written']} events to {h5_target.abspath} "
            f"(all: {stats['all']}, resolved: {stats['resolved']}, complete: {stats['complete']}, "
            f"ht complete: {stats['ht_complete']}, lt complete: {stats['lt_complete']})",
        )

    #
    # evaluation: run the ONNX networks
    #

    def onnx_path(self, fold: int) -> str:
        if self.onnx_file:
            return os.path.expandvars(os.path.expanduser(self.onnx_file))
        return os.path.join(
            os.path.expandvars(os.path.expanduser(self.onnx_dir)),
            f"spanet_f{fold}of{self.folds}.onnx",
        )

    def open_model(self, target: law.FileSystemDirectoryTarget) -> dict[str, Any]:
        m = re.match(r"^spanet_f(\d+)of(\d+)$", target.basename)
        if not m:
            raise ValueError(f"cannot infer fold from training output {target.abspath}")
        fold = int(m.group(1))
        path = self.onnx_path(fold)
        if not os.path.exists(path):
            raise FileNotFoundError(
                f"ONNX network for fold {fold} not found at {path}; train SPANet on "
                f"{target.child('train.h5', type='f').abspath} and export it there "
                "(see docs/spanet_reconstruction.md)",
            )
        session = onnxruntime.InferenceSession(path, providers=["CPUExecutionProvider"])
        input_names = [i.name for i in session.get_inputs()]
        output_names = [o.name for o in session.get_outputs()]
        logger.info(f"{self.cls_name}: fold {fold} uses {path}")
        logger.debug(f"{self.cls_name}: ONNX inputs {input_names}, outputs {output_names}")
        expected = {"Momenta_data", "Momenta_mask", "Met_data", "Met_mask"}
        if set(input_names) != expected:
            raise ValueError(f"unexpected ONNX inputs {input_names} in {path}, expected {sorted(expected)}")
        return {"session": session, "fold": fold, "path": path, "outputs": output_names}

    def _network_inputs(self, momenta: dict[str, np.ndarray], met: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
        """Stack the raw features into the ONNX inputs, applying log(1 + x) where needed."""
        def transform(source, name, arr):
            if not self.input_log_transform and name in SPANET_LOG_FEATURES[source]:
                return np.log1p(np.maximum(arr, 0.0))
            return arr

        mask = momenta["MASK"]
        momenta_data = np.stack(
            [transform("Momenta", name, momenta[name]) for name in SPANET_MOMENTA_FEATURES],
            axis=-1,
        ).astype(np.float32)
        momenta_data = momenta_data * mask[..., np.newaxis]
        met_data = np.stack(
            [transform("Met", name, met[name]) for name in SPANET_MET_FEATURES],
            axis=-1,
        ).astype(np.float32)[:, np.newaxis, :]
        return {
            "Momenta_data": np.ascontiguousarray(momenta_data),
            "Momenta_mask": np.ascontiguousarray(mask.astype(bool)),
            "Met_data": np.ascontiguousarray(met_data),
            "Met_mask": np.ones((len(met_data), 1), dtype=bool),
        }

    def _run_inference(self, model: dict[str, Any], inputs: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
        """
        Run one ONNX network in batches and extract the assignment. Returns per-event arrays:
        ht (n, 3) and lt (n, 2) Momenta slots, assignment and detection probabilities, and
        the regressed neutrino momentum components.
        """
        from mtt.ml.spanet_prediction_selection import extract_predictions

        session = model["session"]
        names = model["outputs"]

        def find(pattern):
            matches = [i for i, name in enumerate(names) if re.search(pattern, name)]
            return matches[0] if matches else None

        i_ht_assign = find(r"^ht_assignment_(log_)?probability$")
        i_lt_assign = find(r"^lt_assignment_(log_)?probability$")
        i_ht_det = find(r"^ht_detection_(log_)?probability$")
        i_lt_det = find(r"^lt_detection_(log_)?probability$")
        i_nu = {comp: find(rf"neutrino_{comp}$") for comp in ("px", "py", "pz")}
        if i_ht_assign is None or i_lt_assign is None:
            raise ValueError(f"ONNX outputs {names} lack the ht/lt assignment probabilities")
        log_probs = "log_probability" in names[i_ht_assign]

        n = len(inputs["Momenta_data"])
        out = {
            "ht": np.full((n, 3), -1, dtype=np.int64),
            "lt": np.full((n, 2), -1, dtype=np.int64),
            "ht_assignment_prob": np.full(n, -1, dtype=np.float32),
            "lt_assignment_prob": np.full(n, -1, dtype=np.float32),
            "ht_detection_prob": np.full(n, -1, dtype=np.float32),
            "lt_detection_prob": np.full(n, -1, dtype=np.float32),
            **{f"nu_reg_{comp}": np.full(n, np.nan, dtype=np.float32) for comp in ("px", "py", "pz")},
        }

        for start in range(0, n, self.batch_size):
            sl = slice(start, min(start + self.batch_size, n))
            batch = {name: arr[sl] for name, arr in inputs.items()}
            outputs = session.run(None, batch)

            ht_p = np.ascontiguousarray(outputs[i_ht_assign], dtype=np.float32)
            lt_p = np.ascontiguousarray(outputs[i_lt_assign], dtype=np.float32)
            if log_probs:
                ht_p, lt_p = np.exp(ht_p), np.exp(lt_p)
            ht, lt = extract_predictions([ht_p, lt_p])
            ht, lt = np.asarray(ht, dtype=np.int64), np.asarray(lt, dtype=np.int64)
            out["ht"][sl] = ht
            out["lt"][sl] = lt

            # probabilities of the chosen assignments
            rows = np.arange(len(ht))
            ht_ok = np.all(ht >= 0, axis=1)
            lt_ok = np.all(lt >= 0, axis=1)
            ht_c, lt_c = np.maximum(ht, 0), np.maximum(lt, 0)
            out["ht_assignment_prob"][sl] = np.where(ht_ok, ht_p[rows, ht_c[:, 0], ht_c[:, 1], ht_c[:, 2]], -1)
            out["lt_assignment_prob"][sl] = np.where(lt_ok, lt_p[rows, lt_c[:, 0], lt_c[:, 1]], -1)

            for key, idx in (("ht_detection_prob", i_ht_det), ("lt_detection_prob", i_lt_det)):
                if idx is not None:
                    det = np.asarray(outputs[idx], dtype=np.float32).reshape(-1)
                    out[key][sl] = np.exp(det) if log_probs else det
            for comp, idx in i_nu.items():
                if idx is not None:
                    out[f"nu_reg_{comp}"][sl] = np.asarray(outputs[idx], dtype=np.float32).reshape(-1)

        return out

    @staticmethod
    def _correctness(pred_b, pred_q1, pred_q2, true_b, true_q1, true_q2) -> np.ndarray:
        """0: truth incomplete, 1: wrong, 2: correct (q1/q2 may be swapped)."""
        complete = (true_b >= 0) & (true_q1 >= 0) & (true_q2 >= 0)
        correct = (pred_b == true_b) & (
            ((pred_q1 == true_q1) & (pred_q2 == true_q2)) |
            ((pred_q1 == true_q2) & (pred_q2 == true_q1))
        )
        return np.where(complete, np.where(correct, 2, 1), 0).astype(np.int64)

    def evaluate(
        self,
        task: law.Task,
        events: ak.Array,
        models: list[Any],
        fold_indices: ak.Array,
        events_used_in_training: bool = False,
    ) -> ak.Array:
        # extract_predictions uses numba parallel=True; the default GNU OpenMP threading layer
        # aborts on a later fork(), so use the fork-safe tbb layer (as in topmass)
        import numba
        numba.config.THREADING_LAYER = "tbb"

        n = len(events)
        logger.info(f"{self.cls_name}: evaluating {n} events")

        momenta, met, jet, jet_is_b = self._build_inputs(events)
        net_inputs = self._network_inputs(momenta, met)

        # only resolved events with a selected lepton are evaluated
        resolved = self._is_resolved(events) & momenta["MASK"][:, SPANET_LEPTON_SLOT]
        fold_indices = ak.to_numpy(fold_indices)

        res = {
            "ht": np.full((n, 3), -1, dtype=np.int64),
            "lt": np.full((n, 2), -1, dtype=np.int64),
            **{name: np.full(n, -1, dtype=np.float32) for name in RAW_FLOAT_COLUMNS},
        }
        for name in ("nu_reg_px", "nu_reg_py", "nu_reg_pz"):
            res[name][:] = np.nan

        # each event is evaluated by the network that was not trained on its fold
        for model in models:
            sel = np.flatnonzero(resolved & (fold_indices == model["fold"]))
            if not len(sel):
                continue
            out = self._run_inference(model, {name: arr[sel] for name, arr in net_inputs.items()})
            for name, arr in out.items():
                res[name][sel] = arr
        del net_inputs

        ht, lt = res["ht"], res["lt"]
        if np.any(resolved & (lt[:, 1] != SPANET_LEPTON_SLOT)):
            logger.warning(
                f"{self.cls_name}: {np.sum(resolved & (lt[:, 1] != SPANET_LEPTON_SLOT))} events where SPANet "
                "did not assign the lepton slot to lt/l; the selected lepton is used regardless",
            )

        # -- build the assigned objects (Momenta slot - 1 = jet index)
        valid = (
            resolved &
            np.all(ht >= 1, axis=1) &
            (lt[:, 0] >= 1)
        )
        jet_np = {
            var: ak.to_numpy(ak.fill_none(ak.pad_none(getattr(jet, var), self.max_njets, axis=1, clip=True), 0.0))
            for var in ("pt", "eta", "phi", "mass")
        }
        is_b_np = ak.to_numpy(ak.fill_none(ak.pad_none(jet_is_b, self.max_njets, axis=1, clip=True), False))
        rows = np.arange(n)

        def take_jet(slots):
            jidx = np.clip(slots - 1, 0, self.max_njets - 1)
            lv = lv_mass(ak.zip({var: arr[rows, jidx] for var, arr in jet_np.items()}))
            return ak.mask(lv, valid)

        b_had = take_jet(ht[:, 0])
        q1 = take_jet(ht[:, 1])
        q2 = take_jet(ht[:, 2])
        b_lep = take_jet(lt[:, 0])
        lepton = ak.mask(lv_mass(events.Lepton), valid)

        top_had = lv_mass(b_had + q1 + q2)

        # neutrino (main): W-mass constrained candidate giving m(l nu b_lep) closest to m_top
        nu_cands = lv_mass(events.NeutrinoCandidates)
        lb = lv_mass(lepton + b_lep)
        top_lep_cands = lv_mass(nu_cands + lb)
        best = ak.argmin(abs(top_lep_cands.mass - self.m_top), axis=1, keepdims=True)
        top_lep = lv_mass(ak.firsts(top_lep_cands[best]))

        # neutrino (regressed by SPANet)
        px, py, pz = res["nu_reg_px"], res["nu_reg_py"], res["nu_reg_pz"]
        has_reg = valid & np.isfinite(px) & np.isfinite(py) & np.isfinite(pz)
        px, py, pz = (np.nan_to_num(a) for a in (px, py, pz))
        nu_reg = ak.zip(
            {"x": px, "y": py, "z": pz, "t": np.sqrt(px ** 2 + py ** 2 + pz ** 2)},
            with_name="LorentzVector",
            behavior=lb.behavior,
        )
        top_lep_reg = ak.mask(lv_mass(lb + nu_reg), has_reg)
        ttbar_reg = lv_mass(top_had + top_lep_reg)

        # -- observables
        lepton_charge = lepton_charge_from_events(events)
        obs = ttbar_observables(top_had, top_lep, lepton, lepton_charge, b_had, b_lep)
        for var in ("pt", "eta", "phi", "mass"):
            obs[f"top_lep_reg_{var}"] = getattr(top_lep_reg, var)
            obs[f"reg_{var}"] = getattr(ttbar_reg, var)

        for name, value in obs.items():
            value = ak.to_numpy(ak.fill_none(ak.mask(value, valid), EMPTY_FLOAT)).astype(np.float32)
            value = np.where(np.isfinite(value), value, EMPTY_FLOAT).astype(np.float32)
            events = set_ak_column(events, f"{RECO_COLLECTION}.{name}", value)

        # -- raw outputs
        raw = {
            "ht_b": ht[:, 0], "ht_q1": ht[:, 1], "ht_q2": ht[:, 2],
            "lt_b": lt[:, 0], "lt_l": lt[:, 1],
        }
        n_bjet_had = sum(
            is_b_np[rows, np.clip(ht[:, i] - 1, 0, self.max_njets - 1)].astype(np.int64)
            for i in range(3)
        )
        raw["n_bjet_had"] = np.where(valid, n_bjet_had, -1)
        raw["n_bjet_lep"] = np.where(valid, is_b_np[rows, np.clip(lt[:, 0] - 1, 0, self.max_njets - 1)], -1)

        # -- truth comparison (SPANet and chi2), resolved events only
        targets, _ = self._targets(events)
        t_b, t_q1, t_q2, t_lb = targets["ht/b"], targets["ht/q1"], targets["ht/q2"], targets["lt/b"]
        ht_correct = self._correctness(ht[:, 0], ht[:, 1], ht[:, 2], t_b, t_q1, t_q2)
        lt_correct = np.where(t_lb >= 0, np.where(lt[:, 0] == t_lb, 2, 1), 0)
        raw["ht_correct"] = np.where(resolved, ht_correct, -1)
        raw["lt_correct"] = np.where(resolved, lt_correct, -1)
        raw["is_correct"] = np.where(resolved, np.minimum(ht_correct, lt_correct), -1)

        # chi2 assignment, converted to Momenta slots (TTbar.jet_idxs_* index the same jets in
        # the resolved regime); correct only if exactly the three / one matched jets are used
        chi2_had = ak.values_astype(events.TTbar.jet_idxs_had, np.int64) + 1
        chi2_lep = ak.values_astype(events.TTbar.jet_idxs_lep, np.int64) + 1
        had_in_truth = (chi2_had == t_b) | (chi2_had == t_q1) | (chi2_had == t_q2)
        chi2_had_ok = ak.to_numpy((ak.num(chi2_had, axis=1) == 3) & ak.all(had_in_truth, axis=1))
        chi2_had_ok &= (t_b >= 0) & (t_q1 >= 0) & (t_q2 >= 0)
        chi2_lep_ok = ak.to_numpy((ak.num(chi2_lep, axis=1) == 1) & ak.all(chi2_lep == t_lb, axis=1))
        complete_ht = (t_b >= 0) & (t_q1 >= 0) & (t_q2 >= 0)
        chi2_ht_correct = np.where(complete_ht, np.where(chi2_had_ok, 2, 1), 0)
        chi2_lt_correct = np.where(t_lb >= 0, np.where(chi2_lep_ok, 2, 1), 0)
        raw["chi2_ht_correct"] = np.where(resolved, chi2_ht_correct, -1)
        raw["chi2_lt_correct"] = np.where(resolved, chi2_lt_correct, -1)
        raw["chi2_is_correct"] = np.where(resolved, np.minimum(chi2_ht_correct, chi2_lt_correct), -1)

        for name in RAW_INT_COLUMNS:
            events = set_ak_column(events, f"{RAW_COLLECTION}.{name}", np.asarray(raw[name], dtype=np.int64))
        for name in RAW_FLOAT_COLUMNS:
            value = np.asarray(res[name], dtype=np.float32)
            value = np.where(np.isfinite(value), value, EMPTY_FLOAT).astype(np.float32)
            events = set_ak_column(events, f"{RAW_COLLECTION}.{name}", value)
        events = set_ak_column(events, f"{RAW_COLLECTION}.is_evaluated", valid)

        logger.info(
            f"{self.cls_name}: done, {np.sum(valid)}/{n} events reconstructed "
            f"({np.sum(resolved)} resolved)",
        )
        return events


# usable derivations
spanet = SPANetSemiLep.derive("spanet", cls_dict={"folds": 2})
