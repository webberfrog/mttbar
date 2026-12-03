# SPANet jet assignment for the semileptonic ttbar reconstruction (resolved regime)

This guide explains how to train and use the [SPANet](https://github.com/Alexanders101/SPANet)
jet assignment in the UIC m(ttbar) analysis. SPANet replaces the χ² choice of which jets come from
the hadronically and leptonically decaying top quark. The χ² reconstruction keeps running unchanged,
so its `TTbar.*` columns stay available for comparison. The SPANet result is written to separate
`TTbarSPANet.*` columns.

The setup follows the topmass analysis
([uhh-cms/topmass, branch `dev_Hartmut`](https://github.com/uhh-cms/topmass/tree/dev_Hartmut),
`alljets/ml/spanet.py`):

> The train function of the columnflow ML model only writes the training data into an h5 file for
> SPANet. Training happens outside columnflow, and the model is converted to ONNX as described in
> the SPANet docs. The evaluate part of the module loads the ONNX and uses the assignment picked by
> SPANet to compute new variables and add them as columns.

Every code change for this is marked with `# SPANet - Alex`, so
`grep -rn "SPANet - Alex" mtt uic sandboxes` lists all of them.

---

## 1. Overview

```
                       columnflow (source setup.sh dev)                                  SPANet env
 ┌───────────────────────────────────────────────────────────────────────────┐   ┌────────────────────────┐
 │ cf.ProduceColumns --producers default      → Lepton, NeutrinoCandidates,  │   │                        │
 │                                              TTbar.* (chi2, unchanged)    │   │                        │
 │ cf.ProduceColumns --producers uic_spanet   → SPANetTarget.* (gen truth)   │   │                        │
 │        │                                                                  │   │                        │
 │        ▼                                                                  │   │                        │
 │ cf.MLTraining --ml-model spanet  ── train() writes ── spanet_f{0,1}of2/train.h5 ──► python -m spanet.train│
 │                                                                           │   │          │             │
 │                                                                           │   │          ▼             │
 │ cf.MLEvaluation --ml-model spanet ◄── open_model() loads ── spanet_f{0,1}of2.onnx ◄── spanet.export     │
 │        │  evaluate(): SPANet assignment → top quarks → observables         │   │                        │
 │        ▼                                                                  │   └────────────────────────┘
 │ TTbarSPANet.*, SPANet.*  → cf.CreateHistograms / cf.PlotVariables1D --ml-models spanet                │
 └───────────────────────────────────────────────────────────────────────────┘
```

| File | Content |
| --- | --- |
| [mtt/production/ttbar_reco_uic_spanet.py](../mtt/production/ttbar_reco_uic_spanet.py) (identical copy in `uic/production/`) | producer `uic_spanet` (truth targets), shared input builders (`spanet_jets`, `spanet_momenta`, `spanet_met`), `ttbar_observables` |
| [mtt/ml/spanet.py](../mtt/ml/spanet.py) | ML model `spanet` (`SPANetSemiLep`): h5 export in `train`, ONNX inference and reconstruction in `evaluate` |
| [mtt/ml/spanet_prediction_selection.py](../mtt/ml/spanet_prediction_selection.py) | vendored SPANet `extract_predictions` (numpy + numba only, so the sandbox needs no torch) |
| [sandboxes/venv_spanet.sh](../sandboxes/venv_spanet.sh), [sandboxes/spanet.txt](../sandboxes/spanet.txt) | sandbox for `MLTraining`/`MLEvaluation` (columnar stack + `h5py`, `onnxruntime`, `numba`, `tbb`) |
| `SPANet/event_files/semi_leptonic_ttbar.yaml` (SPANet checkout next to the repo) | SPANet event definition that the h5 layout matches |

**Scope:** SPANet is only used for **resolved** events, meaning events without a top-tagged AK8 jet
(`FatJetTopTagDeltaRLepton`). For boosted events every `TTbarSPANet.*` column is `EMPTY_FLOAT`
(-99999) and `SPANet.is_evaluated` is `False`. The χ² `TTbar.*` columns still cover them.

---

## 2. Setup

```shell
cd mttbar
source setup.sh dev          # UIC analysis (uic_law.cfg)
law index --verbose          # once, after the new modules were added to uic_law.cfg
```

The ML model is registered in `ml_modules` (`mtt.ml.spanet`), and the producer in
`production_modules` (`uic.production.ttbar_reco_uic_spanet`) of both `uic_law.cfg` and `law.cfg`.

The `venv_spanet` sandbox is installed automatically the first time a SPANet task runs. It does
**not** contain SPANet or torch. Training runs in your own SPANet environment; see
[section 5](#5-step-3-train-spanet-outside-columnflow).

All examples below use one config. Replace `CONFIG` with the config you want
(e.g. `run3_mtt_2024_nano_v15_limited_new` for quick tests, `run3_mtt_2024_nano_v15_new` for full statistics):

```shell
export CONFIG=run3_mtt_2024_nano_v15_limited_new
export VERSION=spanet_v1
```

---

## 3. Step 1: produce the columns

The model needs two producers:

| Producer | Writes | Used for |
| --- | --- | --- |
| `default` | `Lepton.*`, `NeutrinoCandidates.*`, `TTbar.*` (χ², incl. `TTbar.jet_idxs_had/lep`), weights, `category_ids` | SPANet inputs, neutrino candidates, χ² comparison |
| `uic_spanet` | `SPANetTarget.*` | truth targets for the h5 file and the correctness flags |

`uic_spanet` does **not** rerun the χ² reconstruction. It writes only the truth targets:

| Column | Meaning |
| --- | --- |
| `SPANetTarget.jet_b_had`, `jet_q1`, `jet_q2`, `jet_b_lep` | index into `Jet` of the jet matched (ΔR < 0.4) to the hadronic b quark, the two light quarks of the hadronic W, and the leptonic b quark; -1 if unmatched, if a jet is matched to more than one parton, or if the event is not semileptonic at gen level |
| `SPANetTarget.lepton_matched` | the selected reco lepton is within ΔR < 0.1 of the gen lepton from the leptonic W |
| `SPANetTarget.is_semileptonic` | gen-level e/μ + jets ttbar decay (`GenTTbar.is_semileptonic`) |
| `SPANetTarget.nu_px`, `nu_py`, `nu_pz`, `nu_eta` | gen neutrino from the leptonic W (`EMPTY_FLOAT` if missing) |

The hadronic side is the top whose W decays into two light quarks (`GenTTbar.q_1`/`q_2`, see
[mtt/production/ttbar_gen.py](../mtt/production/ttbar_gen.py)). Data events get -1 / `False` / `EMPTY_FLOAT`.

```shell
law run cf.ProduceColumns \
    --config $CONFIG \
    --version $VERSION \
    --dataset tt_sl_powheg \
    --producer uic_spanet \
    --branch 0
```

You usually don't need to run this by hand. `cf.MLTraining` requests both producers itself
(`training_producers` returns `["default", "uic_spanet"]`).

---

## 4. Step 2: write the SPANet training files

```shell
law run cf.MLTraining \
    --configs $CONFIG \
    --version $VERSION \
    --ml-model spanet \
    --workers 4
```

The model uses **2 folds**. Columnflow assigns every event to fold `deterministic_seed % 2`.
MLTraining branch `b` writes the events of all folds **≠ b**:

```
<store>/.../cf.MLTraining/.../spanet/spanet_f0of2/train.h5   # events of fold 1 → train network 0
<store>/.../cf.MLTraining/.../spanet/spanet_f1of2/train.h5   # events of fold 0 → train network 1
```

`law run cf.MLTraining ... --print-output 0` prints the exact paths. The task log reports how many
events were written, and how many of them are complete (all four jets matched and the lepton
matched).

> Note: `mtt/columnflow_patches.py` replaces `MLTraining.requires` so that only the model's own
> requirements remain. The `spanet` model therefore requests the merged ML events itself
> (`SPANetSemiLep.requires`). Nothing needs to be done about this; just don't be surprised that
> the events arrive under `input["model"]["events"]`.

### Which events are written

- dataset `tt_sl_powheg` (`datasets()` in `mtt/ml/spanet.py`)
- resolved (no `FatJetTopTagDeltaRLepton`) and with a selected lepton
- with `partial_events=True` (default), events with at least one matched target; with
  `partial_events=False`, only complete events. SPANet's `partial_events` option must match.

### h5 layout (matches `SPANet/event_files/semi_leptonic_ttbar.yaml`)

```
INPUTS/Momenta/{MASK, mass, pt, eta, sin_phi, cos_phi, qtag, btag, etag, utag}   (n, max_njets + 1)
INPUTS/Met/{met, sin_phi, cos_phi}                                                 (n,)
TARGETS/ht/{b, q1, q2}                                                             (n,) int64
TARGETS/lt/{b, l}                                                                  (n,) int64
REGRESSIONS/EVENT/{neutrino_eta, neutrino_px, neutrino_py, neutrino_pz}            (n,) float32
```

- **`Momenta` slots:** slot **0** is the selected lepton (`etag` = electron, `utag` = muon). Slots
  **1 … max_njets** are the leading AK4 `Jet`s (default `max_njets = 10`, so 11 slots).
- **Jet tags:** `btag = 1` for jets in `BJet` (the analysis b-tag working point, matched exactly as
  in the χ² reconstruction), otherwise `qtag = 1`.
- **Raw values:** the features are stored raw. SPANet applies `log_normalize` / `normalize` itself
  during training.
- **Targets:** targets are `Momenta` slot indices (jet index + 1). `lt/l` is always 0 when the
  lepton is matched. -1 marks a missing target (jet not reconstructed, not among the leading
  `max_njets`, or ambiguous).
- **Regressions:** missing regression targets are written as NaN, which SPANet masks in the loss.

Check a file with `h5ls -r train.h5` and compare against `SPANet/data/semi_leptonic_ttbar/example.txt`.

---

## 5. Step 3: train SPANet (outside columnflow)

Use the SPANet checkout next to the repository (`mttbar_2024/SPANet`), in its own environment
(see the SPANet README; a GPU node is recommended). For each fold, copy
`options_files/semi_leptonic_ttbar/example.json` and point `training_file` at that fold's h5, e.g.
`options_files/semi_leptonic_ttbar/mttbar_f0.json`:

```json
{
    "event_info_file": "./event_files/semi_leptonic_ttbar.yaml",
    "training_file": "/path/to/cf.MLTraining/.../spanet_f0of2/train.h5",
    "partial_events": true,
    "regression_loss_scale": 1.0,
    "...": "remaining settings as in example.json"
}
```

Then train and export each fold:

```shell
cd ../SPANet
python -m spanet.train -of options_files/semi_leptonic_ttbar/mttbar_f0.json --gpus 1
python -m spanet.train -of options_files/semi_leptonic_ttbar/mttbar_f1.json --gpus 1

# export to ONNX (version_XX = the directory spanet.train created in spanet_output/)
mkdir -p $MTT_BASE/data/spanet
python -m spanet.export ./spanet_output/version_XX $MTT_BASE/data/spanet/spanet_f0of2.onnx
python -m spanet.export ./spanet_output/version_YY $MTT_BASE/data/spanet/spanet_f1of2.onnx
```

**Pairing is important.** `spanet_f{b}of2.onnx` must be the network trained on
`spanet_f{b}of2/train.h5`. In the evaluation, the events of fold `b` are evaluated with network `b`,
which never saw them in training. This keeps the `tt_sl_powheg` prediction unbiased, and the model
checks the file names.

- **Log transform:** export **without** `--input-log-transform`. This is the default and matches
  topmass. The model then applies `log(1 + x)` to the `log_normalize` features itself (`Momenta.mass`,
  `Momenta.pt`, `Met.met`). If you export *with* `--input-log-transform`, pass
  `--ml-model-settings input_log_transform=True` when evaluating.
- **Quick pipeline test:** export a single network and use it for both folds
  (`--ml-model-settings onnx_file=/path/spanet.onnx`, see below).

---

## 6. Step 4: evaluate

```shell
law run cf.MLEvaluation \
    --config $CONFIG \
    --version $VERSION \
    --ml-model spanet \
    --producers default,uic_spanet \
    --dataset tt_sl_powheg \
    --branch 0
```

For all datasets and on HTCondor use the wrapper:

```shell
law run cf.MLEvaluationWrapper \
    --configs $CONFIG \
    --version $VERSION \
    --ml-model spanet \
    --producers default,uic_spanet \
    --datasets 'tt_sl_powheg,tt_dl_powheg,data_*' \
    --cf.MLEvaluation-workflow htcondor \
    --workers 10
```

- **Producers:** always pass `--producers default,uic_spanet` (also in the histogram and plot tasks
  below). The model reads columns from both, and columnflow cannot add producers in the evaluation
  phase. For data and non-ttbar samples `uic_spanet` just writes the -1 defaults.
- **ONNX location:** `$MTT_BASE/data/spanet/spanet_f{fold}of2.onnx` by default. Override it with
  `--ml-model-settings onnx_dir=/some/dir` (same file names) or `--ml-model-settings onnx_file=/x.onnx`
  (one file for both folds, for testing). These settings, `batch_size` and `input_log_transform` do
  not change output paths, so you can swap networks without rerunning `MLTraining`. Note that
  existing `MLEvaluation` outputs must then be removed (`--remove-output 0,a,y`) for the new
  networks to be used.
- **Significant settings:** `max_njets`, `partial_events` and `m_top` are significant. They change
  the model hash and therefore all output paths.

### What `evaluate` does

1. Builds the same inputs as the h5 file (`spanet_momenta`, `spanet_met`) and runs the fold's ONNX
   network on resolved events in batches.
2. Picks unique assignments with SPANet's `extract_predictions`: `ht = (b, q1, q2)` and `lt = (b, l)`,
   given as `Momenta` slots.
3. Builds the top quarks:
   - `top_had = b + q1 + q2`
   - `top_lep = lepton + ν + b_lep`, where ν is the `NeutrinoCandidates` entry (W-mass constrained
     p_z solutions) that gives m(l ν b) closest to `m_top` (172.5 GeV)
   - additionally `top_lep_reg` with the **SPANet-regressed** neutrino `(px, py, pz)`
4. Computes all observables with `ttbar_observables` (same definitions as the χ² producer
   `uic` in `mtt/production/ttbar_reco_uic.py`).
5. Compares SPANet and χ² assignments with the truth targets.

---

## 7. Step 5: histograms and plots

The model's `setup()` adds plotting variables to the config:

| Variable | Expression |
| --- | --- |
| `spanet_ttbar_mass`, `spanet_ttbar_mass_1k` | `TTbarSPANet.mass` |
| `spanet_ttbar_reg_mass` | `TTbarSPANet.reg_mass` (regressed ν) |
| `spanet_top_had_mass`, `spanet_top_lep_mass`, `spanet_top_lep_reg_mass` | `TTbarSPANet.top_had_mass`, `.top_lep_mass`, `.top_lep_reg_mass` |
| `spanet_cos_theta_star`, `spanet_abs_cos_theta_star` | `TTbarSPANet.(abs_)cos_theta_star` |
| `spanet_delta_y`, `spanet_tanh_y` | `TTbarSPANet.delta_y`, `.tanh_y` |
| `spanet_cos_phi`, `spanet_cos_phi_tilde` | `TTbarSPANet.cos_phi(_tilde)` |
| `spanet_ht_assignment_prob`, `spanet_lt_assignment_prob`, `spanet_ht_detection_prob` | `SPANet.*_prob` |
| `spanet_is_correct`, `spanet_chi2_is_correct` | `SPANet.is_correct`, `SPANet.chi2_is_correct` |

Comparing χ² and SPANet:

```shell
law run cf.PlotVariables1D \
    --config $CONFIG \
    --version $VERSION \
    --producers default,uic_spanet \
    --ml-models spanet \
    --datasets tt_sl_powheg \
    --variables ttbar_mass_1k,spanet_ttbar_mass_1k,spanet_is_correct,spanet_chi2_is_correct \
    --hist-producer all_weights
```

To use any other `TTbarSPANet.*` column (e.g. the spin observables `TTbarSPANet.top_lepton_k`),
copy the corresponding `TTbar.*` variable in [uic/config/variables.py](../uic/config/variables.py)
and change the expression prefix to `TTbarSPANet.`.

Use `SPANet.is_evaluated` (or `TTbarSPANet.mass > 0`) to select the events that SPANet
reconstructed. Boosted events contain `EMPTY_FLOAT`, which falls outside every binning.

---

## 8. Output columns

### `TTbarSPANet.*`

These are the same names and definitions as the χ² `TTbar.*` columns from the `uic` producer:

| Columns | Content |
| --- | --- |
| `top_had_{pt,eta,phi,mass}`, `top_lep_{…}`, `{pt,eta,phi,mass}` | hadronic top, leptonic top (best-candidate ν), ttbar system |
| `top_{…}`, `antitop_{…}` | charge-identified top / antitop (from the lepton charge) |
| `bjet_had_{…}`, `bjet_lep_{…}` | the jets SPANet assigned as hadronic / leptonic b |
| `top_had_energy`, `top_lep_energy` | transverse mass of the tops (same naming as `TTbar.*`) |
| `cos_theta_star`, `abs_cos_theta_star` | production angle in the ttbar rest frame |
| `delta_y`, `tanh_y` | charge asymmetry observables |
| `cos_theta`, `cos_phi`, `cos_phi_tilde`, `lepton_{k,n,r}`, `bjet_{k,n,r}` | helicity-basis spin observables |
| `top_lepton_{k,n,r}`, `top_bjet_{…}`, `atop_lepton_{…}`, `atop_bjet_{…}` | charge-separated projections (masked outside their sub-sample) |
| `top_lep_reg_{pt,eta,phi,mass}`, `reg_{pt,eta,phi,mass}` | leptonic top and ttbar with the **SPANet-regressed** neutrino |

Not reconstructed (boosted, or no complete assignment): `EMPTY_FLOAT`.

### `SPANet.*`

| Column | Content |
| --- | --- |
| `ht_b`, `ht_q1`, `ht_q2`, `lt_b`, `lt_l` | assigned `Momenta` slots (jet index + 1; lepton = 0); -1 if not evaluated |
| `ht_assignment_prob`, `lt_assignment_prob` | SPANet probability of the chosen assignment |
| `ht_detection_prob`, `lt_detection_prob` | SPANet detection probability (only meaningful if `detection_loss_scale > 0` in training) |
| `nu_reg_px`, `nu_reg_py`, `nu_reg_pz` | regressed neutrino momentum |
| `n_bjet_had`, `n_bjet_lep` | number of b-tagged jets in the hadronic / leptonic assignment |
| `ht_correct`, `lt_correct`, `is_correct` | SPANet vs truth: 0 truth incomplete, 1 wrong, 2 correct (q1 ↔ q2 allowed); `is_correct` = min of both; -1 for boosted |
| `chi2_ht_correct`, `chi2_lt_correct`, `chi2_is_correct` | same for the χ² assignment (`TTbar.jet_idxs_had/lep`); correct only if exactly the three / one truth jets are used |
| `is_evaluated` | event reconstructed with SPANet |

---

## 9. Limitations and next steps

- **Resolved only.** Boosted events keep only the χ² reconstruction. A boosted SPANet would need an
  AK8 input collection and target in the event yaml.
- **Duplicated observable code.** The code after the assignment (`ttbar_observables`) is copied
  from `mtt/production/ttbar_reco_uic.py`, so changes to the observable definitions must be made in
  both places for now. Once SPANet is validated, the χ² producer could call `ttbar_observables`
  as well.
- **mtt/ and uic/ copies.** `mtt/production/ttbar_reco_uic_spanet.py` and
  `uic/production/ttbar_reco_uic_spanet.py` must stay identical (`diff` them after edits).
  `mtt.ml.spanet` imports the `mtt/` copy.
- **Vendored `extract_predictions`.** `mtt/ml/spanet_prediction_selection.py` is copied from the
  SPANet version in `mttbar_2024/SPANet` (commit noted in the file). Update it if SPANet's output
  format changes.
- **Training sample.** Training uses `tt_sl_powheg` only. Its gen ν regression targets are only
  defined for e/μ decays; τ events have no targets.
