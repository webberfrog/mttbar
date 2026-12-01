# coding: utf-8
# SPANet - Alex

"""
SPANet-based reconstruction of the semileptonic ttbar system (resolved regime).

This module holds everything that is shared between the columnflow producer and the
SPANet ML model (`mtt.ml.spanet`):

  * `uic_spanet`: producer writing the gen-level truth targets (`SPANetTarget.*`) needed
    to build the SPANet training file; the chi2 reconstruction (`TTbar.*`) is left
    untouched and still comes from the `uic` producer (run via `default`),
  * `spanet_jets`, `spanet_momenta`, `spanet_met`: construction of the SPANet inputs, used
    identically when writing the training file and when evaluating the ONNX network,
  * `ttbar_observables`: all ttbar observables computed from a given jet assignment
    (same definitions as in `mtt.production.ttbar_reco_uic`), used in the evaluation to
    fill the `TTbarSPANet.*` columns.

The SPANet input/target layout follows `SPANet/event_files/semi_leptonic_ttbar.yaml`:

  * `Momenta` (sequential): slot 0 is the selected lepton, slots 1..max_njets are the
    leading AK4 jets, features (mass, pt, eta, sin_phi, cos_phi, qtag, btag, etag, utag)
  * `Met` (global): (met, sin_phi, cos_phi)
  * targets `ht/{b,q1,q2}` and `lt/{b,l}` (indices into `Momenta`)
  * regressions `EVENT/neutrino_{eta,px,py,pz}`

See docs/spanet_reconstruction.md for the full workflow.
"""

from __future__ import annotations

import law

from columnflow.production import Producer, producer
from columnflow.util import maybe_import
from columnflow.columnar_util import set_ak_column, EMPTY_FLOAT, attach_coffea_behavior

from mtt.production.util import lv_mass, lv_nrk
from mtt.production.lepton import choose_lepton
from mtt.production.ttbar_gen import ttbar_gen

ak = maybe_import("awkward")
np = maybe_import("numpy")
coffea = maybe_import("coffea")
maybe_import("coffea.nanoevents.methods.nanoaod")

logger = law.logger.get_logger(__name__)


# -- SPANet layout constants (must match SPANet/event_files/semi_leptonic_ttbar.yaml)

# feature order of the sequential `Momenta` input (order as listed in the yaml file)
SPANET_MOMENTA_FEATURES = ["mass", "pt", "eta", "sin_phi", "cos_phi", "qtag", "btag", "etag", "utag"]
# feature order of the global `Met` input
SPANET_MET_FEATURES = ["met", "sin_phi", "cos_phi"]
# features declared as `log_normalize` in the yaml file (SPANet applies log(1 + x) to them)
SPANET_LOG_FEATURES = {
    "Momenta": {"mass", "pt"},
    "Met": {"met"},
}
# position of the lepton inside `Momenta`, jets follow at slots 1..max_njets
SPANET_LEPTON_SLOT = 0
# neutrino regression targets (h5 name -> SPANetTarget column)
SPANET_REGRESSIONS = {
    "neutrino_eta": "nu_eta",
    "neutrino_px": "nu_px",
    "neutrino_py": "nu_py",
    "neutrino_pz": "nu_pz",
}
# delta-R used to match gen partons to reco jets, and the gen lepton to the reco lepton
SPANET_JET_MATCH_DR = 0.4
SPANET_LEPTON_MATCH_DR = 0.1


def _rapidity(lv):
    """
    Rapidity y = asinh(p_z / m_T) of a four-vector, numerically stable
    (identical to `mtt.production.ttbar_reco_uic._rapidity`).
    """
    m_t = np.sqrt(lv.mass ** 2 + lv.pt ** 2)
    return np.arcsinh(lv.pt * np.sinh(lv.eta) / m_t)


#
# SPANet inputs
#

def spanet_jets(events: ak.Array, max_njets: int) -> tuple[ak.Array, ak.Array]:
    """
    Return the AK4 jets seen by SPANet (the leading *max_njets* entries of `Jet`) as
    Lorentz vectors, together with a per-jet b-tag flag.

    The b-tag flag is obtained the same way as in the chi2 reconstruction: by geometric
    matching to the (working-point selected) `BJet` collection. In the resolved regime
    there are no top-tagged AK8 jets, so the AK8-overlap cleaning of the chi2
    reconstruction has no effect and the jet indices agree with `TTbar.jet_idxs_*`.
    """
    jet = lv_mass(events.Jet[ak.local_index(events.Jet, axis=1) < max_njets])
    bjet = lv_mass(events.BJet)
    dr_jet_bjet = ak.min(jet.metric_table(bjet), axis=2)
    jet_is_b = ak.fill_none(dr_jet_bjet < 0.01, False)
    return jet, jet_is_b


def _pad_to_numpy(arr: ak.Array, size: int, fill=0.0, dtype=np.float32) -> np.ndarray:
    """Pad/clip a jagged array to *size* entries per event and convert to numpy."""
    padded = ak.pad_none(arr, size, axis=1, clip=True)
    return ak.to_numpy(ak.fill_none(padded, fill)).astype(dtype)


def spanet_momenta(
    jet: ak.Array,
    jet_is_b: ak.Array,
    lepton: ak.Array,
    channel_id: ak.Array,
    max_njets: int,
) -> dict[str, np.ndarray]:
    """
    Build the raw (not log-transformed) `Momenta` features with shape
    (n_events, max_njets + 1) plus the boolean `MASK`.

    Slot 0 holds the lepton (`etag`/`utag` from `channel_id`: 1 = electron, 2 = muon),
    slots 1..max_njets the jets (`btag`/`qtag` from *jet_is_b*).
    """
    n_slots = max_njets + 1

    # lepton as a single-entry list per event; `choose_lepton` fills missing leptons with 0
    lepton_valid = ak.fill_none(lepton.pt > 0, False)
    lep = {
        "pt": lepton.pt,
        "eta": lepton.eta,
        "phi": lepton.phi,
        "mass": lepton.mass,
        "qtag": ak.zeros_like(lepton.pt),
        "btag": ak.zeros_like(lepton.pt),
        "etag": ak.values_astype(channel_id == 1, np.float32),
        "utag": ak.values_astype(channel_id == 2, np.float32),
    }
    jet_is_b_f = ak.values_astype(jet_is_b, np.float32)
    jets = {
        "pt": jet.pt,
        "eta": jet.eta,
        "phi": jet.phi,
        "mass": jet.mass,
        "qtag": 1.0 - jet_is_b_f,
        "btag": jet_is_b_f,
        "etag": ak.zeros_like(jet.pt),
        "utag": ak.zeros_like(jet.pt),
    }

    # the lepton slot must stay at position 0 even if no lepton is present, so pad the
    # singleton list explicitly before concatenating
    def combine_fixed(name):
        lep_slot = ak.pad_none(ak.singletons(ak.mask(lep[name], lepton_valid)), 1, axis=1)
        return ak.concatenate([lep_slot, jets[name]], axis=1)

    raw = {name: combine_fixed(name) for name in ("pt", "eta", "phi", "mass", "qtag", "btag", "etag", "utag")}

    mask = ak.to_numpy(~ak.is_none(ak.pad_none(raw["pt"], n_slots, axis=1, clip=True), axis=1))
    features = {
        "mass": _pad_to_numpy(np.maximum(raw["mass"], 0.0), n_slots),
        "pt": _pad_to_numpy(raw["pt"], n_slots),
        "eta": _pad_to_numpy(raw["eta"], n_slots),
        "sin_phi": _pad_to_numpy(np.sin(raw["phi"]), n_slots),
        "cos_phi": _pad_to_numpy(np.cos(raw["phi"]), n_slots),
        "qtag": _pad_to_numpy(raw["qtag"], n_slots),
        "btag": _pad_to_numpy(raw["btag"], n_slots),
        "etag": _pad_to_numpy(raw["etag"], n_slots),
        "utag": _pad_to_numpy(raw["utag"], n_slots),
    }
    # zero out features of masked slots (e.g. missing lepton)
    for name in features:
        features[name] = np.where(mask, features[name], 0.0).astype(np.float32)
    features["MASK"] = np.asarray(mask, dtype=bool)
    return features


def spanet_met(met_pt: ak.Array, met_phi: ak.Array) -> dict[str, np.ndarray]:
    """Build the raw (not log-transformed) global `Met` features with shape (n_events,)."""
    pt = ak.to_numpy(ak.fill_none(met_pt, 0.0)).astype(np.float32)
    phi = ak.to_numpy(ak.fill_none(met_phi, 0.0)).astype(np.float32)
    return {
        "met": pt,
        "sin_phi": np.sin(phi).astype(np.float32),
        "cos_phi": np.cos(phi).astype(np.float32),
    }


def spanet_targets_to_slots(target_jet_idx: ak.Array, max_njets: int) -> np.ndarray:
    """
    Convert `SPANetTarget.jet_*` indices (into the full `Jet` collection, -1 if unmatched)
    into `Momenta` slot indices (jets start at slot 1); jets beyond *max_njets* are
    not visible to SPANet and are mapped to -1.
    """
    idx = ak.to_numpy(ak.fill_none(target_jet_idx, -1)).astype(np.int64)
    return np.where((idx >= 0) & (idx < max_njets), idx + 1, -1)


#
# ttbar observables from a given assignment
#

# names of all columns returned by `ttbar_observables` (without collection prefix)
TTBAR_OBSERVABLE_NAMES = (
    [
        f"{prefix}{var}"
        for prefix in ("top_had_", "top_lep_", "", "top_", "antitop_", "bjet_had_", "bjet_lep_")
        for var in ("pt", "eta", "phi", "mass")
    ] +
    [
        "cos_phi", "cos_phi_tilde", "cos_theta",
        "lepton_k", "lepton_n", "lepton_r",
        "bjet_k", "bjet_n", "bjet_r",
    ] +
    [
        f"{side}_{obj}_{c}"
        for c in ("k", "n", "r")
        for side in ("top", "atop")
        for obj in ("lepton", "bjet")
    ] +
    [
        "top_had_energy", "top_lep_energy",
        "cos_theta_star", "abs_cos_theta_star",
        "delta_y", "tanh_y",
    ]
)


def ttbar_observables(
    top_had: ak.Array,
    top_lep: ak.Array,
    lepton: ak.Array,
    lepton_charge: ak.Array,
    hadronic_b: ak.Array,
    leptonic_b: ak.Array,
) -> dict[str, ak.Array]:
    """
    Compute the ttbar observables of the UIC reconstruction for a given assignment of the
    hadronic and leptonic top quark candidates and their b jets. All inputs are per-event
    Lorentz vectors (may contain missing values); the definitions are copied from the
    chi2 producer in `mtt.production.ttbar_reco_uic` (cos(theta*), charge asymmetry,
    helicity-basis spin observables).

    Returns a dict mapping the names in `TTBAR_OBSERVABLE_NAMES` to arrays (missing values
    are *not* filled).
    """
    top_had = lv_mass(top_had)
    top_lep = lv_mass(top_lep)
    lepton = lv_mass(lepton)
    hadronic_b = lv_mass(hadronic_b)
    leptonic_b = lv_mass(leptonic_b)

    # sum over top quarks to form ttbar system
    ttbar = lv_mass(top_had + top_lep)

    # -- cos(theta*)
    top_lep_ttrest = top_lep.boost(-ttbar.boostvec)
    top_had_ttrest = top_had.boost(-ttbar.boostvec)
    cos_theta_star = ttbar.pvec.dot(top_lep_ttrest.pvec) / (ttbar.pvec.p * top_lep_ttrest.pvec.p)
    abs_cos_theta_star = abs(cos_theta_star)

    # -- transverse mass of hadronic and leptonic top (named "energy" in the chi2 columns)
    top_had_energy = np.sqrt((top_had.mass) ** 2 + (top_had.pt) ** 2)
    top_lep_energy = np.sqrt((top_lep.mass) ** 2 + (top_lep.pt) ** 2)

    # -- charge asymmetry: lepton charge decides which reco top is the top vs the antitop
    lepton_is_negative = ak.fill_none(lepton_charge < 0, False)
    top = ak.to_packed(ak.where(lepton_is_negative, top_had, top_lep))
    antitop = ak.to_packed(ak.where(lepton_is_negative, top_lep, top_had))
    y_t = abs(_rapidity(lv_mass(top)))
    y_tbar = abs(_rapidity(lv_mass(antitop)))
    delta_y = y_t - y_tbar
    tanh_y = np.tanh(delta_y)

    # -- spin observables in the helicity basis
    top_ttrest = ak.to_packed(ak.where(lepton_is_negative, top_had_ttrest, top_lep_ttrest))
    nrk = lv_nrk(top_ttrest)

    lepton_ttrest = lepton.boost(-ttbar.boostvec)
    lepton_topframe = lepton_ttrest.boost(-top_lep_ttrest.boostvec)
    lepton_dir = lepton_topframe.pvec / lepton_topframe.pvec.p

    hadronic_b_ttrest = hadronic_b.boost(-ttbar.boostvec)
    hadronic_b_topframe = hadronic_b_ttrest.boost(-top_had_ttrest.boostvec)
    hadronic_b_dir = hadronic_b_topframe.pvec / hadronic_b_topframe.pvec.p

    lepton_k = lepton_dir.dot(nrk["k"])
    lepton_n = lepton_dir.dot(nrk["n"])
    lepton_r = lepton_dir.dot(nrk["r"])
    bjet_k = hadronic_b_dir.dot(nrk["k"])
    bjet_n = hadronic_b_dir.dot(nrk["n"])
    bjet_r = hadronic_b_dir.dot(nrk["r"])

    cos_phi = lepton_k * bjet_k + lepton_n * bjet_n + lepton_r * bjet_r
    cos_phi_tilde = lepton_k * bjet_k - lepton_n * bjet_n + lepton_r * bjet_r

    out = {}
    for var in ("pt", "eta", "phi", "mass"):
        out[f"top_had_{var}"] = getattr(top_had, var)
        out[f"top_lep_{var}"] = getattr(top_lep, var)
        out[var] = getattr(ttbar, var)
        out[f"top_{var}"] = getattr(top, var)
        out[f"antitop_{var}"] = getattr(antitop, var)
        out[f"bjet_had_{var}"] = getattr(hadronic_b, var)
        out[f"bjet_lep_{var}"] = getattr(leptonic_b, var)
    out["cos_phi"] = cos_phi
    out["cos_phi_tilde"] = cos_phi_tilde
    out["cos_theta"] = nrk["cos_theta"]
    out["lepton_k"], out["lepton_n"], out["lepton_r"] = lepton_k, lepton_n, lepton_r
    out["bjet_k"], out["bjet_n"], out["bjet_r"] = bjet_k, bjet_n, bjet_r

    # charge-separated top/antitop decay-product projections, masked outside the charge
    # sub-sample in which they are meaningful; antitop side projected onto (-k, -n, -r)
    # (see the detailed comment in `mtt.production.ttbar_reco_uic`)
    for c, lep_val, bjet_val in (("k", lepton_k, bjet_k), ("n", lepton_n, bjet_n), ("r", lepton_r, bjet_r)):
        out[f"top_lepton_{c}"] = ak.where(lepton_is_negative, EMPTY_FLOAT, lep_val)
        out[f"top_bjet_{c}"] = ak.where(lepton_is_negative, bjet_val, EMPTY_FLOAT)
        out[f"atop_lepton_{c}"] = ak.where(lepton_is_negative, -lep_val, EMPTY_FLOAT)
        out[f"atop_bjet_{c}"] = ak.where(lepton_is_negative, EMPTY_FLOAT, -bjet_val)

    out["top_had_energy"] = top_had_energy
    out["top_lep_energy"] = top_lep_energy
    out["cos_theta_star"] = cos_theta_star
    out["abs_cos_theta_star"] = abs_cos_theta_star
    out["delta_y"] = delta_y
    out["tanh_y"] = tanh_y

    assert set(out) == set(TTBAR_OBSERVABLE_NAMES), "ttbar observable names out of sync"
    return out


def lepton_charge_from_events(events: ak.Array) -> ak.Array:
    """
    Charge of the selected lepton (muon for channel_id 2, electron for channel_id 1),
    mirroring the selection in `choose_lepton`.
    """
    return ak.firsts(
        ak.concatenate(
            [
                ak.mask(events.Muon.charge, events.channel_id == 2),
                ak.mask(events.Electron.charge, events.channel_id == 1),
            ],
            axis=1,
        ),
        axis=1,
    )


#
# truth targets
#

def _take_one(collection: ak.Array, idx: ak.Array) -> ak.Array:
    """Pick one entry per event from *collection* using an optional per-event index."""
    return ak.firsts(collection[ak.singletons(idx)])


def _match_to_jets(parton: ak.Array, jet: ak.Array, max_dr: float) -> np.ndarray:
    """Index of the closest jet within *max_dr* of *parton* (-1 if none)."""
    dr = jet.delta_r(parton)
    dr = ak.mask(dr, dr < max_dr)
    best = ak.firsts(ak.argmin(dr, axis=1, keepdims=True))
    return ak.to_numpy(ak.fill_none(best, -1)).astype(np.int64)


def spanet_truth_targets(events: ak.Array) -> dict[str, np.ndarray]:
    """
    Gen-level truth for the SPANet training (requires the `GenTTbar` columns from `ttbar_gen`).

    The hadronic top side is the one whose W decays into two light quarks. Its b quark and
    the two light quarks, and the b quark of the leptonic side, are matched by delta-R to the
    full `Jet` collection; jets matched to more than one parton are invalidated (-1), as in
    the topmass implementation. Indices refer to the full `Jet` collection and are mapped to
    `Momenta` slots in the ML model (see `spanet_targets_to_slots`).
    """
    gen_ttbar = events.GenTTbar
    gen_part = events.GenPart
    jet = lv_mass(events.Jet)
    lepton = lv_mass(events.Lepton)

    n_q_1 = ak.num(gen_ttbar.q_1, axis=1)
    had_is_1 = ak.fill_none(n_q_1 == 2, False)
    is_semilep = ak.fill_none(gen_ttbar.is_semileptonic, False)

    b_1_idx = ak.firsts(gen_ttbar.b_1)
    b_2_idx = ak.firsts(gen_ttbar.b_2)
    # (regular arrays broadcast right-aligned like numpy, so add the inner axis explicitly)
    q_had_idx = ak.where(
        ak.to_numpy(had_is_1)[:, np.newaxis],
        ak.pad_none(gen_ttbar.q_1, 2, axis=1, clip=True),
        ak.pad_none(gen_ttbar.q_2, 2, axis=1, clip=True),
    )
    lep_idx = ak.where(
        had_is_1,
        ak.firsts(ak.pad_none(gen_ttbar.lep_2, 1, axis=1, clip=True)),
        ak.firsts(ak.pad_none(gen_ttbar.lep_1, 1, axis=1, clip=True)),
    )
    nu_idx = ak.where(
        had_is_1,
        ak.firsts(ak.pad_none(gen_ttbar.nu_2, 1, axis=1, clip=True)),
        ak.firsts(ak.pad_none(gen_ttbar.nu_1, 1, axis=1, clip=True)),
    )

    partons = {
        "jet_b_had": _take_one(gen_part, ak.where(had_is_1, b_1_idx, b_2_idx)),
        "jet_q1": _take_one(gen_part, q_had_idx[:, 0]),
        "jet_q2": _take_one(gen_part, q_had_idx[:, 1]),
        "jet_b_lep": _take_one(gen_part, ak.where(had_is_1, b_2_idx, b_1_idx)),
    }
    gen_lep = _take_one(gen_part, lep_idx)
    gen_nu = _take_one(gen_part, nu_idx)

    # jet matching
    matches = np.stack(
        [_match_to_jets(lv_mass(p), jet, SPANET_JET_MATCH_DR) for p in partons.values()],
        axis=1,
    )
    # invalidate jets matched to more than one parton
    if matches.size:
        for j in np.unique(matches[matches >= 0]):
            has_j = matches == j
            dup = np.sum(has_j, axis=1) > 1
            matches[dup[:, np.newaxis] & has_j] = -1

    # non-semileptonic events (incl. taus) get no targets
    semilep_np = ak.to_numpy(is_semilep)
    matches[~semilep_np] = -1

    # lepton target: reco lepton matched to the gen lepton of the leptonic W
    lep_dr = lepton.delta_r(lv_mass(gen_lep))
    lepton_matched = ak.to_numpy(ak.fill_none((lep_dr < SPANET_LEPTON_MATCH_DR) & is_semilep, False))

    # neutrino regression targets (NaN marks missing values for SPANet)
    gen_nu_lv = lv_mass(gen_nu)
    nu = {
        "nu_px": gen_nu_lv.x,
        "nu_py": gen_nu_lv.y,
        "nu_pz": gen_nu_lv.z,
        "nu_eta": gen_nu_lv.eta,
    }

    targets = {name: matches[:, i] for i, name in enumerate(partons)}
    targets["lepton_matched"] = lepton_matched
    targets["is_semileptonic"] = semilep_np
    for name, value in nu.items():
        value = ak.to_numpy(ak.fill_none(ak.mask(value, is_semilep), EMPTY_FLOAT))
        targets[name] = value.astype(np.float32)
    return targets


SPANET_TARGET_COLUMNS = [
    "jet_b_had", "jet_q1", "jet_q2", "jet_b_lep",
    "lepton_matched", "is_semileptonic",
    "nu_px", "nu_py", "nu_pz", "nu_eta",
]


@producer(
    uses={
        "channel_id",
        "Jet.pt", "Jet.eta", "Jet.phi", "Jet.mass",
        "Electron.pt", "Electron.eta", "Electron.phi", "Electron.mass",
        "Muon.pt", "Muon.eta", "Muon.phi", "Muon.mass",
    },
    produces={
        f"SPANetTarget.{name}" for name in SPANET_TARGET_COLUMNS
    },
)
def uic_spanet(self: Producer, events: ak.Array, **kwargs) -> ak.Array:
    """
    Write the gen-level truth targets for the SPANet jet assignment (`SPANetTarget.*`).

    The chi2 reconstruction (`TTbar.*`) is *not* touched here; it is still produced by the
    `uic` producer inside `default`, so use e.g. `--producers default,uic_spanet`. The SPANet
    assignment and the resulting ttbar observables (`TTbarSPANet.*`) are computed in the
    evaluation of the `spanet` ML model (`mtt.ml.spanet`).

    Columns (indices refer to the full `Jet` collection, -1 if unmatched or not semileptonic):
      - jet_b_had, jet_q1, jet_q2, jet_b_lep
      - lepton_matched: reco lepton matched to the gen lepton of the leptonic W (dR < 0.1)
      - is_semileptonic: gen-level semileptonic (e/mu) ttbar decay
      - nu_px, nu_py, nu_pz, nu_eta: gen neutrino (EMPTY_FLOAT if missing)
    """
    n = len(events)

    if self.dataset_inst.is_data:
        # no truth available: fill defaults
        defaults = {
            name: np.full(n, -1, dtype=np.int64)
            for name in ("jet_b_had", "jet_q1", "jet_q2", "jet_b_lep")
        }
        defaults["lepton_matched"] = np.zeros(n, dtype=bool)
        defaults["is_semileptonic"] = np.zeros(n, dtype=bool)
        for name in ("nu_px", "nu_py", "nu_pz", "nu_eta"):
            defaults[name] = np.full(n, EMPTY_FLOAT, dtype=np.float32)
        for name, value in defaults.items():
            events = set_ak_column(events, f"SPANetTarget.{name}", value)
        return events

    # selected lepton (reuse the channel-based choice of `choose_lepton`; it is only a
    # dependency here, the `Lepton.*` output columns come from `default`)
    events = self[choose_lepton](events, **kwargs)

    # gen-level ttbar decay (only used internally, `GenTTbar.*` is written by `uic`)
    events = self[ttbar_gen](events, **kwargs)
    events = attach_coffea_behavior(
        events,
        collections={"GenPart": {"type_name": "GenParticle", "skip_fields": "*Idx*G"}},
    )

    targets = spanet_truth_targets(events)
    for name in SPANET_TARGET_COLUMNS:
        events = set_ak_column(events, f"SPANetTarget.{name}", targets[name])

    return events


@uic_spanet.init
def uic_spanet_init(self: Producer) -> None:
    self.uses.add(choose_lepton)
    if getattr(self, "dataset_inst", None) is not None and self.dataset_inst.is_mc:
        # truth matching needs the gen-level ttbar decay chain
        self.uses.add(ttbar_gen)
