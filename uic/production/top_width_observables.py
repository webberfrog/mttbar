# coding: utf-8

"""
Column production methods related to ttbar decay width observables (m_lb and DeltaR_min(j_l, j_b))

m_lb: the reconstructed invariant mass of the lepton and b quark of the leptonically decaying top
DeltaR_min(j_l, j_b): angular distance between the b-jet and the closest light jet (down, up or strange originated
    jet) from the hadronically decaying top

Both are built from the chi2 jet assignment of the `uic` producer (`TTbar.*` columns), so the
producers here must run in the same `cf.ProduceColumns` call as `uic`, after it. The jet indices
`TTbar.jet_idxs_{lep,had}` are resolved with `uic.production.reco_jets.reco_jets` (see there).
"""
from columnflow.production import Producer, producer
from columnflow.util import maybe_import
from columnflow.columnar_util import set_ak_column, EMPTY_FLOAT

from mtt.production.util import lv_mass  # PtEtaPhiM Lorentz vectors with coffea behaviour attached
from mtt.production.ttbar_gen import ttbar_gen  # same object the `uic` producer runs
from uic.production.reco_jets import reco_jets, RECO_JETS_USES

ak = maybe_import("awkward")
np = maybe_import("numpy")

# The AK4 jet radius
MAX_DR_ORIGIN = 0.4


@producer(
    uses=RECO_JETS_USES | {
        "TTbar.jet_idxs_lep",  # indices of the jets the chi2 assignment puts on the leptonic top
        "TTbar.n_jet_lep",  # number of jets on the leptonic side (1 or 2)
        "Lepton.{pt,eta,phi,mass}",  # the selected lepton (one record per event), from `choose_lepton`
        "BJet.{pt,eta,phi,mass}",  # b-tagged jets, to flag whether the leptonic jet is tagged
    },
    produces={"TopWidth.mlb", "TopWidth.lep_jet_is_b"},
)
def _m_lb(self: Producer, events: ak.Array, **kwargs) -> ak.Array:
    """
    m_lb = invariant mass of the lepton and the jet assigned to the leptonic top.

    Only defined when exactly one jet is assigned to the leptonic side; with two jets it is not
    known which one is the b (the chi2 does not use b-tagging). Otherwise EMPTY_FLOAT.
    `TopWidth.lep_jet_is_b` says whether that jet is b-tagged, to require it in a category.
    """
    jet = lv_mass(reco_jets(events, self.config_inst.x.ttbar_reco_settings))

    jets_lep = jet[events.TTbar.jet_idxs_lep]  # jagged: 1-2 jets per event
    b_lep = ak.firsts(jets_lep)  # None for events without leptonic jets
    lepton = lv_mass(events.Lepton)

    has_one_lep_jet = ak.fill_none(events.TTbar.n_jet_lep == 1, False)
    mlb = ak.where(has_one_lep_jet, (lepton + b_lep).mass, EMPTY_FLOAT)

    # b-tag flag via matching against the BJet collection (same trick as `uic`)
    dr_b_bjet = ak.min(lv_mass(events.BJet).delta_r(b_lep), axis=1)
    lep_jet_is_b = ak.fill_none(dr_b_bjet < 0.01, False) & has_one_lep_jet

    events = set_ak_column(events, "TopWidth.mlb", ak.fill_none(mlb, EMPTY_FLOAT))
    events = set_ak_column(events, "TopWidth.lep_jet_is_b", lep_jet_is_b)
    return events


@producer(
    uses=RECO_JETS_USES | {
        "TTbar.jet_idxs_had",  # indices of the jets the chi2 assignment puts on the hadronic top
        "TTbar.n_bjet_had",  # number of b-tagged jets among them (0 in boosted events)
        "TTbar.bjet_had_{pt,eta,phi,mass}",  # the b-jet assigned to the hadronic top
    },
    produces={"TopWidth.dr_min_bl"},
)
def _dr_min_bl(self: Producer, events: ak.Array, **kwargs) -> ak.Array:
    """
    DeltaR_min(j_b, j_l) = DeltaR between the hadronic b-jet and the closest other jet assigned to
    the hadronic top.

    Only defined in resolved events with a b-tagged hadronic jet (`TTbar.n_bjet_had >= 1`) and at
    least one other hadronic jet. Otherwise EMPTY_FLOAT. Note that the "light" jets are all other
    hadronic jets, not specifically the W jets as in the ATLAS analysis.
    """
    jet = lv_mass(reco_jets(events, self.config_inst.x.ttbar_reco_settings))

    jets_had = jet[events.TTbar.jet_idxs_had]  # jagged: 1-6 jets (resolved), empty (boosted)
    b_had = lv_mass(ak.zip({var: events.TTbar[f"bjet_had_{var}"] for var in ("pt", "eta", "phi", "mass")}))

    # find the b among the hadronic jets (`bjet_had_*` is a copy of its kinematics) and drop it
    dr_to_b = jets_had.delta_r(b_had)
    light_jets = jets_had[dr_to_b >= 0.01]

    dr_min = ak.min(light_jets.delta_r(b_had), axis=1)  # None if no light jets

    # `bjet_had_*` is also filled in boosted events (from a subjet, no b-tag requirement),
    # so require a tagged hadronic b explicitly
    has_b = events.TTbar.n_bjet_had >= 1
    dr_min = ak.where(has_b, ak.fill_none(dr_min, EMPTY_FLOAT), EMPTY_FLOAT)

    events = set_ak_column(events, "TopWidth.dr_min_bl", dr_min)
    return events


@producer(
    uses=RECO_JETS_USES | {
        "TTbar.jet_idxs_lep",  # indices of the jets the chi2 assignment puts on the leptonic top
        "TTbar.n_jet_lep",  # number of jets on the leptonic side (1 or 2)
        "GenPart.{pt,eta,phi,mass}",  # gen particles, indexed by the GenTTbar columns
        "GenTTbar.{b_1,b_2,q_1,q_2,is_semileptonic}",  # true decay products, from `ttbar_gen` (run by `uic`)
    },
    produces={"TopWidth.lep_jet_origin"},
)
def _lep_jet_origin(self: Producer, events: ak.Array, **kwargs) -> ak.Array:
    """
    Which gen quark the jet paired with the lepton (the jet used for `TopWidth.mlb`) comes from.
    The jet is matched to the closest of the four quarks of the semileptonic decay, within
    `MAX_DR_ORIGIN`. MC only.

    Values: 0 = b of the leptonic top (correct assignment), 1 = b of the hadronic top,
    2 = quark from the hadronic W, 3 = none of the four quarks nearby,
    -1 = undefined (`TopWidth.mlb` not filled, not semileptonic at gen level, or a gen b not found).
    """
    gen = lv_mass(events.GenPart)
    gen_ttbar = events.GenTTbar

    # the top with two W-daughter quarks is the hadronic one
    top1_is_had = ak.num(gen_ttbar.q_1, axis=1) == 2
    idx_b1, idx_b2 = ak.firsts(gen_ttbar.b_1), ak.firsts(gen_ttbar.b_2)
    b_had = ak.firsts(gen[ak.singletons(ak.where(top1_is_had, idx_b1, idx_b2))])
    b_lep = ak.firsts(gen[ak.singletons(ak.where(top1_is_had, idx_b2, idx_b1))])
    q_had = gen[ak.where(top1_is_had, gen_ttbar.q_1, gen_ttbar.q_2)]

    jet = lv_mass(reco_jets(events, self.config_inst.x.ttbar_reco_settings))
    lep_jet = ak.firsts(jet[events.TTbar.jet_idxs_lep])

    # distance to each gen candidate; missing ones can never be the closest match
    no_match = 999.0
    delta_r = np.stack([
        ak.to_numpy(ak.fill_none(dr, no_match))
        for dr in (
            lep_jet.delta_r(b_lep),
            lep_jet.delta_r(b_had),
            ak.min(q_had.delta_r(lep_jet), axis=1),
        )
    ])
    origin = delta_r.argmin(axis=0)
    origin[delta_r.min(axis=0) >= MAX_DR_ORIGIN] = 3

    valid = (
        ak.to_numpy(ak.fill_none(events.TTbar.n_jet_lep == 1, False)) &
        ak.to_numpy(ak.fill_none(gen_ttbar.is_semileptonic, False)) &
        ~ak.to_numpy(ak.is_none(b_lep)) &
        ~ak.to_numpy(ak.is_none(b_had))
    )

    events = set_ak_column(events, "TopWidth.lep_jet_origin", np.where(valid, origin, -1).astype(np.int8))
    return events


@producer(
    uses={"GenPart.{pdgId,statusFlags,mass}"},
    produces={"TopWidth.gen_mt", "TopWidth.gen_mtbar"},
)
def _gen_top_masses(self: Producer, events: ak.Array, **kwargs) -> ak.Array:
    """
    Gen-level mass of the top and the antitop, taken from their last copy (the one that decays).
    This is the Breit-Wigner distributed mass the generator sampled, so it is what the width
    reweighting needs: w(Gamma) = BW(m_t; Gamma) BW(m_tbar; Gamma) / (BW(m_t; Gamma0) BW(m_tbar; Gamma0)).
    MC only. EMPTY_FLOAT where no such particle is found.
    """
    gen = events.GenPart
    is_last_copy = ((gen.statusFlags >> 13) & 1) == 1  # statusFlags bit 13: isLastCopy

    for name, pdg_id in (("gen_mt", 6), ("gen_mtbar", -6)):
        mass = ak.firsts(gen.mass[is_last_copy & (gen.pdgId == pdg_id)])
        events = set_ak_column(events, f"TopWidth.{name}", ak.fill_none(mass, EMPTY_FLOAT), value_type=np.float32)
    return events


@producer(
    uses={_m_lb, _dr_min_bl},
    produces={_m_lb, _dr_min_bl},
)
def top_width_observables(self: Producer, events: ak.Array, **kwargs) -> ak.Array:
    """
    Observables for the top-width template fit. Needs the `TTbar.*` columns of the `uic`
    producer, so run it after `uic` in the same `cf.ProduceColumns` call.
    """
    events = self[_m_lb](events, **kwargs)
    events = self[_dr_min_bl](events, **kwargs)
    if self.dataset_inst.is_mc:
        events = self[_lep_jet_origin](events, **kwargs)
        events = self[_gen_top_masses](events, **kwargs)
    return events


@top_width_observables.init
def top_width_observables_init(self: Producer) -> None:
    # the jet origin needs gen information, so only add it for MC (same pattern as `uic` with `ttbar_gen`)
    if hasattr(self, "dataset_inst") and self.dataset_inst.is_mc:
        self.uses |= {_lep_jet_origin, _gen_top_masses}
        self.produces |= {_lep_jet_origin, _gen_top_masses}


@producer(
    uses=RECO_JETS_USES | {ttbar_gen, "GenPart.{pt,eta,phi,mass}"},
    produces={"TopWidthTruth.b_lep_reco", "TopWidthTruth.b_lep_jet_dr"},
    mc_only=True,
)
def top_width_truth(self: Producer, events: ak.Array, **kwargs) -> ak.Array:
    """
    Whether the b-quark of the leptonic top can be reconstructed at all: the distance to the closest jet of the
    list used by the ttbar reconstruction (`reco_jets`). MC only, and independent of the chi2 assignment, so it
    does not need the `uic` producer and can be run on its own (`cf.ProduceColumns --producer top_width_truth`),
    then combined with the columns of `default`: `--producers default,top_width_truth`.

    - `TopWidthTruth.b_lep_jet_dr`: DeltaR between the gen b of the leptonic top and the closest jet,
      EMPTY_FLOAT if there is none, no jet, or the event is not semileptonic at gen level.
    - `TopWidthTruth.b_lep_reco`: True if that distance is below `MAX_DR_ORIGIN`, the same matching radius as
      `TopWidth.lep_jet_origin`. This is the denominator of the "reconstructible" assignment purity (the jet
      paired with the lepton can only be the right b if such a jet exists).

    `GenTTbar.*` is recomputed here for the lookup but not written; the columns live in their own record
    `TopWidthTruth`, so that they cannot clash with `TopWidth.*` of `default` when both are read together.
    """
    events = self[ttbar_gen](events, **kwargs)

    gen = lv_mass(events.GenPart)
    gen_ttbar = events.GenTTbar

    # the top with two W-daughter quarks is the hadronic one (same as in `_lep_jet_origin`)
    top1_is_had = ak.num(gen_ttbar.q_1, axis=1) == 2
    idx_b1, idx_b2 = ak.firsts(gen_ttbar.b_1), ak.firsts(gen_ttbar.b_2)
    b_lep = ak.firsts(gen[ak.singletons(ak.where(top1_is_had, idx_b2, idx_b1))])

    jet = lv_mass(reco_jets(events, self.config_inst.x.ttbar_reco_settings))
    dr = ak.fill_none(ak.min(jet.delta_r(b_lep), axis=1), EMPTY_FLOAT)

    is_semileptonic = ak.fill_none(gen_ttbar.is_semileptonic, False)
    dr = ak.where(is_semileptonic, dr, EMPTY_FLOAT)
    reco = (dr >= 0.0) & (dr < MAX_DR_ORIGIN)  # EMPTY_FLOAT is negative

    events = set_ak_column(events, "TopWidthTruth.b_lep_jet_dr", dr, value_type=np.float32)
    events = set_ak_column(events, "TopWidthTruth.b_lep_reco", reco, value_type=np.bool_)
    return events
