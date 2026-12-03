# coding: utf-8

"""
Gen-level (parton-level) top-quark spin observables.

The helper `gen_spin_observables` is shared by the reco-level `uic` producer
(`mtt.production.ttbar_reco_uic`) and by the standalone `gen_spin` producer below. The latter
needs no reco-level objects, so it can be run after the `no_selection` selector
(`mtt.selection.no_selection`) to obtain the observables in the full phase space, for direct
comparison with parton-level predictions such as arXiv:1508.05271.
"""

from columnflow.production import Producer, producer
from columnflow.util import maybe_import
from columnflow.columnar_util import set_ak_column, EMPTY_FLOAT

from mtt.production.util import lv_mass, lv_nrk
from mtt.production.ttbar_gen import ttbar_gen

np = maybe_import("numpy")
ak = maybe_import("awkward")


# names of the produced columns: TTbar.gen_{role}_{obj}_{component}
GEN_SPIN_ROLES = ("top", "atop")
GEN_SPIN_OBJECTS = ("lepton", "bjet", "dquark")
GEN_SPIN_COMPONENTS = ("k", "n", "r")
GEN_SPIN_COLUMNS = [
    f"TTbar.gen_{role}_{obj}_{component}"
    for role in GEN_SPIN_ROLES
    for obj in GEN_SPIN_OBJECTS
    for component in GEN_SPIN_COMPONENTS
]


def gen_spin_observables(events: ak.Array) -> dict:
    """
    Compute the gen-level spin observables from the `GenPart` and `GenTTbar` columns (the latter
    as produced by `mtt.production.ttbar_gen.ttbar_gen`). Returns a dict mapping each column name
    in `GEN_SPIN_COLUMNS` to a (possibly option-type) array, missing where not defined.

    Only gen-level semileptonic e/mu events are filled (W -> tau nu events are excluded).
    For each top quark, the available spin analyzers are the charged lepton (leptonic W), or
    the b quark and the down-type quark (hadronic W). Top-side directions are projected onto (k, n, r), antitop-side ones onto
    (-k, -n, -r) (arXiv:1508.05271, table 5), with each direction taken in its own parent's rest
    frame (reached via the ttbar rest frame). The basis is built by `lv_nrk` from the gen top
    quark (identified by pdgId) and the fixed lab-frame beam axis.
    """
    gen_part = events["GenPart"]
    gen_ttbar = events["GenTTbar"]

    gen_top_1 = ak.firsts(gen_part[gen_ttbar.top_1])
    gen_top_2 = ak.firsts(gen_part[gen_ttbar.top_2])
    gen_1_is_top = ak.fill_none(gen_top_1.pdgId > 0, False)
    gen_is_sl = ak.fill_none(gen_ttbar.is_semileptonic, False)

    def gen_lv_where(cond, a, b):
        return lv_mass(ak.zip({
            var: ak.where(cond, getattr(a, var), getattr(b, var))
            for var in ("pt", "eta", "phi", "mass")
        }))

    gen_daughters = {}
    for side in ("1", "2"):
        gen_q = gen_part[gen_ttbar[f"q_{side}"]]
        gen_daughters[side] = {
            "lepton": ak.firsts(gen_part[gen_ttbar[f"lep_{side}"]]),
            "bjet": ak.firsts(gen_part[gen_ttbar[f"b_{side}"]]),
            # down-type quark (d or s, or their antiquarks) from the hadronic W
            "dquark": ak.firsts(gen_q[abs(gen_q.pdgId) % 2 == 1]),
        }
    # the b quark is only used as an analyzer on the hadronic side (as at reco level)
    has_lep = {}
    for side in ("1", "2"):
        has_lep[side] = ~ak.is_none(gen_daughters[side]["lepton"])
        gen_daughters[side]["bjet"] = ak.mask(gen_daughters[side]["bjet"], ~has_lep[side])

    # `is_semileptonic` also accepts W -> tau nu (no quarks on that side); require a gen e/mu so
    # that only e/mu + jets events are kept, consistently for all analyzers (otherwise the b
    # quark of the tau-side top would enter the b-analyzer columns, unlike at reco level)
    gen_is_sl = gen_is_sl & ak.fill_none(has_lep["1"] | has_lep["2"], False)

    gen_t = gen_lv_where(gen_1_is_top, gen_top_1, gen_top_2)
    gen_tbar = gen_lv_where(gen_1_is_top, gen_top_2, gen_top_1)
    gen_tt = gen_t + gen_tbar
    gen_t_ttrest = gen_t.boost(-gen_tt.boostvec)
    gen_tbar_ttrest = gen_tbar.boost(-gen_tt.boostvec)

    gen_nrk = lv_nrk(gen_t_ttrest)

    columns = {}
    # `side_if_1_is_top`/`side_else`: which of the two GenTTbar decay chains (1 or 2) belongs
    # to `role`, depending on whether top 1 is the top or the antitop
    for role, parent_ttrest, sign, side_if_1_is_top, side_else in (
        ("top", gen_t_ttrest, 1.0, "1", "2"),
        ("atop", gen_tbar_ttrest, -1.0, "2", "1"),
    ):
        for obj in GEN_SPIN_OBJECTS:
            daughter = gen_lv_where(
                gen_1_is_top,
                gen_daughters[side_if_1_is_top][obj],
                gen_daughters[side_else][obj],
            )
            daughter_ttrest = daughter.boost(-gen_tt.boostvec)
            daughter_frame = daughter_ttrest.boost(-parent_ttrest.boostvec)
            # explicit normalization (coffea's `.unit` does not return unit vectors)
            daughter_dir = daughter_frame.pvec / daughter_frame.pvec.p
            for component in GEN_SPIN_COMPONENTS:
                proj = sign * daughter_dir.dot(gen_nrk[component])
                columns[f"TTbar.gen_{role}_{obj}_{component}"] = ak.mask(proj, gen_is_sl)

    return columns


@producer(
    uses={ttbar_gen},
    produces={ttbar_gen, *GEN_SPIN_COLUMNS},
    mc_only=True,
)
def gen_spin(self: Producer, events: ak.Array, **kwargs) -> ak.Array:
    """
    Standalone producer of the gen-level spin observables (see `gen_spin_observables`). Uses no
    reco-level objects, so it can be run on events from the `no_selection` selector.
    """
    events = self[ttbar_gen](events, **kwargs)
    for name, value in gen_spin_observables(events).items():
        events = set_ak_column(events, name, ak.fill_none(value, EMPTY_FLOAT))
    return events
