# coding: utf-8

"""
Selector that applies no event selection at all, for full-phase-space (gen-level) studies.

Usage, e.g. to obtain the gen-level spin observables in the full phase space:

    law run cf.PlotVariables1D --selector no_selection --producers gen_spin \\
        --hist-producer mc_weight_only --categories nosel ...

All events pass. The object definitions of the `default` selector (leptons, jets, top-tagged
jets, MET, lepton-jet 2D) are still evaluated so that the columns expected by the reduction
step and by the categorizers exist, but their event-level outcomes are only recorded as steps
(for the selection stats) and are NOT applied. Note that the object-level masks of these
steps (e.g. which jets are kept) are still applied to the object collections during reduction.

No MET filters, golden-JSON filter, jet veto map or trigger veto are applied either, so this
selector is meant for simulation; on data the result is not physically meaningful.

Since the default categories (1e/1m, 0t/1t, n_jets) require a selected lepton, every event is
also assigned to the standalone ``nosel`` category (see ``add_categories_selection``), which is
the category to use for plotting with this selector.
"""

from collections import defaultdict

from columnflow.util import maybe_import
from columnflow.production.util import attach_coffea_behavior

from columnflow.selection import Selector, SelectionResult, selector
from columnflow.selection.stats import increment_stats
from columnflow.production.categories import category_ids
from columnflow.production.cms.mc_weight import mc_weight
from columnflow.production.processes import process_ids

from mtt.selection.general import jet_energy_shifts
from mtt.selection.lepton import lepton_selection
from mtt.selection.cutflow_features import cutflow_features
from mtt.selection.jets import jet_selection, top_tagged_jets, lepton_jet_2d_selection
from mtt.selection.jets import met_selection

from mtt.util import print_log_msg

np = maybe_import("numpy")
ak = maybe_import("awkward")


@selector(
    uses={
        jet_selection, lepton_selection, met_selection, top_tagged_jets, lepton_jet_2d_selection,
        cutflow_features,
        category_ids,
        process_ids, increment_stats, attach_coffea_behavior,
        mc_weight,
    },
    produces={
        jet_selection, lepton_selection, met_selection, top_tagged_jets, lepton_jet_2d_selection,
        cutflow_features,
        category_ids,
        process_ids, increment_stats, attach_coffea_behavior,
        mc_weight,
    },
    shifts={
        jet_energy_shifts,
    },
    exposed=True,
)
def no_selection(
    self: Selector,
    events: ak.Array,
    stats: defaultdict,
    **kwargs,
) -> tuple[ak.Array, SelectionResult]:
    # ensure coffea behavior
    events = self[attach_coffea_behavior](events, **kwargs)

    results = SelectionResult()

    # object definitions only (event-level outcomes are recorded as steps, not applied)
    events, lepton_results = self[lepton_selection](events, **kwargs)
    results += lepton_results

    events, jet_results = self[jet_selection](events, **kwargs)
    results += jet_results

    events, met_results = self[met_selection](events, **kwargs)
    results += met_results

    events, lepton_jet_2d_results = self[lepton_jet_2d_selection](events, lepton_results, **kwargs)
    results += lepton_jet_2d_results

    events, top_tagged_jets_results = self[top_tagged_jets](events, **kwargs)
    results += top_tagged_jets_results

    # no event selection: every event passes
    results.event = ak.ones_like(events.event, dtype=bool)

    print_log_msg(f"__all__ (no selection): {len(events)}", print_msg=True)

    # cutflow features and categories (every event is in the standalone `nosel` category)
    events = self[cutflow_features](events, results=results, **kwargs)
    events = self[category_ids](events, results=results, **kwargs)

    events = self[process_ids](events, **kwargs)

    if self.dataset_inst.is_mc:
        events = self[mc_weight](events, **kwargs)

    # increment stats
    weight_map = {
        "num_events": Ellipsis,
        "num_events_selected": results.event,
    }
    group_map = {
        "category": {
            "values": events.category_ids,
            "mask_fn": (lambda v: ak.any(events.category_ids == v, axis=1)),
        },
        "step": {
            "values": list(results.steps),
            "mask_fn": (lambda v: results.steps[v]),
        },
    }
    if self.dataset_inst.is_mc:
        weight_map = {
            **weight_map,
            "sum_mc_weight": (events.mc_weight, Ellipsis),
            "sum_mc_weight_selected": (events.mc_weight, results.event),
        }
        group_map = {
            **group_map,
            "process": {
                "values": events.process_id,
                "mask_fn": (lambda v: events.process_id == v),
            },
        }

    events, results = self[increment_stats](
        events,
        results,
        stats,
        weight_map=weight_map,
        group_map=group_map,
        **kwargs,
    )

    return events, results
