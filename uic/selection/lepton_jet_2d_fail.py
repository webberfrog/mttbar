# coding: utf-8

"""
Lepton/jet 2D cut, with the inverted version for the data_fail_lepton_jet_2d shadow datasets.
"""

from columnflow.util import maybe_import

from columnflow.selection import Selector, SelectionResult, selector

from mtt.selection.jets import lepton_jet_2d_selection

np = maybe_import("numpy")
ak = maybe_import("awkward")


@selector(
    uses={lepton_jet_2d_selection},
    produces={lepton_jet_2d_selection},
)
def lepton_jet_2d_or_fail(
    self: Selector,
    events: ak.Array,
    lepton_results: SelectionResult,
    **kwargs,
) -> tuple[ak.Array, SelectionResult]:
    """
    Wrapper around :py:func:`lepton_jet_2d_selection` returning the same step, *JetLepton2DCut*.

    For datasets tagged *is_data_fail_lepton_jet_2d* (shadow data dataset used as QCD template) the
    step is inverted, so only events that FAIL the cut are kept. The cut is only applied to
    high-pt leptons, so all low-pt events drop out for these datasets. For all other datasets the
    result of the 2D cut is returned unchanged.
    """
    events, results = self[lepton_jet_2d_selection](events, lepton_results, **kwargs)

    if self.dataset_inst.has_tag("is_data_fail_lepton_jet_2d"):
        results = SelectionResult(steps={"JetLepton2DCut": ~results.steps.JetLepton2DCut})

    return events, results
