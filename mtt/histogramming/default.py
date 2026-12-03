# coding: utf-8

"""
Custom histogram producers.
"""

from __future__ import annotations

from columnflow.histogramming import HistProducer
from columnflow.histogramming.default import cf_default
from columnflow.util import maybe_import

np = maybe_import("numpy")
ak = maybe_import("awkward")


@cf_default.hist_producer()
def mc_weight_only(self: HistProducer, events: ak.Array, **kwargs) -> ak.Array:
    """
    HistProducer that weights simulated events only by their generator weight (``mc_weight``,
    i.e. keeping the sign of negative weights), and data events by 1.

    Meant for gen-level studies with the ``no_selection`` selector, where the reco-level scale
    factors entering ``all_weights`` (lepton, pileup, ...) are not available. The overall
    normalization is not applied, so histograms are not scaled to the luminosity; shapes and
    expectation values (e.g. spin correlation coefficients) are unaffected.
    """
    if self.dataset_inst.is_data:
        return events, ak.Array(np.ones(len(events)))
    return events, events.mc_weight


@mc_weight_only.init
def mc_weight_only_init(self: HistProducer) -> None:
    if getattr(self, "dataset_inst", None) is not None and self.dataset_inst.is_mc:
        self.uses |= {"mc_weight"}
