# coding: utf-8

"""
Plot function for the assignment purity of the jet paired with the lepton (step 0b of TOP_WIDTH_PLAN.md).

m_lb is only right when the jet that the chi2 assignment pairs with the lepton is the b-jet of the leptonic top.
This module measures how often that is the case, against the generator record, split by the number of b-tagged jets
and by whether the paired jet is itself b-tagged. MC only.

Input: the 2D histogram `lep_jet_origin_ext` x `n_bjet`, made from the columns of the producers `default`
(`TopWidth.lep_jet_origin`, `TopWidth.lep_jet_is_b`) and `top_width_truth` (`TopWidthTruth.b_lep_reco`):

.. code-block:: bash

    law run cf.PlotVariables2D --version tw_v1 --datasets tt_sl_powheg --processes tt_sl --categories incl \\
        --producers default,top_width_truth --variables lep_jet_origin_ext-n_bjet \\
        --plot-function uic.plotting.plot_functions_purity.plot_lep_jet_purity

`lep_jet_origin_ext` is a code (see its definition in `uic/config/variables.py`): code = origin + 3 * not_reco +
7 * tagged, with origin 0 = the gen b of the leptonic top (correct), 1 = the b of the hadronic top, 2 = a quark of the
hadronic W, 3 = none of the four quarks within the matching radius. `not_reco` (only for origin 1-3) means that no jet
lies near the gen b of the leptonic top at all, so that the correct assignment was impossible. `tagged` says that the
jet paired with the lepton is b-tagged. Events without a defined origin are not in the table.

Two purities are reported, because the denominator matters and the ATLAS paper does not state theirs:

- all:             N(origin 0) / N(all events with a defined origin)
- reconstructible: N(origin 0) / N(events with a jet near the gen b of the leptonic top)

ATLAS (EPJC 78 (2018) 129) quotes 65 % (>= 1 b-tag) and 75 % (>= 2 b-tags) for the leptonic b-jet with its KLFitter
assignment, which includes b-tagging in the event probability; these are shown for orientation only.
"""

from __future__ import annotations

__all__ = []

import os

import law

from columnflow.util import maybe_import
from columnflow.hist_util import sum_hists
from columnflow.plotting.plot_util import remove_residual_axis, apply_variable_settings

from uic.plotting.plot_functions_genmass import _format_table, _CMS_LABELS

np = maybe_import("numpy")
plt = maybe_import("matplotlib.pyplot")
mplhep = maybe_import("mplhep")

logger = law.logger.get_logger(__name__)

N_CLASSES = 7  # origin 0-3 reconstructible, 4-6 = origin 1-3 not reconstructible
ATLAS_PURITY = {">=1 b": 0.65, ">=2 b": 0.75}

# (label, selection on the number of b-tagged jets)
GROUPS = (
    ("all", lambda nb: np.ones_like(nb, dtype=bool)),
    ("0 b", lambda nb: nb == 0),
    ("1 b", lambda nb: nb == 1),
    ("2 b", lambda nb: nb == 2),
    (">=3 b", lambda nb: nb >= 3),
    (">=1 b", lambda nb: nb >= 1),
    (">=2 b", lambda nb: nb >= 2),
)


#
# pure helpers
#

def _ratio(num, num_w2, den, den_w2):
    """
    Fraction num / den of weighted counts (num is a part of den) with a binomial uncertainty that uses the
    effective number of events of the denominator. Returns (fraction, uncertainty), (nan, nan) if den is empty.
    """
    if den <= 0:
        return np.nan, np.nan
    p = num / den
    n_eff = den ** 2 / den_w2 if den_w2 > 0 else 0.0
    err = np.sqrt(max(p * (1.0 - p), 0.0) / n_eff) if n_eff > 0 else np.nan
    return float(p), float(err)


def _purities(w, w2) -> dict:
    """
    `w`, `w2`: sum of weights and of squared weights per class (length 7, see the module docstring).
    """
    w, w2 = np.asarray(w, dtype=float), np.asarray(w2, dtype=float)
    n_def, n_def_w2 = w.sum(), w2.sum()
    n_reco, n_reco_w2 = w[:4].sum(), w2[:4].sum()
    out = {"n_def": float(n_def), "n_eff": float(n_def ** 2 / n_def_w2) if n_def_w2 > 0 else 0.0}
    out["p_all"] = _ratio(w[0], w2[0], n_def, n_def_w2)
    out["p_reco"] = _ratio(w[0], w2[0], n_reco, n_reco_w2)
    out["f_reco"] = _ratio(n_reco, n_reco_w2, n_def, n_def_w2)
    # composition of the defined events: correct, b(had), W quark, none; and how many of them are not reconstructible
    parts = {
        "correct": (w[0], w2[0]),
        "b(had)": (w[1] + w[4], w2[1] + w2[4]),
        "W quark": (w[2] + w[5], w2[2] + w2[5]),
        "none": (w[3] + w[6], w2[3] + w2[6]),
    }
    out["composition"] = {k: _ratio(a, b, n_def, n_def_w2) for k, (a, b) in parts.items()}
    return out


def _decode(values, variances, codes, n_b):
    """
    Arrange the 2D contents (rows: codes of `lep_jet_origin_ext`, columns: `n_bjet` values) into arrays
    indexed [tagged (0/1), class (0-6), n_b bin].
    """
    shape = (2, N_CLASSES, len(n_b))
    w, w2 = np.zeros(shape), np.zeros(shape)
    for i, code in enumerate(codes):
        if not 0 <= code < 2 * N_CLASSES:
            raise ValueError(f"unexpected code {code} of lep_jet_origin_ext (expected 0 ... {2 * N_CLASSES - 1})")
        w[code // N_CLASSES, code % N_CLASSES] += values[i]
        w2[code // N_CLASSES, code % N_CLASSES] += variances[i]
    return w, w2


def _pct(p_err) -> str:
    p, err = p_err
    return "-" if np.isnan(p) else f"{100 * p:.1f} +- {100 * err:.1f}" if not np.isnan(err) else f"{100 * p:.1f}"


#
# plot function
#

def plot_lep_jet_purity(
    hists,
    config_inst,
    category_inst,
    variable_insts,
    shift_insts,
    cms_label: str | None = None,
    table_file: str | None = None,
    variable_settings: dict | None = None,
    **kwargs,
):
    """
    Purity of the jet paired with the lepton, against the number of b-tagged jets (see the module docstring).
    The tables are logged, and written to `table_file` if given (``--general-settings "table_file=/path/x.txt"``);
    the category name is appended to the file name (`x_incl.txt`).
    """
    hists, _ = apply_variable_settings(hists, variable_insts, variable_settings)
    if len(shift_insts) == 1:
        hists = remove_residual_axis(hists, "shift")
    else:
        hists = remove_residual_axis(hists, "shift", select_value="nominal")

    mc_hists = {proc_inst: h for proc_inst, h in hists.items() if not proc_inst.is_data}
    if not mc_hists:
        raise ValueError("plot_lep_jet_purity needs at least one MC process")
    h = sum_hists(list(mc_hists.values()))

    names = list(h.axes.name)
    if "lep_jet_origin_ext" not in names or "n_bjet" not in names:
        raise ValueError(f"expected the variables lep_jet_origin_ext and n_bjet, got the axes {names}")
    i_code, i_nb = names.index("lep_jet_origin_ext"), names.index("n_bjet")

    values = np.asarray(h.values(), dtype=float)
    variances = h.variances()
    variances = values.copy() if variances is None else np.asarray(variances, dtype=float)
    if i_code == 1:
        values, variances = values.T, variances.T
    codes = np.rint(h.axes[i_code].edges[:-1]).astype(int)
    n_b = np.rint(h.axes[i_nb].centers).astype(int)
    w, w2 = _decode(values, variances, codes, n_b)

    # events without a defined origin sit in the underflow of the code axis
    flow = np.asarray(h.values(flow=True), dtype=float)
    total_all = flow.sum()
    undefined = (flow[0].sum() if i_code == 0 else flow[:, 0].sum()) / total_all if total_all else np.nan

    #
    # tables
    #

    results = {}  # (group, subset) -> purities
    for label, select in GROUPS:
        mask = select(n_b)
        wg, w2g = w[:, :, mask].sum(axis=2), w2[:, :, mask].sum(axis=2)
        if wg.sum() <= 0:
            continue
        results[(label, "any")] = _purities(wg.sum(axis=0), w2g.sum(axis=0))
        results[(label, "tagged")] = _purities(wg[1], w2g[1])
        results[(label, "untagged")] = _purities(wg[0], w2g[0])

    groups = [label for label, _ in GROUPS if (label, "any") in results]

    def row(label, subset):
        r = results[(label, subset)]
        return (
            label, f"{r['n_eff']:.0f}", _pct(r["p_all"]), _pct(r["f_reco"]), _pct(r["p_reco"]),
            f"{100 * ATLAS_PURITY[label]:.0f}" if label in ATLAS_PURITY else "",
        )

    headers = (
        "n b-tags", "N_eff", "purity, all [%]", "reconstructible [%]", "purity, reconstructible [%]", "ATLAS [%]",
    )
    tables = [
        _format_table(
            f"Purity of the jet paired with the lepton, category {category_inst.name}, all pairs "
            f"(undefined origin: {100 * undefined:.1f} % of all events)",
            headers, [row(g, "any") for g in groups],
        ),
        _format_table(
            "Same, only events where the jet paired with the lepton is b-tagged", headers,
            [row(g, "tagged") for g in groups],
        ),
        _format_table(
            "Same, only events where the jet paired with the lepton is NOT b-tagged", headers,
            [row(g, "untagged") for g in groups],
        ),
        _format_table(
            "Fraction of the events with a defined origin that the b-tag requirement on the paired jet keeps",
            ("n b-tags", "paired jet b-tagged [%]", "purity, all, if required [%]", "purity, all, otherwise [%]"),
            [
                (
                    g,
                    _pct(_ratio_tag(results, g)),
                    _pct(results[(g, "tagged")]["p_all"]),
                    _pct(results[(g, "untagged")]["p_all"]),
                )
                for g in groups
            ],
        ),
        _format_table(
            "What the paired jet is (fractions of the events with a defined origin, all pairs); "
            "'none' = none of the four quarks nearby",
            ("n b-tags", "correct b(lep)", "b(had)", "W quark", "none"),
            [
                (g, *(_pct(results[(g, "any")]["composition"][k]) for k in ("correct", "b(had)", "W quark", "none")))
                for g in groups
            ],
        ),
    ]
    text = "\n\n".join(tables)
    logger.info(f"assignment purity, category {category_inst.name}:\n\n{text}\n")
    if table_file:
        # one file per category: the category name is appended to the file name, before the extension
        root, ext = os.path.splitext(str(table_file))
        with open(f"{root}_{category_inst.name}{ext}", "w") as f_out:
            f_out.write(text + "\n")

    #
    # drawing: purity against the number of b-tags, for all pairs and for b-tagged paired jets
    #

    plt.style.use(mplhep.style.CMS)
    fig, axes = plt.subplots(1, 2, figsize=(17, 8), sharey=True)
    x = np.arange(len(groups))
    for ax, subset, title in (
        (axes[0], "any", "all pairs"),
        (axes[1], "tagged", "paired jet b-tagged"),
    ):
        for offset, key, label, color, marker in (
            (-0.1, "p_all", "denominator: all events", "tab:blue", "o"),
            (+0.1, "p_reco", "denominator: b(lep) reconstructible", "tab:red", "s"),
        ):
            p = np.array([results[(g, subset)][key][0] for g in groups])
            err = np.array([results[(g, subset)][key][1] for g in groups])
            ax.errorbar(x + offset, 100 * p, yerr=100 * err, fmt=marker, color=color, label=label, markersize=8)
        for xi, g in zip(x, groups):
            if g in ATLAS_PURITY:
                ax.plot([xi], [100 * ATLAS_PURITY[g]], marker="*", color="black", markersize=14, linestyle="none",
                    label="ATLAS (KLFitter)" if g == ">=1 b" else None)
        ax.set_xticks(x)
        ax.set_xticklabels(groups, rotation=30, ha="right")
        ax.set_title(title, fontsize=18)
        ax.set_ylim(0, 100)
        ax.grid(axis="y", alpha=0.3)
    axes[0].set_ylabel("correct leptonic b [%]", ha="right", y=1.0)
    axes[0].legend(loc="lower left", fontsize=13)
    axes[0].text(
        0.03, 0.97, f"{category_inst.label or ''}", transform=axes[0].transAxes, ha="left", va="top", fontsize=14,
    )
    axes[1].text(
        0.03, 0.97, f"paired jet is b-tagged in {_pct(_ratio_tag(results, 'all'))} % of the events",
        transform=axes[1].transAxes,
        ha="left", va="top", fontsize=14,
    )
    if cms_label != "skip":
        mplhep.cms.label(
            ax=axes[0],
            llabel=_CMS_LABELS.get(cms_label or "pw", cms_label),
            data=False,
            rlabel=f"({config_inst.campaign.ecm:g} TeV)",
            fontsize=16,
        )
    fig.tight_layout()

    return fig, tuple(axes)


def _ratio_tag(results, group):
    """
    Fraction of the events with a defined origin in `group` whose paired jet is b-tagged, as (value, uncertainty).
    The binomial uncertainty uses the effective number of events of all pairs.
    """
    n_all = results[(group, "any")]["n_def"]
    n_tag = results[(group, "tagged")]["n_def"]
    n_eff = results[(group, "any")]["n_eff"]
    if n_all <= 0:
        return np.nan, np.nan
    p = n_tag / n_all
    return p, (np.sqrt(max(p * (1 - p), 0.0) / n_eff) if n_eff > 0 else np.nan)
