# coding: utf-8

"""
Width templates for the top-width fit (step 2 of TOP_WIDTH_PLAN.md).

What this module does
---------------------
For one category (say `incl`) and one reco observable (say `mlb_btagged`) it turns the signal MC into one reco-level
template per hypothesis of the top width Gamma, and saves all of them in one `.npz` file that the fit (step 3) reads
without any columnflow code. It also draws a few of the templates, so you can look at what was made.

The method (see section 2 of the plan for the formulas)
-------------------------------------------------------
The ttbar MC sample was generated with one width Gamma_0. The width only changes the Breit-Wigner distribution of the
top mass, so another width is obtained by giving every event the weight

    w(Gamma) = BW(m_t; Gamma) BW(m_tbar; Gamma) / (BW(m_t; Gamma_0) BW(m_tbar; Gamma_0))

of its two gen top masses. The weight is computed from the gen (parton-level) masses, but the event is then filled at
reco level (its reco observable). Summing the weights per reco bin gives the template T_i(Gamma).

`cf.CreateHistograms` fills one weight per variable, so we cannot ask for 55 weights at once. Instead the histogram has
the two gen masses as extra axes, (gen m_t, gen m_tbar, reco observable). Since the weight depends only on the gen
masses, every gen-mass cell can be scaled afterwards, for any Gamma, and the gen axes are then summed over.

Input
-----
A 3D histogram from `cf.PlotVariables2D`-style tasks with the variables

    gen_mt_tmpl-gen_mtbar_tmpl-<reco observable>        e.g. gen_mt_tmpl-gen_mtbar_tmpl-mlb_btagged

(gen axes 100-250 GeV with variable bins, defined in `uic/config/variables.py`). The two gen axes are found by the
prefix `gen_` of their names, the remaining axis is the reco observable.

Output file
-----------
One `.npz` file per category and observable, written by the law task `cf.PlotWidthTemplates`
(`uic/tasks/width.py`) into columnflow's store, next to the plot (`templates__proc_<processes>__cat_<category>__
var_<variables>.npz`), with the arrays (R = number of reco bins, K = number of Gamma values,
"flow" = the underflow bin in front and the overflow bin behind the R bins, so R + 2 entries):

    gammas       (K,)       the Gamma values in GeV, ascending
    reco_edges   (R + 1,)   edges of the reco observable
    values       (K, R + 2) template contents T_i(Gamma), flow included
    variances    (K, R + 2) their variances (the weights are squared for the variance)
    n_eff        (K,)       effective number of MC events behind each template, (sum T)^2 / sum variance
    meta         ()         a JSON string: category, observable, mass, width_0, flow_fraction, ... (see `meta` below)

`load_template_set` reads such a file back.

Use
---
.. code-block:: bash

    law run cf.PlotWidthTemplates --version tw_v1 --datasets tt_sl_powheg --processes tt_sl --categories incl \\
        --producers default --hist-producer all_weights \\
        --variables gen_mt_tmpl-gen_mtbar_tmpl-mlb_btagged

(The task sets this plot function and the output path itself. With a plain `cf.PlotVariables2D` call, pass
`--plot-function uic.plotting.plot_functions_templates.plot_width_template_set` and
`--general-settings "template_file=/path/templates.npz"` instead.)

Approximations (also in the comments below)
-------------------------------------------
- The weight of a gen cell is the expected weight over the cell, which assumes that the reco observable does not vary
  inside a gen-mass cell. The cells are 0.1 GeV wide at 170-175 GeV and 0.5 GeV around it. Checked against exact
  per-event weights on the same events (toys): for Gamma >= 0.5 GeV the largest bin deviation is below 0.1 %, at
  0.2 GeV about 0.4 %, at 0.1 GeV about 1 %. Below that the cells are as wide as the Breit-Wigner itself.
- Narrow widths rest on few events: at Gamma = 0.1 GeV only about 3 % of the events carry the weight (`n_eff` in the
  file), so those templates have a large MC statistical uncertainty.
- The sample has no events beyond about 244 GeV and few below 100 GeV (step 0a), so it cannot supply the far
  off-shell tails that a large Gamma would have; the template of a large Gamma lacks them.
- Events outside the gen axes (or without a gen top) keep weight 1. `flow_fraction` in the metadata says how many
  there are; for `tt_sl_powheg` it is about 0.1 % of the signal.
- The templates are not renormalised: the signal normalisation floats in the fit.
"""

from __future__ import annotations

__all__ = []

import json
import os

import law

from columnflow.util import maybe_import
from columnflow.plotting.plot_util import remove_residual_axis

from uic.plotting.plot_functions_asymmetry import _values_variances, _split_hists
from uic.plotting.plot_functions_genmass import _format_table
from uic.plotting.plot_functions_width import (
    _build_width_templates, _axes_by_level, _flow_fraction, _parse_gammas, plot_width_templates,
)

np = maybe_import("numpy")

logger = law.logger.get_logger(__name__)

# bumped when the layout of the .npz file changes, so that the fit can refuse files it does not understand
FORMAT_VERSION = 1


#
# the Gamma grid
#

def default_gamma_grid(width_0: float) -> tuple[float, ...]:
    """
    The Gamma values of the ATLAS analysis (EPJC 78 (2018) 129): 0.1 to 5.0 GeV in steps of 0.1 GeV (50 values), plus
    0.01, 6, 7 and 8 GeV for very small and very large widths (4 values), plus the width of the sample itself
    `width_0` (1 value, which is always needed as the reference): 55 templates in total.
    """
    # 0.1, 0.2, ..., 5.0 (rounded to remove float noise like 0.30000000000000004)
    steps = np.round(np.arange(1, 51) * 0.1, 2)
    extra = np.array([0.01, 6.0, 7.0, 8.0])
    # np.unique sorts and also drops a duplicate if width_0 happens to be one of the others
    return tuple(float(g) for g in np.unique(np.concatenate([steps, extra, [width_0]])))


#
# building the templates (no I/O, no plotting: this is the part to read to understand the method)
#

def build_template_set(h_signal, gammas, mass: float, width_0: float, relativistic: bool = True) -> dict:
    """
    Build the templates of all `gammas` from the 3D signal histogram `h_signal` (gen m_t, gen m_tbar, reco).

    Returns a dict with the arrays `gammas`, `reco_edges`, `values`, `variances`, `n_eff` and the number
    `flow_fraction`, as described in the module docstring. The nominal width `width_0` is always added to `gammas`:
    it is the reference of the templates and the one the sanity check below needs.

    This is a thin layer over `_build_width_templates` of `uic.plotting.plot_functions_width`, which does the actual
    reweighting:

    1. for every gen axis and every Gamma, the weight of each gen-mass bin is the ratio of the bin integrals of the
       Breit-Wigner at Gamma and at width_0 (exact, see `_bin_weights` there); flow bins get weight 1;
    2. the weight of a gen cell (j, k) is the product of the two axis weights w_j * w_k;
    3. the template is the sum over all gen cells of cell weight * cell content, which leaves the reco axis.
    """
    # dict {gamma: 1D reco histogram}, flow bins included (`_parse_gammas` adds width_0 if it is missing)
    templates = _build_width_templates(h_signal, _parse_gammas(gammas, width_0), mass, width_0, relativistic)
    gammas = np.array(sorted(templates))

    # position of the reco axis among the three axes (the other two are the gen axes)
    reco_index = _axes_by_level(h_signal)[2]

    # stack the 1D histograms into 2D arrays [gamma, reco bin incl. flow]
    values = np.stack([_values_variances(templates[g], flow=True)[0] for g in gammas])
    variances = np.stack([_values_variances(templates[g], flow=True)[1] for g in gammas])

    # sanity check on the whole chain: with Gamma = width_0 every weight is exactly 1, so that template must be the
    # plain MC histogram (the 3D histogram summed over the gen axes). A wrong axis order or a wrong flow-bin
    # treatment would show up here.
    i_nominal = int(np.argmin(np.abs(gammas - width_0)))
    plain_values, _ = _values_variances(h_signal.project(reco_index), flow=True)
    reproduces = np.allclose(values[i_nominal], plain_values, rtol=1e-9, atol=0.0)
    if not np.isclose(gammas[i_nominal], width_0) or not reproduces:
        raise RuntimeError(
            "the template at Gamma = width_0 does not reproduce the nominal histogram; "
            f"nearest Gamma in the grid is {gammas[i_nominal]}, width_0 = {width_0}",
        )

    # effective number of MC events behind each template: for a sum of weights this is (sum w)^2 / sum w^2.
    # It shrinks for hypotheses far from width_0 (few events carry the weight), which limits how well they are known.
    with np.errstate(divide="ignore", invalid="ignore"):
        n_eff = np.where(variances.sum(axis=1) > 0, values.sum(axis=1) ** 2 / variances.sum(axis=1), 0.0)

    return {
        "gammas": gammas,
        "reco_edges": np.asarray(h_signal.axes[reco_index].edges, dtype=float),
        "values": values,
        "variances": variances,
        "n_eff": n_eff,
        # fraction of the signal in a flow bin of a gen axis: those events keep weight 1 whatever Gamma is
        "flow_fraction": float(_flow_fraction(h_signal)),
    }


#
# file I/O
#

def save_template_set(filename: str, template_set: dict, meta: dict) -> None:
    """
    Write the arrays of `template_set` and the dict `meta` (stored as a JSON string) to the `.npz` file `filename`.
    """
    np.savez_compressed(
        filename,
        gammas=template_set["gammas"],
        reco_edges=template_set["reco_edges"],
        values=template_set["values"],
        variances=template_set["variances"],
        n_eff=template_set["n_eff"],
        # a 0-d string array: loads back without pickle, so the file can be read with `allow_pickle=False`
        meta=np.array(json.dumps({**meta, "flow_fraction": template_set["flow_fraction"], "format": FORMAT_VERSION})),
    )


def load_template_set(filename: str) -> dict:
    """
    Read a file written by `save_template_set`: the arrays as in the module docstring, and `meta` as a dict.
    """
    with np.load(filename, allow_pickle=False) as data:
        out = {key: data[key] for key in ("gammas", "reco_edges", "values", "variances", "n_eff")}
        out["meta"] = json.loads(str(data["meta"]))
    if out["meta"].get("format") != FORMAT_VERSION:
        raise ValueError(f"{filename} has template format {out['meta'].get('format')}, expected {FORMAT_VERSION}")
    return out


#
# the plot function (the entry point of the law task)
#

def plot_width_template_set(
    hists,
    config_inst,
    category_inst,
    variable_insts,
    shift_insts,
    gammas=None,
    signal_process: str | tuple = "tt_sl",
    relativistic: bool | str = True,
    template_path: str | None = None,
    template_file: str | None = None,
    plot_gammas=(0.7, 3.0),
    **kwargs,
):
    """
    Build the template set of one category and one reco observable, save it, log a summary, and draw a few templates.
    The settings come via ``--general-settings``, e.g.

    .. code-block:: bash

        --general-settings "template_file=/path/templates.npz,signal_process=tt_sl;tt_dl;tt_fh,plot_gammas=0.5;3.0"

    - `gammas`: the Gamma values in GeV, default the ATLAS grid of `default_gamma_grid` (55 values); the nominal width
      is always added
    - `signal_process`: the processes that are reweighted, several separated by ";" (all of ttbar should be: tt_sl,
      tt_dl, tt_fh; the dilepton and fully hadronic samples need the columns produced for them first)
    - `relativistic`: Breit-Wigner form, default True
    - `template_path`: the exact file to write. The law task `cf.PlotWidthTemplates` (`uic/tasks/width.py`) sets it to
      its declared output in the store, so with that task there is nothing to set.
    - `template_file`: for use with a plain plot task, where nothing sets `template_path`: the category and the
      observable name are appended to this file name, so `templates.npz` becomes `templates_incl_mlb_btagged.npz`.
      With neither, nothing is saved (a plot only).
    - `plot_gammas`: the Gamma values drawn in the figure (the nominal one is always drawn as the reference)

    The figure is made by `plot_width_templates`, i.e. from the same `_build_width_templates` as the saved file.
    """
    # the width the sample was generated with and the pole mass: both were checked on this sample in step 0a
    settings = config_inst.x.ttbar_reco_settings
    mass, width_0 = float(settings.gen_top_mass), float(settings.gen_top_width)
    if isinstance(relativistic, str):
        relativistic = relativistic.lower() not in ("false", "0", "no")
    gamma_values = _parse_gammas(gammas, width_0) if gammas else default_gamma_grid(width_0)

    # keep only the nominal shift (templates for shifted variations come later, with the systematics)
    if len(shift_insts) == 1:
        hists_nominal = remove_residual_axis(hists, "shift")
    else:
        hists_nominal = remove_residual_axis(hists, "shift", select_value="nominal")

    # sum the histograms of the signal processes; data and backgrounds are not needed here (and have no gen masses)
    _, h_signal, _ = _split_hists(hists_nominal, config_inst, signal_process)
    if h_signal is None:
        raise ValueError(
            f"no histogram for the signal process(es) {signal_process!r} among {[p.name for p in hists_nominal]}; "
            "pass e.g. --general-settings signal_process=<name>",
        )

    # the reco observable is the variable that is not a gen mass
    reco_name = next(v.name for v in variable_insts if not v.name.startswith("gen_"))

    template_set = build_template_set(h_signal, gamma_values, mass, width_0, relativistic)

    # summary in the log: how the yield and the statistical power change with Gamma
    nominal = int(np.argmin(np.abs(template_set["gammas"] - width_0)))
    yields = template_set["values"].sum(axis=1)  # flow included, so the yield of the whole sample
    rows = [
        (f"{g:g}", f"{y / yields[nominal]:.4f}", f"{n:.0f}", f"{n / template_set['n_eff'][nominal]:.3f}")
        for g, y, n in zip(template_set["gammas"], yields, template_set["n_eff"])
    ]
    table = _format_table(
        "Template yield relative to the nominal width, and effective number of events",
        ("Gamma [GeV]", "yield / nominal", "N_eff", "N_eff / nominal"),
        rows,
    )
    logger.info(
        f"width templates for {reco_name}, category {category_inst.name}, {len(rows)} values of Gamma, "
        f"{100 * template_set['flow_fraction']:.3f} % of the signal outside the gen axes (weight 1):\n\n{table}\n",
    )

    if template_path or template_file:
        if template_path:
            # the exact path chosen by the law task
            filename = str(template_path)
        else:
            root, _ = os.path.splitext(str(template_file))
            filename = f"{root}_{category_inst.name}_{reco_name}.npz"
        os.makedirs(os.path.dirname(os.path.abspath(filename)), exist_ok=True)
        meta = {
            "category": category_inst.name,
            "observable": reco_name,
            "gen_variables": [v.name for v in variable_insts if v.name.startswith("gen_")],
            "signal_process": list(law.util.make_tuple(signal_process)),
            "mass": mass,
            "width_0": width_0,
            "relativistic": bool(relativistic),
            "shift": "nominal",
        }
        save_template_set(filename, template_set, meta)
        logger.info(f"saved {len(template_set['gammas'])} templates to {filename}")

    # the figure: the same templates, for a few Gamma values only (a plot with 55 lines would not be readable)
    return plot_width_templates(
        hists, config_inst, category_inst, variable_insts, shift_insts,
        gammas=plot_gammas, signal_process=signal_process, relativistic=relativistic, **kwargs,
    )
