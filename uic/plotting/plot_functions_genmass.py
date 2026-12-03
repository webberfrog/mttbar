# coding: utf-8

"""
Plot function that checks the gen-level top mass of a ttbar sample against a Breit-Wigner
(step 0a of TOP_WIDTH_PLAN.md).

The width reweighting of `uic.plotting.plot_functions_width` assumes that the gen top mass of the
sample is Breit-Wigner distributed with a known mass M and width Gamma_0, and it can only add weight
where the sample has events. This module fits the gen mass distribution and reports

- M and Gamma_0 of the sample, for the relativistic and the non-relativistic Breit-Wigner, to be compared
  with `ttbar_reco_settings.{gen_top_mass,gen_top_width}`,
- how the result changes with the fit window (a shape that is not a Breit-Wigner shows up here),
- the tails: the observed fraction of events beyond M +- x against what the fit predicts. A deficit
  means the generator truncated the mass range, which limits how large a width can be reweighted to,
- the populated mass range and the fraction of events outside the gen-mass axes of the width templates.

Use it with the wide variables `gen_mt_wide` and `gen_mtbar_wide` (100-250 GeV, 0.1 GeV bins), e.g.

.. code-block:: bash

    law run cf.PlotVariables1D --version tw_v1 --datasets tt_sl_powheg --processes tt_sl --categories incl \\
        --variables gen_mt_wide,gen_mtbar_wide \\
        --plot-function uic.plotting.plot_functions_genmass.plot_gen_mass_fit

The tables are logged (and written to `table_file`, if given). The fit is a binned Poisson likelihood
in which the Breit-Wigner is integrated exactly over every bin, so the bin width does not bias it.
Weighted events are treated with the usual effective-count approximation (counts divided by
sum(w^2) / sum(w)); the uncertainties come from the numerical Hessian at the minimum.
"""

from __future__ import annotations

__all__ = []

import os

import law

from columnflow.util import maybe_import
from columnflow.hist_util import sum_hists
from columnflow.plotting.plot_util import remove_residual_axis, apply_variable_settings

np = maybe_import("numpy")
sopt = maybe_import("scipy.optimize")
hist = maybe_import("hist")
plt = maybe_import("matplotlib.pyplot")
mplhep = maybe_import("mplhep")

logger = law.logger.get_logger(__name__)

# same names as the --cms-label choices of the plot tasks
_CMS_LABELS = {
    "wip": "Work in progress",
    "pre": "Preliminary",
    "pw": "Private Work",
    "sim": "Simulation",
    "simwip": "Simulation work in progress",
    "simpre": "Simulation preliminary",
    "simpw": "Simulation private work",
    "public": "",
}


#
# pure helpers (numpy / scipy only)
#

def _cdf(m, mass: float, width: float, relativistic: bool = True):
    """
    Cumulative Breit-Wigner distribution up to the top mass `m` (GeV). The relativistic density is a
    Cauchy distribution in m^2, the non-relativistic one a Cauchy distribution in m.
    """
    m = np.asarray(m, dtype=float)
    if relativistic:
        return np.arctan((m ** 2 - mass ** 2) / (mass * width)) / np.pi
    return np.arctan(2.0 * (m - mass) / width) / np.pi


def _bin_probs(edges, mass: float, width: float, relativistic: bool = True):
    """
    Probability of the Breit-Wigner in every bin with the given `edges`, integrated exactly.
    """
    return np.diff(_cdf(edges, mass, width, relativistic))


def _hessian(func, x, steps):
    """
    Numerical Hessian of `func` at `x` with central differences.
    """
    x = np.asarray(x, dtype=float)
    n = len(x)
    f0 = func(x)
    hess = np.zeros((n, n))
    for i in range(n):
        ei = np.zeros(n)
        ei[i] = steps[i]
        hess[i, i] = (func(x + ei) - 2.0 * f0 + func(x - ei)) / steps[i] ** 2
        for j in range(i + 1, n):
            ej = np.zeros(n)
            ej[j] = steps[j]
            hess[i, j] = hess[j, i] = (
                func(x + ei + ej) - func(x + ei - ej) - func(x - ei + ej) + func(x - ei - ej)
            ) / (4.0 * steps[i] * steps[j])
    return hess


def _fit_bw(edges, values, variances, window, start, relativistic: bool = True) -> dict:
    """
    Fit mass and width of a Breit-Wigner to a binned distribution inside `window` (lo, hi), using the bins
    that lie entirely inside it. The normalisation is profiled out (it is fixed by the total count in the
    window). `start` is the (mass, width) the minimisation starts from.
    """
    edges = np.asarray(edges, dtype=float)
    values = np.asarray(values, dtype=float)
    variances = np.asarray(variances, dtype=float)
    lo, hi = window

    inside = np.flatnonzero((edges[:-1] >= lo - 1e-9) & (edges[1:] <= hi + 1e-9))
    if len(inside) < 5:
        raise ValueError(f"fit window {window} contains fewer than 5 whole bins")
    first, last = inside[0], inside[-1] + 1
    fit_edges = edges[first:last + 1]
    n, var = values[first:last], variances[first:last]

    # effective counts for weighted events: n / k with k = sum(w^2) / sum(w), so that the total
    # carries the effective statistics
    k = var.sum() / n.sum() if n.sum() > 0 else 1.0
    n_eff = n / k
    n_tot = n_eff.sum()

    def nll(par):
        mass, width = par
        if mass <= 0.0 or width <= 0.0:
            return np.inf
        p = _bin_probs(fit_edges, mass, width, relativistic)
        if p.sum() <= 0.0:
            return np.inf
        mu = n_tot * np.clip(p / p.sum(), 1e-300, None)
        return float(np.sum(mu - n_eff * np.log(mu)))

    res = sopt.minimize(nll, x0=np.array(start, dtype=float), method="Nelder-Mead",
        options={"xatol": 1e-7, "fatol": 1e-9, "maxiter": 4000})
    mass, width = res.x

    mass_err = width_err = corr = np.nan
    hess = _hessian(nll, res.x, (0.01, 0.01))
    if np.all(np.linalg.eigvalsh(hess) > 0):
        cov = np.linalg.inv(hess)
        mass_err, width_err = np.sqrt(np.diag(cov))
        corr = cov[0, 1] / (mass_err * width_err)

    # Poisson deviance of the best fit; only meaningful where the bins hold a few effective events
    p = _bin_probs(fit_edges, mass, width, relativistic)
    mu = n_tot * p / p.sum()
    nonzero = n_eff > 0
    deviance = 2.0 * np.sum(mu - n_eff)
    deviance += 2.0 * np.sum(n_eff[nonzero] * np.log(n_eff[nonzero] / mu[nonzero]))

    return {
        "mass": float(mass), "width": float(width),
        "mass_err": float(mass_err), "width_err": float(width_err), "corr": float(corr),
        "deviance": float(deviance), "ndf": int(len(n) - 3), "n_eff": float(n_tot),
        "window": (float(fit_edges[0]), float(fit_edges[-1])), "success": bool(res.success),
        "scale": float(n.sum() / p.sum()),  # sum of weights per unit probability, to draw the fit
    }


def _tail_rows(edges, values, variances, mass: float, width: float, relativistic: bool = True,
        offsets=(5.0, 10.0, 20.0, 30.0)) -> list:
    """
    Observed against fitted fraction of the events beyond `mass` +- x, relative to all events inside the
    histogram range. The cut is moved to the nearest bin edge. Returns rows
    (label, cut, observed, expected, observed / expected, effective events observed).
    """
    edges = np.asarray(edges, dtype=float)
    total = values.sum()
    total_cdf = _cdf(edges[-1], mass, width, relativistic) - _cdf(edges[0], mass, width, relativistic)
    cum_w = np.concatenate([[0.0], np.cumsum(values)])
    cum_w2 = np.concatenate([[0.0], np.cumsum(variances)])

    rows = []
    for x in offsets:
        for side in ("low", "high"):
            target = mass - x if side == "low" else mass + x
            if not edges[0] < target < edges[-1]:
                continue
            i = int(np.argmin(np.abs(edges - target)))
            if side == "low":
                w, w2 = cum_w[i], cum_w2[i]
                expected = _cdf(edges[i], mass, width, relativistic) - _cdf(edges[0], mass, width, relativistic)
                label = f"m < M-{x:g}"
            else:
                w, w2 = cum_w[-1] - cum_w[i], cum_w2[-1] - cum_w2[i]
                expected = _cdf(edges[-1], mass, width, relativistic) - _cdf(edges[i], mass, width, relativistic)
                label = f"m > M+{x:g}"
            observed = w / total
            expected = expected / total_cdf
            n_eff = w ** 2 / w2 if w2 > 0 else 0.0
            ratio = observed / expected if expected > 0 else np.nan
            rows.append((label, float(edges[i]), observed, expected, ratio, n_eff))
    return rows


def _format_table(title: str, headers, rows) -> str:
    rows = [[str(c) for c in row] for row in rows]
    widths = [max(len(c) for c in col) for col in zip(headers, *rows)]
    line = "  ".join("{:<%d}" % w for w in widths)
    out = [title, line.format(*headers), line.format(*("-" * w for w in widths))]
    out += [line.format(*row) for row in rows]
    return "\n".join(out)


def _as_bool(value) -> bool:
    return value.lower() not in ("false", "0", "no") if isinstance(value, str) else bool(value)


#
# plot function
#

def plot_gen_mass_fit(
    hists,
    config_inst,
    category_inst,
    variable_insts,
    shift_insts,
    cms_label: str | None = None,
    fit_window: tuple | None = None,
    relativistic: bool | str = True,
    plot_rebin: int | str = 5,
    table_file: str | None = None,
    variable_settings: dict | None = None,
    **kwargs,
):
    """
    Fit a Breit-Wigner to the gen top (or antitop) mass histogram of the summed MC processes, draw the
    histogram, the fit and the nominal Breit-Wigner of `ttbar_reco_settings`, and log the tables described
    in the module docstring. Options via ``--general-settings``, e.g.

    .. code-block:: bash

        --general-settings "fit_window=157.5;187.5,relativistic=True,plot_rebin=5,table_file=/path/tables.txt"

    - `fit_window`: mass range of the headline fit, default: nominal mass +- 15 GeV
    - `relativistic`: Breit-Wigner form that is drawn, default True (both are fitted and tabulated)
    - `plot_rebin`: merge this many bins for the drawing only, the fits use the full binning (default 5)
    - `table_file`: also write the tables to a text file. The variable name is appended to the file name
      (`tables.txt` becomes `tables_gen_mt_wide.txt`), so that several variables do not overwrite each other
    """
    variable_inst = variable_insts[0]
    settings = config_inst.x.ttbar_reco_settings
    mass_cfg, width_cfg = float(settings.gen_top_mass), float(settings.gen_top_width)
    relativistic = _as_bool(relativistic)
    plot_rebin = int(plot_rebin)
    window = (mass_cfg - 15.0, mass_cfg + 15.0)
    if fit_window:
        window = tuple(float(x) for x in law.util.make_tuple(fit_window))
    if len(window) != 2:
        raise ValueError(f"fit_window needs two values 'lo;hi', got {fit_window!r}")

    hists, _ = apply_variable_settings(hists, variable_insts, variable_settings)
    if len(shift_insts) == 1:
        hists = remove_residual_axis(hists, "shift")
    else:
        hists = remove_residual_axis(hists, "shift", select_value="nominal")

    mc_hists = {proc_inst: h for proc_inst, h in hists.items() if not proc_inst.is_data}
    if not mc_hists:
        raise ValueError("plot_gen_mass_fit needs at least one MC process")
    h = sum_hists(list(mc_hists.values()))

    edges = h.axes[0].edges
    view = h.view(flow=True)
    all_values = np.asarray(view["value"] if view.dtype.names else view, dtype=float)
    all_variances = np.asarray(view["variance"] if view.dtype.names else view, dtype=float)
    values, variances = all_values[1:-1], all_variances[1:-1]
    total_all = all_values.sum()

    #
    # fits and tables
    #

    start = (mass_cfg, width_cfg)
    fits = {rel: _fit_bw(edges, values, variances, window, start, rel) for rel in (True, False)}
    fit = fits[relativistic]

    def fit_row(label, f):
        pull_m = (f["mass"] - mass_cfg) / f["mass_err"] if f["mass_err"] > 0 else np.nan
        pull_w = (f["width"] - width_cfg) / f["width_err"] if f["width_err"] > 0 else np.nan
        return (
            label,
            f"{f['mass']:.4f} +- {f['mass_err']:.4f}", f"{pull_m:+.1f}",
            f"{f['width']:.4f} +- {f['width_err']:.4f}", f"{pull_w:+.1f}",
            f"{f['corr']:+.2f}", f"{f['deviance']:.0f} / {f['ndf']}", f"{f['n_eff']:.0f}",
        )

    tables = [_format_table(
        f"Breit-Wigner fit of {variable_inst.name} in [{fits[True]['window'][0]:g}, {fits[True]['window'][1]:g}] GeV "
        f"(reference: M = {mass_cfg:g} GeV, Gamma = {width_cfg:g} GeV)",
        ("form", "M [GeV]", "pull", "Gamma [GeV]", "pull", "corr", "deviance / ndf", "N_eff"),
        [fit_row("relativistic", fits[True]), fit_row("non-relativistic", fits[False])],
    )]

    stability = []
    for half in (5.0, 10.0, 15.0, 25.0, 40.0):
        lo, hi = max(mass_cfg - half, edges[0]), min(mass_cfg + half, edges[-1])
        try:
            f = _fit_bw(edges, values, variances, (lo, hi), start, relativistic)
        except ValueError:
            continue
        stability.append((f"M0 +- {half:g}", *fit_row("", f)[1:]))
    tables.append(_format_table(
        f"Fit window scan ({'relativistic' if relativistic else 'non-relativistic'})",
        ("window", "M [GeV]", "pull", "Gamma [GeV]", "pull", "corr", "deviance / ndf", "N_eff"),
        stability,
    ))

    tail_rows = _tail_rows(edges, values, variances, fit["mass"], fit["width"], relativistic)
    tables.append(_format_table(
        f"Tails relative to the fit (fractions of the events inside [{edges[0]:g}, {edges[-1]:g}] GeV)",
        ("region", "cut [GeV]", "observed", "fit", "obs / fit", "N_eff observed"),
        [
            (lab, f"{cut:.1f}", f"{obs:.3e}", f"{exp:.3e}", f"{ratio:.2f}", f"{n:.0f}")
            for lab, cut, obs, exp, ratio, n in tail_rows
        ],
    ))

    # range of the width templates (gen_mt axis); the width weights are 1 outside of it
    try:
        axis_cfg = config_inst.get_variable("gen_mt")
        axis_range = (float(axis_cfg.x_min), float(axis_cfg.x_max))
    except Exception:
        axis_range = (150.0, 195.0)
    i_lo, i_hi = np.argmin(np.abs(edges - axis_range[0])), np.argmin(np.abs(edges - axis_range[1]))
    out_obs = (values[:i_lo].sum() + values[i_hi:].sum()) / values.sum()

    def fit_cdf(m):
        return _cdf(m, fit["mass"], fit["width"], relativistic)

    cdf_all = fit_cdf(edges[-1]) - fit_cdf(edges[0])
    cdf_in = fit_cdf(edges[i_hi]) - fit_cdf(edges[i_lo])
    nonzero = np.flatnonzero(values > 0)
    populated = "empty"
    if len(nonzero):
        populated = f"{edges[nonzero[0]]:.1f} - {edges[nonzero[-1] + 1]:.1f}"
    tables.append(_format_table(
        "Summary",
        ("quantity", "value"),
        [
            ("populated mass range [GeV]", populated),
            ("below the histogram range (incl. no gen top)", f"{all_values[0] / total_all:.3e}"),
            ("above the histogram range", f"{all_values[-1] / total_all:.3e}"),
            (f"outside the template axes [{axis_range[0]:g}, {axis_range[1]:g}]: observed", f"{out_obs:.3e}"),
            (f"outside the template axes [{axis_range[0]:g}, {axis_range[1]:g}]: fit", f"{1.0 - cdf_in / cdf_all:.3e}"),
            ("sum of weights / effective events", f"{values.sum():.4g} / {values.sum() ** 2 / variances.sum():.0f}"),
        ],
    ))

    text = "\n\n".join(tables)
    logger.info(f"gen mass check for {variable_inst.name}, category {category_inst.name}:\n\n{text}\n")
    if table_file:
        # one file per plotted variable: the variable name is appended to the file name, before the extension
        root, ext = os.path.splitext(str(table_file))
        with open(f"{root}_{variable_inst.name}{ext}", "w") as f_out:
            f_out.write(text + "\n")

    #
    # drawing
    #

    if plot_rebin > 1:
        h_plot = h[::hist.rebin(plot_rebin)]
    else:
        h_plot = h
    plot_edges = h_plot.axes[0].edges
    view = h_plot.view(flow=False)
    y = np.asarray(view["value"] if view.dtype.names else view, dtype=float)
    y_var = np.asarray(view["variance"] if view.dtype.names else view, dtype=float)

    curve_fit = fit["scale"] * _bin_probs(plot_edges, fit["mass"], fit["width"], relativistic)
    # nominal Breit-Wigner of the config, scaled to the same yield inside the fit window
    p_cfg = _bin_probs(edges, mass_cfg, width_cfg, relativistic)
    in_window = np.flatnonzero((edges[:-1] >= fit["window"][0] - 1e-9) & (edges[1:] <= fit["window"][1] + 1e-9))
    first, last = in_window[0], in_window[-1]
    scale_cfg = values[first:last + 1].sum() / p_cfg[first:last + 1].sum()
    curve_cfg = scale_cfg * _bin_probs(plot_edges, mass_cfg, width_cfg, relativistic)

    plt.style.use(mplhep.style.CMS)
    fig, (ax, rax) = plt.subplots(2, 1, sharex=True, gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05})

    ax.step(plot_edges, np.append(y, y[-1]), where="post", color="black", linewidth=1.2, label="MC")
    ax.step(plot_edges, np.append(curve_fit, curve_fit[-1]), where="post", color="red", linewidth=1.5,
        label=f"{'rel.' if relativistic else 'non-rel.'} BW fit")
    ax.step(plot_edges, np.append(curve_cfg, curve_cfg[-1]), where="post", color="gray", linewidth=1.2,
        linestyle="--", label=rf"nominal ($M$ = {mass_cfg:g}, $\Gamma$ = {width_cfg:g})")
    for a in (ax, rax):
        a.axvspan(fit["window"][0], fit["window"][1], color="red", alpha=0.07, linewidth=0)
        for edge in axis_range:
            a.axvline(edge, color="green", linestyle=":", linewidth=1.0)
    ax.set_yscale("log")
    positive = y[y > 0]
    ax.set_ylim(0.3 * positive.min() if len(positive) else 1e-3, 5.0 * max(y.max(), 1.0))
    ax.set_ylabel(f"Events / {np.diff(plot_edges)[0]:g} GeV", ha="right", y=1.0)
    ax.legend(loc="upper left", fontsize=13)
    ax.text(
        0.97, 0.95,
        rf"$M$ = {fit['mass']:.3f} $\pm$ {fit['mass_err']:.3f} GeV" + "\n"
        rf"$\Gamma$ = {fit['width']:.3f} $\pm$ {fit['width_err']:.3f} GeV" + "\n"
        rf"dev/ndf = {fit['deviance']:.0f}/{fit['ndf']}",
        transform=ax.transAxes, ha="right", va="top", fontsize=14,
    )
    ax.text(
        0.97, 0.62, f"{category_inst.label or ''}\nfit window (shaded)\ntemplate axes (dotted)",
        transform=ax.transAxes, ha="right", va="top", fontsize=11,
    )

    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(curve_fit > 0, y / curve_fit, np.nan)
        ratio_err = np.where(curve_fit > 0, np.sqrt(y_var) / curve_fit, np.nan)
    centers = 0.5 * (plot_edges[:-1] + plot_edges[1:])
    rax.errorbar(centers, ratio, yerr=ratio_err, fmt="o", color="black", markersize=2.5, linewidth=0.8)
    rax.axhline(1.0, color="red", linewidth=1.0)
    rax.set_ylim(0.0, 2.0)
    rax.set_ylabel("MC / fit")
    rax.set_xlabel(variable_inst.get_full_x_title(unit_format="{title} ({unit})"), ha="right", x=1.0)
    rax.set_xlim(plot_edges[0], plot_edges[-1])

    if cms_label != "skip":
        mplhep.cms.label(
            ax=ax,
            llabel=_CMS_LABELS.get(cms_label or "pw", cms_label),
            data=False,
            rlabel=f"({config_inst.campaign.ecm:g} TeV)",
            fontsize=18,
        )

    return fig, (ax, rax)
