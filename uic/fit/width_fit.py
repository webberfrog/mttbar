# coding: utf-8

"""
Fit of the top-quark width to the Gamma templates (step 3a of TOP_WIDTH_PLAN.md): the signal-only proof of concept.

This module needs only numpy and scipy (no columnflow): it reads the `.npz` files that `cf.PlotWidthTemplates`
writes, so it runs in any environment that has scipy, for instance the columnar sandbox.

The idea (formulas of section 2.5 and 2.6 of the plan)
-------------------------------------------------------
For a hypothesis Gamma the prediction in reco bin i is nu * T_i(Gamma), where T_i(Gamma) is the template and nu a free
signal normalisation. The data counts d_i are Poisson distributed around it. The quantity that is scanned is

    q(Gamma) = -2 ln L(Gamma, nu_hat(Gamma)) + const

with the normalisation profiled out. For a Poisson likelihood that has a closed form, nu_hat = sum(d) / sum(T), so no
inner minimisation is needed. The measured width is the minimum of q, and its uncertainty the distance to where q
has risen by 1 (the profile-likelihood interval). Where that interval is asymmetric both sides are reported.

Why the templates are interpolated in Gamma
-------------------------------------------
The templates exist for the 55 Gamma values of the ATLAS grid (steps of 0.1 GeV). The expected statistical error of
the data at the full luminosity is about 0.02-0.03 GeV, smaller than the grid step, so the minimum cannot be found by
fitting a parabola through the grid points. Instead every reco bin is interpolated in Gamma with a cubic spline
(`TemplateModel`), which is smooth because the templates are (they are weighted sums of the same events with a smooth
weight). The grid itself is not changed. `leave_one_out` measures how good this is by removing one grid point at a
time and fitting the exact template of that point.

What is here
------------
- `load_templates`, `TemplateModel`: reading the files, interpolating in Gamma, selecting the bins to fit;
- `q_curve`, `fit_gamma`: the likelihood scan and the interval;
- `asimov_fit`: fit to the prediction itself (no fluctuations): the expected statistical error;
- `toy_fits`: pseudo-experiments, with fluctuated data (Poisson), fluctuated templates (as ATLAS did for the template
  statistical uncertainty), or both, giving pulls and linearity;
- `leave_one_out`: the interpolation closure test on the real templates.
"""

from __future__ import annotations

import json

import numpy as np
from scipy import interpolate, optimize, special

# version of the template files this module understands (see `save_template_set` in the plotting module)
FORMAT_VERSION = 1


#
# reading the templates
#

def load_templates(filename: str) -> dict:
    """
    Read a template file: the arrays `gammas` (K,), `reco_edges` (R + 1,), `values` and `variances` (K, R + 2, with
    the underflow and overflow bin first and last), `n_eff` (K,), and the metadata as a dict `meta`.
    """
    with np.load(filename, allow_pickle=False) as data:
        out = {key: np.array(data[key]) for key in ("gammas", "reco_edges", "values", "variances", "n_eff")}
        out["meta"] = json.loads(str(data["meta"]))
    if out["meta"].get("format") != FORMAT_VERSION:
        raise ValueError(f"{filename}: template format {out['meta'].get('format')}, expected {FORMAT_VERSION}")
    return out


def select_bins(reco_edges, reco_range=None) -> np.ndarray:
    """
    Indices (into the R bins without the flow bins) of the reco bins that lie completely inside `reco_range`
    (lo, hi), all of them if it is None.
    """
    edges = np.asarray(reco_edges, dtype=float)
    if reco_range is None:
        return np.arange(len(edges) - 1)
    lo, hi = reco_range
    inside = (edges[:-1] >= lo - 1e-9) & (edges[1:] <= hi + 1e-9)
    if not inside.any():
        raise ValueError(f"no reco bin inside the range {reco_range}")
    return np.flatnonzero(inside)


#
# the model: templates as a smooth function of Gamma
#

class TemplateModel:
    """
    The signal prediction as a function of Gamma: the templates of the grid, interpolated per reco bin with a cubic
    spline. Only the bins in `bins` (no flow bins) and the Gamma values inside `gamma_range` are used.

    `drop` removes grid points from the interpolation (for the leave-one-out test); the removed templates stay
    available through `exact`.

    `rel_err` is the relative statistical uncertainty of each bin of the nominal template, from the MC statistics; it
    is used to fluctuate the templates in the toys.
    """

    def __init__(self, templates: dict, gamma_range=(0.1, 5.0), reco_range=None, drop=()):
        gammas = np.asarray(templates["gammas"], dtype=float)
        bins = select_bins(templates["reco_edges"], reco_range)
        # drop the flow bins (first and last column), then keep the chosen bins
        values = np.asarray(templates["values"], dtype=float)[:, 1:-1][:, bins]
        variances = np.asarray(templates["variances"], dtype=float)[:, 1:-1][:, bins]

        self.bins = bins
        self.edges = np.asarray(templates["reco_edges"], dtype=float)[bins[0]:bins[-1] + 2]
        self.width_0 = float(templates["meta"]["width_0"])

        # the stored templates by Gamma, for `exact`
        self._table = {round(float(g), 6): v for g, v in zip(gammas, values)}

        # nodes of the spline: inside the range and not dropped
        in_range = (gammas >= gamma_range[0] - 1e-9) & (gammas <= gamma_range[1] + 1e-9)
        dropped = np.isin(np.round(gammas, 6), np.round(np.asarray(drop, dtype=float), 6))
        keep = in_range & ~dropped
        if keep.sum() < 4:
            raise ValueError("a cubic spline needs at least 4 Gamma values")
        self.nodes = gammas[keep]
        self._spline = interpolate.CubicSpline(self.nodes, values[keep], axis=0)
        self.gamma_min, self.gamma_max = float(self.nodes[0]), float(self.nodes[-1])

        # relative MC statistical uncertainty of the nominal template, bin by bin
        i0 = int(np.argmin(np.abs(gammas - self.width_0)))
        with np.errstate(divide="ignore", invalid="ignore"):
            rel = np.where(values[i0] > 0, np.sqrt(variances[i0]) / values[i0], 0.0)
        self.rel_err = rel

        # bins without any MC cannot be predicted (the Poisson likelihood would divide by zero): leave them out
        self.fit_bins = values[i0] > 0

    def predict(self, gamma):
        """
        Expected content of the fitted bins for `gamma` (a number: shape (n_bins,), or an array: (n, n_bins)),
        for a signal normalisation of 1. Bins without MC are removed.
        """
        return self._spline(gamma)[..., self.fit_bins]

    def exact(self, gamma: float):
        """The stored (not interpolated) template of a grid value `gamma`, fitted bins only."""
        return self._table[round(float(gamma), 6)][self.fit_bins]


#
# likelihood and fit
#

def q_curve(model: TemplateModel, data, gammas, factors=None) -> tuple:
    """
    q(Gamma) for the data `data` (counts of the fitted bins) at every value in `gammas`, with the normalisation
    profiled out. `factors` (per bin) multiplies the templates; the toys use it to fluctuate the templates.
    Returns (q, nu_hat), both with the shape of `gammas`.

    q is the Poisson deviance 2 * sum(mu - d + d ln(d / mu)), which equals -2 ln L up to a Gamma-independent
    constant, so differences of q are the usual likelihood-ratio statistic.
    """
    data = np.asarray(data, dtype=float)
    gammas = np.atleast_1d(np.asarray(gammas, dtype=float))
    templ = model.predict(gammas)  # (n, n_bins)
    if factors is not None:
        templ = templ * factors
    # the best normalisation for a Poisson likelihood: the one that makes the total prediction equal the total data
    nu = data.sum() / templ.sum(axis=1)
    mu = np.clip(nu[:, None] * templ, 1e-300, None)
    # xlogy(d, d / mu) is d ln(d / mu), and 0 where d = 0
    q = 2.0 * np.sum(mu - data + special.xlogy(data, data / mu), axis=1)
    return q, nu


def fit_gamma(model: TemplateModel, data, factors=None, n_scan: int = 801) -> dict:
    """
    Find the Gamma that minimises q, and the interval where q stays within 1 of the minimum.

    A coarse scan over the whole range finds the global minimum (so a local one cannot trap the fit), a bounded
    minimisation around it refines it, and a root search on each side finds the points where q = q_min + 1.
    Returns `gamma`, `err_lo`, `err_hi` (distances to the interval ends, NaN if an end is outside the range),
    `sigma` (their mean), `q_min`, `nu` and `at_boundary` (the minimum is at the edge of the Gamma range).
    """
    data = np.asarray(data, dtype=float)
    scan = np.linspace(model.gamma_min, model.gamma_max, n_scan)
    q_scan, _ = q_curve(model, data, scan, factors)
    i_min = int(np.argmin(q_scan))

    def q_at(g):
        return float(q_curve(model, data, np.array([g]), factors)[0][0])

    # refine inside the two neighbouring scan points
    lo, hi = scan[max(i_min - 1, 0)], scan[min(i_min + 1, n_scan - 1)]
    res = optimize.minimize_scalar(q_at, bounds=(lo, hi), method="bounded", options={"xatol": 1e-7})
    g_hat, q_min = float(res.x), float(res.fun)

    def edge(side):
        # the end of the interval: where q - q_min - 1 changes sign between g_hat and the end of the Gamma range
        end = model.gamma_min if side < 0 else model.gamma_max
        f = lambda g: q_at(g) - q_min - 1.0  # noqa: E731
        if f(end) < 0 or np.isclose(end, g_hat):
            return np.nan  # q never rises by 1 inside the range
        return abs(optimize.brentq(f, *sorted((g_hat, end)), xtol=1e-8) - g_hat)

    err_lo, err_hi = edge(-1), edge(+1)
    sigma = 0.5 * (err_lo + err_hi) if np.isfinite(err_lo) and np.isfinite(err_hi) else np.nan
    nu = float(q_curve(model, data, np.array([g_hat]), factors)[1][0])
    at_boundary = bool(g_hat <= model.gamma_min + 1e-6 or g_hat >= model.gamma_max - 1e-6)
    return {"gamma": g_hat, "err_lo": err_lo, "err_hi": err_hi, "sigma": sigma, "q_min": q_min, "nu": nu,
            "at_boundary": at_boundary}


def asimov_fit(model: TemplateModel, gamma_true: float, scale: float = 1.0, factors=None) -> dict:
    """
    Fit to the prediction itself: the pseudo-data are `scale` * T(gamma_true), without any fluctuation. The fitted
    Gamma must be gamma_true (a closure test of the code), and the interval is the expected statistical error. `scale`
    changes the number of events (1 is the luminosity of the templates).
    """
    return fit_gamma(model, scale * model.predict(gamma_true), factors)


def toy_fits(
    model: TemplateModel,
    gamma_true: float,
    n_toys: int,
    rng: np.random.Generator,
    fluctuate_data: bool = True,
    fluctuate_templates: bool = False,
    scale: float = 1.0,
) -> dict:
    """
    Pseudo-experiments at `gamma_true`; returns the arrays `gamma`, `sigma` and `pull` = (gamma - gamma_true) / sigma
    of the toys whose fit has a defined interval, and the number `n_failed` of the others.

    - `fluctuate_data`: the pseudo-data are Poisson fluctuations around scale * T(gamma_true); otherwise that
      prediction itself;
    - `fluctuate_templates`: the templates used in the fit are varied within their MC statistical uncertainty, as ATLAS
      did for the template statistical uncertainty. Every bin gets one factor (1 + eps), eps ~ N(0, rel_err), that is
      the same for all Gamma: the templates are sums of the same MC events, so their fluctuations are correlated
      between Gamma values, and to first order the fluctuation is a common change of the bin content.
    """
    truth = scale * model.predict(gamma_true)
    gammas, sigmas = [], []
    n_failed = 0
    for _ in range(n_toys):
        data = rng.poisson(truth).astype(float) if fluctuate_data else truth
        factors = None
        if fluctuate_templates:
            factors = np.clip(1.0 + rng.normal(0.0, model.rel_err[model.fit_bins]), 1e-3, None)
        fit = fit_gamma(model, data, factors)
        if fit["at_boundary"] or not np.isfinite(fit["sigma"]):
            n_failed += 1
            continue
        gammas.append(fit["gamma"])
        sigmas.append(fit["sigma"])
    gammas, sigmas = np.array(gammas), np.array(sigmas)
    return {"gamma": gammas, "sigma": sigmas, "pull": (gammas - gamma_true) / sigmas, "n_failed": n_failed}


def leave_one_out(templates: dict, gammas_test, gamma_range=(0.1, 5.0), reco_range=None) -> list:
    """
    Closure of the interpolation: for every grid value in `gammas_test`, build the model without that grid point (so the
    spline must bridge a gap of two grid steps, twice the real spacing), fit the stored exact template of that point as
    pseudo-data, and return the rows (gamma, fitted gamma - gamma, sigma of the Asimov fit, bias / sigma).
    """
    rows = []
    for g in gammas_test:
        model = TemplateModel(templates, gamma_range, reco_range, drop=(g,))
        fit = fit_gamma(model, model.exact(g))
        sigma = asimov_fit(model, g)["sigma"]
        rows.append((float(g), fit["gamma"] - float(g), sigma, (fit["gamma"] - float(g)) / sigma))
    return rows
