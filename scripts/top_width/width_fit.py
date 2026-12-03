#!/usr/bin/env python
# coding: utf-8

"""
Top-width fit, step 3a (signal only, proof of concept): runs the checks of `uic.fit.width_fit` on template files.

For every file it prints
  1. the Asimov fit at several true widths: the fit must return the true width, and the interval is the expected
     statistical error of the data (at the luminosity of the templates, times --scale);
  2. the leave-one-out closure of the interpolation in Gamma;
  3. pseudo-experiments at the same widths, in three variants: fluctuated data (pulls, linearity), fluctuated
     templates (the spread is the statistical uncertainty of the templates, i.e. of the MC sample), and both.
With several files it ends with the ratio of the expected errors (e.g. `mlb_btagged` against `mlb`).

It needs numpy, scipy and (for --output-dir) matplotlib, i.e. the columnar sandbox, and the repo on the Python path
(`source uic_setup.sh`):

    source uic_setup.sh
    PY=$(ls -d $CF_VENV_BASE/venv_columnar_dev_*/bin/python | head -1)
    D=<store>/.../cf.PlotWidthTemplates/.../tw_v1      # `law run cf.PlotWidthTemplates ... --print-output 0` shows it
    V=var_gen_mt_tmpl-gen_mtbar_tmpl
    $PY scripts/top_width/width_fit.py --output-dir fit_plots --templates \\
        $D/templates__proc_tt_sl__cat_incl__${V}-mlb.npz $D/templates__proc_tt_sl__cat_incl__${V}-mlb_btagged.npz

The statistics of the template files decide how large the template uncertainty is; the code is the same for the 2-file
sample and for the full dataset.
"""

import argparse
import os

import numpy as np

from uic.fit.width_fit import TemplateModel, asimov_fit, leave_one_out, load_templates, toy_fits


def table(title, headers, rows):
    """A plain text table with aligned columns."""
    rows = [[str(c) for c in row] for row in rows]
    widths = [max(len(c) for c in col) for col in zip(headers, *rows)]
    line = "  ".join("{:<%d}" % w for w in widths)
    lines = [title, line.format(*headers), line.format(*("-" * w for w in widths))]
    lines += [line.format(*row) for row in rows]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--templates", nargs="+", required=True, help="template .npz files")
    parser.add_argument("--gamma-true", nargs="+", type=float, default=[0.7, 1.0, 1.33, 2.0, 3.0],
                        help="true widths of the pseudo-data in GeV (default: %(default)s)")
    parser.add_argument("--gamma-range", nargs=2, type=float, default=[0.1, 5.0],
                        help="range of the fit in GeV (default: %(default)s)")
    parser.add_argument("--reco-range", nargs=2, type=float, default=None,
                        help="fit only the reco bins inside this range (default: all)")
    parser.add_argument("--toys", type=int, default=300, help="pseudo-experiments per width and variant")
    parser.add_argument("--scale", type=float, default=1.0,
                        help="scale of the number of events of the pseudo-data (1 = luminosity of the templates)")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--output-dir", default=None, help="write plots (needs matplotlib) and the tables here")
    args = parser.parse_args()

    rng = np.random.default_rng(args.seed)
    out_lines, expected = [], {}

    def emit(text=""):
        print(text)
        out_lines.append(text)

    for path in args.templates:
        templates = load_templates(path)
        meta = templates["meta"]
        name = f"{meta['category']} {meta['observable']}"
        model = TemplateModel(templates, tuple(args.gamma_range), tuple(args.reco_range) if args.reco_range else None)
        emit("=" * 100)
        emit(f"{name}: {os.path.basename(path)}")
        emit(f"  {len(model.nodes)} grid points in [{model.gamma_min:g}, {model.gamma_max:g}] GeV, "
             f"{int(model.fit_bins.sum())} reco bins, nominal yield {model.predict(model.width_0).sum():.4g} events, "
             f"x{args.scale:g}; MC effective events at the nominal width: "
             f"{templates['n_eff'][int(np.argmin(np.abs(templates['gammas'] - model.width_0)))]:.0f}")
        emit()

        # 1. Asimov
        rows = []
        for g in args.gamma_true:
            r = asimov_fit(model, g, args.scale)
            rows.append((f"{g:g}", f"{r['gamma']:.6f}", f"{r['gamma'] - g:+.1e}", f"{r['err_lo']:.4f}",
                         f"{r['err_hi']:.4f}", f"{r['sigma']:.4f}", f"{100 * r['sigma'] / g:.2f}"))
            expected[(name, g)] = r["sigma"]
        emit(table("1. Asimov fits (pseudo-data = the prediction)",
                   ("true [GeV]", "fitted", "fitted - true", "err low", "err high", "sigma_stat [GeV]",
                    "sigma / Gamma [%]"),
                   rows))
        emit()

        # 2. interpolation closure on the real templates
        test_points = [g for g in templates["gammas"]
                       if model.gamma_min + 0.25 <= g <= model.gamma_max - 0.25 and abs(g * 10 - round(g * 10)) < 1e-6]
        rows = [(f"{g:g}", f"{bias:+.2e}", f"{sigma:.4f}", f"{ratio:+.3f}")
                for g, bias, sigma, ratio in leave_one_out(templates, test_points[::3], tuple(args.gamma_range),
                                                           tuple(args.reco_range) if args.reco_range else None)]
        emit(table("2. Interpolation closure: grid point left out, fit of its exact template "
                   "(the spline bridges a gap of 0.2 GeV)",
                   ("gamma [GeV]", "fitted - true", "sigma_stat", "bias / sigma_stat"), rows))
        emit()

        # 3. toys (skipped with --toys 0: then only the single fits of 1. and the interpolation check of 2. are done)
        toy_results = {}
        if args.toys > 0:
            variants = (("data", True, False), ("templates", False, True), ("both", True, True))
            rows = []
            for g in args.gamma_true:
                for label, fluct_data, fluct_templ in variants:
                    t = toy_fits(model, g, args.toys, rng, fluct_data, fluct_templ, args.scale)
                    toy_results[(g, label)] = t
                    n = len(t["gamma"])
                    rows.append((f"{g:g}", label, n, t["n_failed"], f"{np.mean(t['gamma']) - g:+.4f}",
                                 f"{np.std(t['gamma']):.4f}", f"{np.mean(t['sigma']):.4f}",
                                 f"{np.mean(t['pull']):+.2f}", f"{np.std(t['pull']):.2f}"))
            emit(table(f"3. Pseudo-experiments ({args.toys} per row): 'data' fluctuates the data, 'templates' the "
                       "templates within their MC statistics, 'both' both",
                       ("true [GeV]", "fluctuated", "fits", "failed", "mean(fit - true)", "std(fit)",
                        "mean sigma_fit", "pull mean", "pull std"), rows))
            emit()

        if args.output_dir:
            os.makedirs(args.output_dir, exist_ok=True)
            plot(args.output_dir, meta, model, args, toy_results)

    # comparison of the files at the same true width
    names = sorted({n for n, _ in expected})
    if len(names) > 1:
        ref = names[0]
        rows = [(f"{g:g}", *(f"{expected[(n, g)]:.4f}" for n in names),
                 *(f"{expected[(n, g)] / expected[(ref, g)]:.3f}" for n in names[1:])) for g in args.gamma_true]
        emit("=" * 100)
        emit(table("Expected statistical error (Asimov) of the files, and its ratio to the first one",
                   ("true [GeV]", *names, *(f"{n} / {ref}" for n in names[1:])), rows))

    if args.output_dir:
        with open(os.path.join(args.output_dir, "width_fit_tables.txt"), "w") as f:
            f.write("\n".join(out_lines) + "\n")
        print(f"plots and tables written to {args.output_dir}")


def plot(output_dir, meta, model, args, toy_results):
    """Three panels per file: the likelihood curve, the pulls and the linearity."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from uic.fit.width_fit import q_curve

    # without toys only the likelihood curve is drawn
    n_panels = 3 if toy_results else 1
    fig, axes = plt.subplots(1, n_panels, figsize=(6 * n_panels, 5.5), squeeze=False)
    axes = axes[0]
    title = f"{meta['category']} {meta['observable']}"
    path = os.path.join(output_dir, f"width_fit_{meta['category']}_{meta['observable']}.png")

    # q(Gamma) of the Asimov data at the nominal width
    ax = axes[0]
    g0 = model.width_0
    scan = np.linspace(max(g0 - 0.15, model.gamma_min), min(g0 + 0.15, model.gamma_max), 301)
    q, _ = q_curve(model, args.scale * model.predict(g0), scan)
    ax.plot(scan, q - q.min(), color="black")
    ax.axhline(1.0, color="gray", linestyle=":")
    ax.set_xlabel(r"$\Gamma_t$ [GeV]")
    ax.set_ylabel(r"$q - q_{min}$")
    ax.set_title(f"{title}: Asimov at {g0:g} GeV")

    if not toy_results:
        fig.tight_layout()
        fig.savefig(path, dpi=80)
        plt.close(fig)
        return

    # pulls of the data toys at the true width closest to the nominal one
    ax = axes[1]
    g_ref = min(args.gamma_true, key=lambda g: abs(g - g0))
    pulls = toy_results[(g_ref, "data")]["pull"]
    ax.hist(pulls, bins=20, density=True, color="tab:blue", alpha=0.7)
    x = np.linspace(-4, 4, 200)
    ax.plot(x, np.exp(-0.5 * x ** 2) / np.sqrt(2 * np.pi), color="red")
    ax.set_xlabel("pull")
    ax.set_title(f"pulls, data fluctuated, true {g_ref:g} GeV: {pulls.mean():+.2f} +- {pulls.std():.2f}")

    # linearity: mean fitted - true against true, with the spread of the fits as error bars, data and templates
    ax = axes[2]
    for label, color, shift in (("data", "tab:blue", -0.01), ("templates", "tab:red", 0.01)):
        g_true = np.array(args.gamma_true)
        mean = [np.mean(toy_results[(g, label)]["gamma"]) - g for g in args.gamma_true]
        std = [np.std(toy_results[(g, label)]["gamma"]) for g in args.gamma_true]
        ax.errorbar(g_true + shift, mean, yerr=std, fmt="o", color=color, label=f"{label} fluctuated")
    ax.axhline(0.0, color="black", linewidth=0.8)
    ax.set_xlabel(r"true $\Gamma_t$ [GeV]")
    ax.set_ylabel(r"fitted $-$ true [GeV] (bars: std of the fits)")
    ax.legend()
    ax.set_title("linearity")

    fig.tight_layout()
    fig.savefig(path, dpi=80)
    plt.close(fig)


if __name__ == "__main__":
    main()
