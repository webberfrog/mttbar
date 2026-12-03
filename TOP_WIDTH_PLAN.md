# Top-quark width measurement: plan

Status as of 2026-12-03, branch `lauti` (includes `top_width`). This is the plan for the template method of
ATLAS, Eur. Phys. J. C 78 (2018) 129 ([ATLAS_top_width_measurement_2018.pdf](ATLAS_top_width_measurement_2018.pdf)).
What is already implemented and measured is in [TOP_WIDTH_PROGRESS.md](TOP_WIDTH_PROGRESS.md); this file is the
method, the histograms we need and the order of work.

The formulas use LaTeX (rendered by the VS Code Markdown preview and by GitHub).

## 1. Idea

The top width $\Gamma_t$ is the width of the Breit-Wigner distribution of the top mass. A larger $\Gamma_t$ puts more
events in the tails of that distribution, which changes the shape of reco-level observables slightly. We cannot simulate
every width, so one $t\bar{t}$ sample, generated with width $\Gamma_0$, is **reweighted event by event** to other
hypotheses. The reco-level histograms of the reweighted events are the **templates**. A binned likelihood fit then finds
the $\Gamma_t$ whose template (plus backgrounds) describes the data best.

The first observable is $m_{\ell b}$, the invariant mass of the lepton and the b-jet of the leptonic top. The second,
$\Delta R_{\min}(j_b, j_l)$, adds sensitivity from the hadronic side. ATLAS found that an $m_{\ell b}$-only fit
increases the total uncertainty by about 0.3 GeV, so $m_{\ell b}$ alone is a sensible first milestone.

The weight is computed from **gen-level (parton-level) quantities**; the **reco-level** quantity of the same event
is what is histogrammed. Data only has reco quantities, so the fit is always at reco level.

## 2. The math

### 2.1 Breit-Wigner density

With pole mass $M$ and width $\Gamma$ (the code uses the relativistic form by default, `relativistic=True`):

$$
f_\mathrm{rel}(m;\Gamma) = \frac{2m}{\pi}\,\frac{M\Gamma}{(m^2 - M^2)^2 + (M\Gamma)^2},
\qquad
f_\mathrm{nr}(m;\Gamma) = \frac{\Gamma}{2\pi}\,\frac{1}{(m - M)^2 + \Gamma^2/4}.
$$

Both integrate to 1 over $m$.

### 2.2 Event weight

Event $e$ has gen top mass $m_{t,e}$ and gen antitop mass $m_{\bar t,e}$. The sample was generated with width
$\Gamma_0$. The top and the antitop are treated as independent, so the weight is a product of two ratios:

$$
w_e(\Gamma) = \frac{f(m_{t,e};\Gamma)\, f(m_{\bar t,e};\Gamma)}{f(m_{t,e};\Gamma_0)\, f(m_{\bar t,e};\Gamma_0)} .
$$

### 2.3 Template

For hypothesis $\Gamma$, reco bin $i$, reco observable $x_e$ (here $m_{\ell b}$) and the usual event weight $W_e$
(luminosity, cross section, scale factors):

$$
T_i(\Gamma) = \sum_e W_e \, w_e(\Gamma)\, \mathbb{1}\!\left[x_e \in \mathrm{bin}\ i\right].
$$

For $\Gamma = \Gamma_0$ all $w_e = 1$ and $T_i$ is the plain MC histogram.

### 2.4 The same from a 3D histogram

`cf.CreateHistograms` fills one weight per variable, so the weights for many $\Gamma$ cannot be filled at once.
Instead, fill $N_{jki}$ = (gen $m_t$ bin $j$, gen $m_{\bar t}$ bin $k$, reco bin $i$) once, and apply the weights
afterwards. In each gen bin the weight is the expected ratio over the bin, i.e. the ratio of bin integrals (for events
distributed as $f(m;\Gamma_0)$ inside the bin):

$$
\bar w_j(\Gamma) = \frac{\int_{\mathrm{bin}\,j} f(m;\Gamma)\,\mathrm{d}m}{\int_{\mathrm{bin}\,j} f(m;\Gamma_0)\,\mathrm{d}m},
\qquad
T_i(\Gamma) = \sum_{j,k} \bar w_j(\Gamma)\,\bar w_k(\Gamma)\, N_{jki},
\qquad
\mathrm{Var}\,[T_i] = \sum_{j,k} \bar w_j^2\,\bar w_k^2\,\mathrm{Var}\,[N_{jki}].
$$

This is `_build_width_templates` in [uic/plotting/plot_functions_width.py](uic/plotting/plot_functions_width.py); the
bin integrals are approximated with `N_SUB = 16` sub-points per bin. Events outside the gen axes (or without a gen top)
keep weight 1, which is wrong in the Breit-Wigner tails for large $\Gamma$.

### 2.5 Prediction and likelihood

The signal normalisation $\nu_s$ floats; each background $b$ has yield $n_b$ and a shape $B_{b,i}$ that does not depend
on $\Gamma$:

$$
n_i(\Gamma) = \nu_s\, T_i(\Gamma) + \sum_b n_b\, \frac{B_{b,i}}{\sum_{i'} B_{b,i'}} .
$$

With data counts $d_i$, expected background yields $\hat n_b$ and their uncertainties $\sigma_b$ (the paper's Eq. 2):

$$
\mathcal{L}(\Gamma;\nu_s,\{n_b\}) = \prod_i \mathrm{Poisson}\!\left(d_i \mid n_i(\Gamma)\right)\;
\prod_b \mathrm{Gauss}\!\left(n_b \mid \hat n_b, \sigma_b\right).
$$

For several regions and both observables, the Poisson product runs over all their bins. The background parameters
are shared between regions as in the paper (one per background, except multijet, which has one per region).

### 2.6 Scan and result

For every $\Gamma$ in the grid, minimise over the nuisance parameters:

$$
q(\Gamma) = -2 \ln \mathcal{L}\!\left(\Gamma;\hat{\hat{\nu}}_s(\Gamma),\{\hat{\hat{n}}_b(\Gamma)\}\right).
$$

Fit a parabola to $q(\Gamma)$ around its minimum. The minimum is the measured $\hat\Gamma$, and the statistical
uncertainty $\sigma_\Gamma$ is where $q$ rises by 1:

$$
q(\Gamma) \approx q_\mathrm{min} + \frac{(\Gamma - \hat\Gamma)^2}{\sigma_\Gamma^2}.
$$

ATLAS grid: $\Gamma$ from 0.1 to 5.0 GeV in steps of 0.1 GeV, plus 0.01, 6, 7 and 8 GeV and the nominal 1.33 GeV
(55 templates). The top mass is fixed to 172.5 GeV; a shift of 0.5 GeV in $m_t$ moves $\hat\Gamma$ by up to about
0.2 GeV.

## 3. Histograms to produce

For each analysis region and each observable ($m_{\ell b}$ first):

| Histogram | Axes | Used for |
|---|---|---|
| Data | reco observable | $d_i$ |
| Signal ($t\bar t$ processes) | gen $m_t$, gen $m_{\bar t}$, reco observable (3D) | all templates $T_i(\Gamma)$, built afterwards |
| Backgrounds (single top, W+jets, Z+jets, diboson, QCD) | reco observable | $B_{b,i}$, no $\Gamma$ dependence |

The ATLAS regions are $e/\mu$ × (1 b-tag, $\geq 2$ b-tags) × (all jets $|\eta| \leq 1$, at least one jet $|\eta| > 1$),
i.e. 8 regions. QCD is data-driven (here: `data_fail_lepton_jet_2d`). All $t\bar t$ processes (`tt_sl`, `tt_dl`,
`tt_fh`) should be reweighted, not only `tt_sl`. For systematics, each histogram is also needed per shifted variation.

## 4. What the ATLAS analysis does that we do not do yet

| ATLAS | Here |
|---|---|
| KLFitter jet assignment with b-tagging in the event probability; leptonic b correct in 65 % (1 b-tag) / 75 % ($\geq 2$ b-tags) | chi2 on masses only; the leptonic b is right in 38 % ($\geq 1$ b-tag) / 51 % ($\geq 2$ b-tags) of the events, 69 % / 74 % if the paired jet is required to be b-tagged (step 0b) |
| Cut $\ln L > -50$ (fully correct events 13 % → 23 %) | none; `chi2pass` is the closest analogue |
| 8 regions | only e/mu |
| 55 templates | one-$\Gamma$ reweighting, plotted only |
| Pseudo-experiments for linearity and pulls | none |
| Systematics: JES, b-tag, ME generator, JER, colour reconnection, ... | none |

## 5. Known issues to resolve first

1. ~~Sample $m_t$ and $\Gamma_0$ are unverified.~~ **Resolved 2026-12-03 (step 0a):** $M = 172.49$ GeV and
   $\Gamma_0 = 1.325 \pm 0.006$ GeV, consistent with the assumed 172.5 and 1.33 GeV. Between about 100 and 244 GeV the
   gen mass follows a Breit-Wigner (the low-mass tail is 1.2-1.7 times above it; with 2 files taken as Breit-Wigner
   enough, to be revisited with more statistics). **Beyond that range the sample is truncated:** no events above
   244 GeV where a Breit-Wigner predicts about 154 of 63,097, and a deficit below 100 GeV; the far off-shell tails of
   large-width templates are therefore missing. Details in TOP_WIDTH_PROGRESS.md.
2. **Gen-mass axes (150-195 GeV) are too narrow for large $\Gamma$.** The Breit-Wigner tails of widths up to 8 GeV
   reach beyond them, and those events get weight 1. Step 0a measured 1.7 % of the events outside the axes (1.3 %
   expected from the fit). **Done in step 2:** the template axes now cover 100-250 GeV with variable bins; 0.08 % of
   the signal is outside them.
3. **Category IDs collided (fixed 2026-12-03).** The commented-out `1b` / `2b` in `uic/config/categories.py` use IDs
   50000 / 60000, and `pt_high` also used 50000. `pt_high` moved to 10_000_000; `1b` / `2b` keep 50000 / 60000. The
   list of IDs in use is in the docstring of `uic/config/categories.py`.
4. **Assignment purity: measured 2026-12-03 (step 0b), improving it is deferred.** The leptonic b is paired correctly in
   38 % ($\geq 1$ b-tag) / 51 % ($\geq 2$) of the events, against 65 % / 75 % in ATLAS; requiring the paired jet to be
   b-tagged gives 69 % / 74 % and keeps 50 % / 68 % of the events. Making the assignment b-tag aware is out of
   scope for now (decided 2026-12-03); the default assignment stays as it is, and the `lep_jet_is_b` requirement
   (`mlb_btagged`) remains available as an option. Existing b-tag use in the reconstruction (read in the code): the
   chi2 assignment uses none; after it, `TTbar.bjet_lep_*` (Alex's `uic` producer) already is the paired jet if it is
   b-tagged, i.e. the `lep_jet_is_b` requirement; Alex's SPANet (work in progress, no trained model found) is the only
   b-tag-aware assignment. Details in TOP_WIDTH_PROGRESS.md.
5. **No alternative-width sample.** From the cmsdb 2024 campaign file names, there is no top-width or top-mass variation
   for lepton+jets, so ATLAS's validation against a $\Gamma = 3$ GeV sample cannot be repeated exactly. Validate with
   toys and with direct per-event weighting on a subset.
6. **Fit tools.** The columnar sandbox (`venv_columnar`) has scipy 1.13.1, matplotlib, hist and mplhep, but no iminuit.
   The setup's own Python has no scipy. Fits therefore use `scipy.optimize` and run inside the plot tasks (step 0a
   does) or in the sandbox.
7. **The two docs differ on the weight design.** "Next steps" item 3 in TOP_WIDTH_PROGRESS.md proposes a per-$\Gamma$
   weight producer; the code uses the 3D-histogram design of section 2.4. This plan follows the code.

## 6. Order of work

Each phase ends with a check before the next one starts.

0. **Validate inputs.** Gen-mass Breit-Wigner fit ($m_t$, $\Gamma_0$, truncation); assignment purity; review the
   `dr_min_bl` plot. *Done 2026-12-03 for the first two (0a, 0b), results in TOP_WIDTH_PROGRESS.md; the `dr_min_bl`
   review (0c) is parked while $m_{\ell b}$ goes first.*
1. **Assignment and regions.** Whether to require `lep_jet_is_b` is still open. A b-tag-aware assignment (an optional
   b-tag term that must not change the default combinatorics, which Alex's observables use) is **deferred**, not part of
   the current work (Alex's SPANet, still work in progress, is the existing route). Add the categories 1b / $\geq 2$b (IDs 50000 / 60000 are reserved for them) and the jet
   $|\eta|$ regions (ID range still to be chosen), and a quality cut.
2. **Template builder.** Turn `_build_width_templates` into a step that writes the templates for the whole $\Gamma$
   grid, all regions and observables, with all $t\bar t$ processes reweighted and wider gen axes. Plots use the same
   function. *Implemented 2026-12-03 for the signal, one category and observable per run, checked on toys and on the
   cached events (TOP_WIDTH_PROGRESS.md, "Step 2"). The files are an output of the law task `cf.PlotWidthTemplates`
   (`uic/tasks/width.py`) in columnflow's store; it ran through law on 2026-12-03 for `incl`, `1e`, `1m` with `mlb` and
   `mlb_btagged`; `tt_dl` / `tt_fh` and the regions that do not exist yet are still to do.*
3. **Standalone fit** on the exported histograms: likelihood of section 2.5, scan of section 2.6. Two stages:
   - **3a, proof of concept on the limited sample, signal only.** The Poisson likelihood without backgrounds, with the
     signal normalisation profiled out (it has a closed form), the scan in $\Gamma$ and the interval from
     $\Delta q = 1$. The templates are interpolated in $\Gamma$ (a cubic spline per bin) because the expected
     statistical error of the data at the full luminosity, about 0.02-0.03 GeV for $m_{\ell b}$ (Fisher estimate on the
     first templates), is below the 0.1 GeV grid step, so a parabola through the grid points cannot work; the grid
     itself stays the ATLAS grid. Checks: Asimov fit at $\Gamma$ values on and between the grid points, pseudo-experiments
     for linearity and pulls with fluctuated data, fluctuated templates (as ATLAS did for the template statistical
     uncertainty), and a comparison of `mlb` against `mlb_btagged`. It runs on the existing template files, with no new
     law run. The limited statistics of the 2-file sample are not the point: the code is meant to be run unchanged on
     the full dataset for the actual result. *Implemented 2026-12-03 ([uic/fit/width_fit.py](uic/fit/width_fit.py),
     [scripts/top_width/width_fit.py](scripts/top_width/width_fit.py)); results in TOP_WIDTH_PROGRESS.md, "Step 3a".
     With the 2-file templates the template statistics dominate the uncertainty (about 8 times the data statistical
     error); a small bias of the fit under template fluctuations is to be rechecked with the full dataset.*
   - **3b, the full measurement setup.** Backgrounds (single top, W+jets, Z+jets, diboson, data-driven QCD) as fixed
     shapes with Gaussian-constrained normalisations (Eq. 2 of the paper), the data, and all regions fitted together
     (e/$\mu$ × b-tag multiplicity × jet $|\eta|$), then the fit to data. Needs the columns of the background and data
     datasets (`ProduceColumns` with `top_width_observables`), the regions that do not exist yet, and the templates from
     the full dataset.
4. **Systematics**, in the order of ATLAS's Table 2 (JES, b-tag, JER, leptons first, using the columnflow shifts that
   exist); generator-level ones only if samples exist.
5. **Data.** Data-driven QCD, blinding policy, then the data fit.

A combine / `cf.CreateDatacards` fit comes last; a standalone scan is easier to debug while the templates are still
changing.

## 7. Open decisions

1. ~~First milestone: Asimov fit on MC with $m_{\ell b}$ only, or both observables from the start?~~ Decided: $m_{\ell b}$
   only, signal only (step 3a, done 2026-12-03). The second observable is parked with step 0c.
2. ~~Fit tool: standalone Python now, combine later?~~ Decided: standalone Python (`uic/fit/width_fit.py`).
3. Assignment: measured (step 0b). Improving it with a b-tag-aware assignment is deferred (2026-12-03). Still open:
   require `lep_jet_is_b` for the templates or not (it keeps 50 % of the events at 69 % purity).

## 8. Where to pick up (end of 2026-12-03)

**State.** Steps 0a, 0b, 2 and 3a are done and written up in TOP_WIDTH_PROGRESS.md. The branch `lauti` is committed up to
`e855139`. Uncommitted at the end of the session: the two docs, `uic/plotting/plot_functions_width.py` (plot options
`errors` and `ratio_range`), `uic/fit/` and `scripts/top_width/width_fit.py`. `mttbar2` is the second checkout for long
runs (it shares the store `../mtt_store`); pull before using new code there.

**Numbers worth remembering** (2-file sample, details in TOP_WIDTH_PROGRESS.md):

- the sample has $M = 172.49$ GeV and $\Gamma_0 = 1.325 \pm 0.006$ GeV, and is truncated above about 244 GeV and thin
  below 100 GeV;
- the paired jet is the right b in 38 % ($\geq 1$ b-tag) / 51 % ($\geq 2$) of the events, 69 % if it must be b-tagged (50 % of
  the events kept);
- expected statistical error of the data on $\Gamma$ at 1.33 GeV: 0.023 GeV for `mlb`, 0.028 GeV for `mlb_btagged`;
  the statistics of the templates (2 files) spread the fit by about 0.19 GeV, and bias it by +0.02 GeV.

**Next, roughly in this order:**

1. Commit the work above.
2. Decide whether the templates require `lep_jet_is_b` (open decision 3 above); the fit scripts compare both.
3. Prepare 3b:
   1. columns for the backgrounds and the data: `cf.ProduceColumns --producer default` (runs `uic`, the slow and memory-heavy
      chain) on single top, W+jets, Z+jets, diboson, the datasets of the data-driven QCD (`data_fail_lepton_jet_2d`) and
      the data, so that `TopWidth.mlb*` exist for them;
   2. a 1D exporter, analogous to `cf.PlotWidthTemplates`, that saves backgrounds and data per category and observable;
   3. the regions: categories `1b` / `2b` (IDs 50000 / 60000; the selectors `sel_1b` / `sel_2b` are commented out in
      `uic/selection/categories.py`), jet $|\eta|$ regions (ID range still to choose, see the docstring of
      `uic/config/categories.py`), and a quality cut;
   4. extend `uic/fit/width_fit.py`: background shapes with Gaussian-constrained normalisations (Eq. 2 of the paper),
      several regions, nuisance parameters;
   5. `tt_dl` / `tt_fh`: columns, then `signal_process=tt_sl;tt_dl;tt_fh`.
4. The full dataset: config `run3_mtt_2024_nano_v15_new` instead of the `_limited_` one, for the templates and the fit
   (at least 1000 toys); recheck the bias under template fluctuations, the truncation and the low-mass tail.
5. Parked: the second observable (step 0c, `dr_min_bl`), a b-tag-aware assignment (Alex's SPANet, no trained model found),
   the systematic uncertainties (JES, b-tag, ... in the order of the paper's Table 2).

**Things that cost time this session:**

- columnflow keeps lists of variables and categories in sets, so their order differs between processes: give **one
  variable and one category per `law run`** (`mlb_templates.sh` and `mlb_plot.sh` are not converted yet);
- the base Python after `source setup.sh` has no scipy or matplotlib: run scripts with the sandbox Python,
  `$CF_VENV_BASE/venv_columnar_dev_*/bin/python`;
- `--general-settings` and the plot options are not part of a task's output name, so redoing a plot with other options needs
  `--remove-output 0,a,y`; `--file-types` is part of it;
- after a pull that brings a new task module, `law index --verbose` is needed once;
- AGENTS.md does not mention the set-order problem, `uic/fit/`, `uic/tasks/width.py` or the `top_width_*` producers yet.
