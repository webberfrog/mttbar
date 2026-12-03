# Top-quark width measurement: progress

Status as of 2026-12-03, branch `lauti` (includes `top_width`). The method follows ATLAS, Eur. Phys. J. C 78 (2018) 129
([ATLAS_top_width_measurement_2018.pdf](ATLAS_top_width_measurement_2018.pdf)). The plan and the order of work are in
[TOP_WIDTH_PLAN.md](TOP_WIDTH_PLAN.md); this file records what has been implemented and measured.

**Current state:** the two fit observables are implemented and produced on `tt_sl_powheg`. The m_lb
shape looks right, but the jet paired with the lepton is probably often not the b. Step 0a of the plan (gen top
mass against a Breit-Wigner) and step 0b (assignment purity against gen) are done, see below. No width templates or
fit exist yet.

## Method in short

1. Reconstruct two observables: **m_lb** (lepton + b-jet of the leptonic top) and **ΔR_min(j_b, j_l)**
   (hadronic b-jet to the closest light jet of the hadronic top).
2. Build one tt̄ template per Γt hypothesis by reweighting a single MC sample with the per-event ratio
   of Breit–Wigner functions, using the gen masses of the top and antitop.
3. Fit the templates to data with a binned likelihood, in regions split by lepton flavour, b-tag
   multiplicity and jet |η|. The signal normalisation floats; the backgrounds float within constraints.
4. Scan Γt and take the minimum of a parabola through −2 ln L.

## What is implemented

Everything works under `uic_law.cfg` only; `law.cfg` does not load these modules.

| File | Change |
|---|---|
| [uic/production/reco_jets.py](uic/production/reco_jets.py) | New shared `reco_jets()`: the jet list used by the reconstruction. |
| [uic/production/top_width_observables.py](uic/production/top_width_observables.py) | New producer `top_width_observables`, writing `TopWidth.mlb`, `TopWidth.lep_jet_is_b`, `TopWidth.dr_min_bl`. |
| [uic/production/ttbar_reco_uic.py](uic/production/ttbar_reco_uic.py) | Jet selection now calls `reco_jets()`. |
| [uic/production/default.py](uic/production/default.py) | Imports `uic` from `uic/` instead of `mtt/`; runs `top_width_observables` after `uic`. |
| [uic/config/run3/uic_config.py](uic/config/run3/uic_config.py) | New setting `ttbar_reco_settings.jet_topjet_min_dr = 1.2`. |
| [uic/config/variables.py](uic/config/variables.py) | New variables `mlb` (40 bins, 0–200 GeV) and `dr_min_bl` (28 bins, 0.4–3.2). |

Definitions, with `EMPTY_FLOAT` where undefined:

- `TopWidth.mlb`: filled only when `TTbar.n_jet_lep == 1`. It is purely reco-level.
- `TopWidth.lep_jet_is_b`: whether that jet matches a jet in `BJet`.
- `TopWidth.dr_min_bl`: filled only with `TTbar.n_bjet_had >= 1` and at least one other hadronic jet.
  The "light" jets are all other hadronic jets, not specifically the W jets as in ATLAS.

`TTbar.jet_idxs_lep` and `TTbar.jet_idxs_had` are positions in the `reco_jets()` list, not in
`events.Jet`, so they only make sense with a list obtained from that function.

### Checks done

- The new `reco_jets()` is bit-identical to the old inline selection on 239,742 real events (102
  reduced-event files, data and QCD, including 973 boosted events). The old and new `uic` producer were
  not compared end to end.
- `mlb` and `dr_min_bl` match hand-computed values on three toy events.

## First result

`cf.PlotVariables1D`, `--version tw_v1`, config `run3_mtt_2024_nano_v15_limited_new`, dataset
`tt_sl_powheg`, category `incl`. m_lb is a smooth peak at about 100 GeV, similar to ATLAS Fig. 4a.
The `dr_min_bl` plot was produced but has not been reviewed.

Numbers from the `ProduceColumns` output (63,097 events, unweighted):

| Quantity | Value |
|---|---|
| `mlb` defined | 98.4 % |
| `mlb` median / mean | 100.8 / 105.8 GeV |
| Above the ~153 GeV kinematic limit | 10.0 % (b-tagged jet 6.7 %, untagged 13.3 %) |
| Outside the plotted range (< 30 / > 180 GeV) | 0.8 % / 5.2 % |
| Leptonic jet b-tagged | 50.8 % |
| `dr_min_bl` defined | 62.1 % |

## Width templates (code written 2026-11-12, not yet run on real events)

Templates are built from one histogram, like the A_C templates: the two gen top masses are histogram axes
next to the reco observable, every gen-mass bin is scaled by the Breit-Wigner ratio, and the gen axes are summed
over. This is needed because `cf.CreateHistograms` fills one weight per variable, so K width weights are not native.

| File | Change |
|---|---|
| [uic/production/top_width_observables.py](uic/production/top_width_observables.py) | New MC-only `_gen_top_masses`: `TopWidth.gen_mt`, `TopWidth.gen_mtbar` (last-copy top / antitop mass, `EMPTY_FLOAT` if not found). |
| [uic/config/variables.py](uic/config/variables.py) | New variables `gen_mt`, `gen_mtbar` (90 bins, 150-195 GeV). Use as `gen_mt-gen_mtbar-mlb_btagged` or `gen_mt-gen_mtbar-dr_min_bl_btagged`. |
| [uic/config/run3/uic_config.py](uic/config/run3/uic_config.py) | `ttbar_reco_settings.gen_top_mass = 172.5`, `gen_top_width = 1.33`: the ATLAS nominal values (m_t, NLO width); **checked against this sample on 2026-12-03, see "Step 0a" below**. |
| [uic/plotting/plot_functions_width.py](uic/plotting/plot_functions_width.py) | `plot_width_templates`: overlay of the templates for several Gamma with a ratio to the nominal one. One function for both observables (the reco axis is read from the histogram). |
| [scripts/top_width/mlb_templates.sh](scripts/top_width/mlb_templates.sh) | The two commands to run (the user runs them). |

Checked: the gen top mass in the reduced files is resolved to 1e-4 GeV (23k distinct values for 34.5k tops), so
NanoAOD precision is not a problem. A toy test of the reweighting (non-relativistic BW, 2M events): the Gamma_0
template reproduces the nominal histogram exactly, and the Gamma = 0.7 and 3.0 GeV templates agree with per-event
weights to within the statistical noise (< 0.7 % in bins with > 2000 events). Law resolves the 3-variable
`cf.PlotVariables2D` call (`--print-status`); the plot itself has not run.

Known limitations: events with a gen mass outside 150-195 GeV (about 3.7 % in the toy, for Gamma_0 = 1.31; **1.7 % in
`tt_sl_powheg`**, see "Step 0a") or without a gen top keep weight 1, which is wrong in the Breit-Wigner tails for
large Gamma (the legend quotes the fraction); the yield is not renormalised before selection (the signal
normalisation floats in the fit anyway).

## Step 0a: gen top mass against a Breit-Wigner (2026-12-03)

Question: are the mass M and width Gamma_0 that the reweighting assumes (172.5 and 1.33 GeV, copied from ATLAS) the
ones of the sample, and does the sample have the tails that reweighting to large Gamma needs?

Run: [scripts/top_width/gen_mass_fit.sh](scripts/top_width/gen_mass_fit.sh) (`--version tw_v1`, config
`run3_mtt_2024_nano_v15_limited_new`, i.e. 2 files, dataset `tt_sl_powheg`, category `incl`, `all_weights`). The plot
function is `plot_gen_mass_fit` in [uic/plotting/plot_functions_genmass.py](uic/plotting/plot_functions_genmass.py), the
variables are `gen_mt_wide` / `gen_mtbar_wide` (100-250 GeV, 0.1 GeV bins). It fits a Breit-Wigner to the binned
distribution with a Poisson likelihood that integrates the Breit-Wigner exactly over every bin (so the bin width does
not bias it), window nominal mass +- 15 GeV, about 43,800 effective events per fit. Toy tests recover the inputs with
unit pulls. The tables are logged and written to `gen_mass_fit_tables_<variable>.txt` in the repo root (not tracked).

| | M [GeV] | Gamma [GeV] | pull Gamma vs 1.33 | deviance / ndf |
|---|---|---|---|---|
| top (`gen_mt_wide`) | 172.4940 +- 0.0044 | 1.3118 +- 0.0090 | -2.0 | 308 / 297 |
| antitop (`gen_mtbar_wide`) | 172.4912 +- 0.0045 | 1.3391 +- 0.0092 | +1.0 | 359 / 297 |

(relativistic form; the non-relativistic fit agrees within 0.001 GeV in both parameters.)

- **Mass:** 172.49 GeV for both, 0.006-0.009 GeV below the assumed 172.5, which is negligible.
- **Width:** the average of the two is about 1.325 +- 0.006 GeV (uncorrelated errors assumed), consistent with 1.33
  within about 1 sigma. The top is 2 sigma low and the antitop 1 sigma high; this is treated as a fluctuation.
- **Window scan:** Gamma drifts up by about 0.014 GeV when the window grows from +-5 to +-40 GeV (top 1.308 to 1.322,
  antitop 1.334 to 1.348), a sign that the shape is not exactly a Breit-Wigner. Deviance / ndf is 0.9-1.2.
- **Tails inside 100-250 GeV:** the fit describes the high-mass side (observed / fit 0.92-1.03 beyond M+5). On the
  low-mass side there is an excess over the fit: observed / fit 1.19 to 1.73 (top) and 1.22 to 1.63 (antitop) for
  m < M-5 ... M-30, with 180 to 2200 effective events behind each number.
- **Beyond that range the sample is truncated** (noticed while building the templates, step 2; this section first read
  "no truncation", which was wrong because it only looked at the populated range inside the histogram). In the 63,097
  cached events (unweighted) the gen mass reaches at most 243.9 GeV (top) and 243.8 GeV (antitop): above 244 GeV there
  are 0 events where a Breit-Wigner with the fitted M and Gamma predicts about 154. Below 100 GeV there are 27 (top)
  and 35 (antitop) events against 78 expected, and below 90 GeV 6 and 9 against 58 (lowest masses 85.9 and 81.7 GeV).
  This looks like a mass window of the generator (not checked).
- **Outside the template axes (150-195 GeV):** 1.66 % (top) and 1.68 % (antitop) of the events, against 1.29 % and
  1.31 % expected from the fit.

Decision (2026-12-03): with only 2 files per dataset the tails are taken as Breit-Wigner enough, so
`ttbar_reco_settings.gen_top_mass = 172.5` and `gen_top_width = 1.33` stay. To revisit with more statistics
(`run3_mtt_2024_nano_v15_medium_limited_new` or the full config): the low-mass excess, which would enter as a
modelling uncertainty of the templates for large Gamma. The gen-mass axes of the template histogram should be widened
(1.7 % of the events are outside 150-195 GeV and keep weight 1): done in step 2. The truncation limits the far off-shell
tails that a large-Gamma template would have (at Gamma = 8 GeV the template yield is 1.1 % below the nominal one).

Framework note: **pass one variable (and one category) per `law run`**. In this columnflow version the variable list is
kept in a `set`, so its order can differ between the processes that run the branches; a first run of the script with
both variables plotted `gen_mtbar_wide` twice and never `gen_mt_wide`. The scripts loop over the variables.

## Step 0b: purity of the jet paired with the lepton (2026-12-03)

Question: how often is the jet that the chi2 assignment pairs with the lepton the b-jet of the leptonic top, which is
what m_lb needs? And what does requiring that jet to be b-tagged (`TopWidth.lep_jet_is_b`) do to it?

Run: [scripts/top_width/lep_jet_purity.sh](scripts/top_width/lep_jet_purity.sh), same sample as 0a (2 files, `tt_sl_powheg`,
`tw_v1`, `all_weights`), categories `incl`, `1e`, `1m`; tables in `lep_jet_purity_tables_<category>.txt` (repo root, not
tracked). New pieces:

- `top_width_truth`, a small MC-only producer in
  [uic/production/top_width_observables.py](uic/production/top_width_observables.py) (`TopWidthTruth.b_lep_reco`,
  `b_lep_jet_dr`): is there a jet of the `reco_jets()` list within DeltaR < 0.4 of the gen b of the leptonic top?
  It runs on its own (`cf.ProduceColumns --producer top_width_truth`) and does not touch the cached `default` columns.
- the variable `lep_jet_origin_ext` ([uic/config/variables.py](uic/config/variables.py)): the existing `lep_jet_origin`
  (0 = b of the leptonic top, 1 = b of the hadronic top, 2 = quark of the hadronic W, 3 = none of the four quarks within
  DeltaR 0.4) with two flags folded into one discrete axis (b(lep) not reconstructible; paired jet b-tagged);
- `plot_lep_jet_purity` in [uic/plotting/plot_functions_purity.py](uic/plotting/plot_functions_purity.py), run on
  `lep_jet_origin_ext-n_bjet`, which gives the tables and a two-panel plot.

Two denominators are reported, because the ATLAS paper does not say which one its 65 % and 75 % refer to:
**all** = all events with a defined origin (98.3 % of the events), **reconstructible** = those where a jet exists near
the gen b of the leptonic top. Checked on the first 10,000 events outside of law: every event with origin 0 is also
flagged reconstructible, and the plot function reproduces a direct count.

Result, category `incl` (the selection requires at least one b-tag, so "all" = ">= 1 b"; about 44,300 effective events):

| n b-tags | purity, all | b(lep) reconstructible | purity, reconstructible | ATLAS |
|---|---|---|---|---|
| >= 1 | 38.4 +- 0.2 % | 73.7 +- 0.2 % | 52.1 +- 0.3 % | 65 % |
| 1 | 28.7 +- 0.3 % | 56.6 +- 0.3 % | 50.6 +- 0.4 % | |
| 2 | 51.3 +- 0.4 % | 95.8 +- 0.1 % | 53.6 +- 0.4 % | |
| >= 2 | 51.0 +- 0.4 % | 95.8 +- 0.1 % | 53.3 +- 0.4 % | 75 % |

Only events where the paired jet is b-tagged:

| n b-tags | events kept | purity, all | purity, reconstructible |
|---|---|---|---|
| >= 1 | 50.5 +- 0.2 % | 68.9 +- 0.3 % | 81.0 +- 0.3 % |
| 1 | 36.8 +- 0.3 % | 61.7 +- 0.5 % | 90.4 +- 0.4 % |
| 2 | 67.9 +- 0.3 % | 74.8 +- 0.4 % | 77.3 +- 0.4 % |
| >= 2 | 68.3 +- 0.3 % | 74.0 +- 0.4 % | 76.5 +- 0.4 % |

Events where the paired jet is not b-tagged have a purity of 7.3 % (all) / 11.7 % (reconstructible).

- **The purity is far below ATLAS's:** 38 % (>= 1 b) and 51 % (>= 2 b) against 65 % and 75 %. Even with the
  reconstructible denominator it is 52 % and 53 %, so acceptance does not explain the gap; the assignment does. The
  ATLAS assignment (KLFitter) uses b-tagging in the event probability, ours does not.
- **1-b events lose a lot before any assignment:** the gen b of the leptonic top has a jet nearby in only 57 % of them
  (96 % in >= 2-b events).
- **What the wrong pairings are** (>= 1 b, of all defined events): correct 38.4 %, b of the hadronic top 14.7 %, a quark of
  the hadronic W 27.7 %, none of the four quarks nearby 19.1 %.
- **Requiring a b-tagged paired jet works well, at a cost of half the events:** it keeps 50.5 % of the events but
  about 91 % of the correct pairings and about 25 % of the wrong ones, taking the purity from 38 % to 69 % (81 %
  reconstructible). In >= 2-b events it is 74 %, close to the ATLAS 75 %, with 68 % of the events kept. This
  comparison with ATLAS is only indicative, since their denominator is not stated.
- **e / mu:** similar, the muon channel is about 2 points better (>= 1 b: 37.3 % e, 39.5 % mu; with the b-tagged paired
  jet 67.3 % and 70.4 %).

Decision (2026-12-03): improving the purity, i.e. adding b-tagging to the assignment as a separate option (it must not
change the default combinatorics), is **out of scope for now**; the default assignment stays as it is. Still open:
whether the templates require `lep_jet_is_b` (simple, no change of the default assignment, costs half the events). A
possible way to decide: compare the expected sensitivity of the m_lb templates to Gamma with and without the
requirement, from the 3D template histograms.

**Where b-tagging is already used in the reconstruction** (read in the code, 2026-12-03):

- **The chi2 assignment does not use it.** [uic/production/ttbar_reco_uic.py:423](uic/production/ttbar_reco_uic.py#L423)
  and [:452](uic/production/ttbar_reco_uic.py#L452) score every hypothesis with a leptonic-top and a hadronic-top mass
  term only; the combination is chosen before any b-tag flag is looked at.
- **After the assignment, the `uic` producer picks the b-jet of each side by b-tag**
  ([ttbar_reco_uic.py:675-730](uic/production/ttbar_reco_uic.py#L675-L730), Alex's spin observables): among the jets
  assigned to a side, the ones passing the working point, and the one with the highest tagger score becomes
  `TTbar.bjet_lep_*` / `TTbar.bjet_had_*` (with `TTbar.n_bjet_lep` / `n_bjet_had`); for a boosted hadronic top it is the
  soft-drop subjet with the higher b-score. With one jet on the leptonic side, `TTbar.bjet_lep_*` is the paired jet if it
  is b-tagged and empty otherwise, i.e. **the `lep_jet_is_b` requirement already exists in Alex's code**. With two jets
  it picks the tagged one, so an m_lb built from `TTbar.bjet_lep_*` could recover some of the roughly 1.6 % of events
  where `TopWidth.mlb` is undefined (not checked).
- **SPANet is the only b-tag-aware assignment.** Alex's work in progress
  ([uic/production/ttbar_reco_uic_spanet.py](uic/production/ttbar_reco_uic_spanet.py), [mtt/ml/spanet.py](mtt/ml/spanet.py),
  [docs/spanet_reconstruction.md](docs/spanet_reconstruction.md)) gives the network a b-tag flag per jet and writes the
  result to separate `TTbarSPANet.*` columns (resolved events only, including `bjet_lep_*`; the chi2 `TTbar.*` columns stay
  unchanged). No trained model (`.onnx`) was found in the repo or the store, and his commit message calls it "very
  rough". This is the existing route to a better purity, not part of the current work.

## Step 2: the width template builder (2026-12-03)

Turns the signal MC into one reco-level template per Gamma and saves them for the fit. How it works (the module
docstring and the comments in the code explain every step): the weight of an event is the ratio of the Breit-Wigner
densities of its two gen top masses at Gamma and at Gamma_0; since it depends only on the gen masses, the 3D histogram
(gen m_t, gen m_tbar, reco observable) is filled once and every gen-mass cell is scaled afterwards, for every Gamma;
summing over the gen axes leaves the template.

| File | Content |
|---|---|
| [uic/plotting/plot_functions_templates.py](uic/plotting/plot_functions_templates.py) | `default_gamma_grid` (the 55 ATLAS values), `build_template_set` (reweighting, sanity check, `n_eff`), `save_template_set` / `load_template_set` (`.npz` + JSON metadata), and the plot function `plot_width_template_set` that builds, saves, logs a summary table and draws a few templates |
| [uic/plotting/plot_functions_width.py](uic/plotting/plot_functions_width.py) | `_bin_weights` now integrates the Breit-Wigner exactly (arctan) instead of averaging 16 points per bin, which failed when Gamma was smaller than the bin |
| [uic/config/variables.py](uic/config/variables.py) | `gen_mt_tmpl`, `gen_mtbar_tmpl`: gen masses over 100-250 GeV with variable bins (131 bins; 0.1 GeV at 170-175, 0.5 GeV around it, 1 GeV and 5 GeV further out) |
| [uic/tasks/width.py](uic/tasks/width.py) | the law task `cf.PlotWidthTemplates`: `cf.PlotVariables2D` with the template plot function as default and the `.npz` as a declared output in the store, next to the plot (see "Output and task" below); registered in `uic_law.cfg` as `uic.tasks.width` |
| [scripts/top_width/width_templates.sh](scripts/top_width/width_templates.sh) | one `law run cf.PlotWidthTemplates` per category (`incl`, `1e`, `1m`) and observable (`mlb_btagged`, `mlb`) |

The file holds `gammas`, `reco_edges`, `values`, `variances` (flow bins included), `n_eff` per Gamma and a metadata string
(category, observable, mass, Gamma_0, fraction outside the gen axes, ...). The fit reads it with plain numpy.

**Output and task.** The first version wrote the files through a plot-function setting into `width_templates/` in the repo
(run once on 2026-12-03: six files, `incl` = `1e` + `1m` to 1e-16 at every Gamma, the b-tagged subset below the full
sample in every bin, which holds 51 % of the events). Plot functions cannot declare outputs, so the files are now an output
of a law task, `cf.PlotWidthTemplates` ([uic/tasks/width.py](uic/tasks/width.py)): a thin subclass of `cf.PlotVariables2D`
(so requirements, histogram loading, category and process selection and hist hooks are columnflow's own) that sets the
template plot function as default, adds `templates__proc_<processes>__cat_<category>__var_<variables>.npz` to its
`output()`, and hands that path to the plot function through `get_plot_parameters()`. Law therefore treats the task as
done only when the `.npz` exists, `--remove-output` removes it, and the fit task can require it. Checked without running
it: law finds the task after `law index`, `--print-output` shows the `.npz` and the `.png` in
`cf.PlotWidthTemplates/.../tw_v1/`, `--print-status` shows only the plot step to run (the merged histograms of the first run
are reused), and an instance of the task passes exactly its declared output path to the plot function.

**Plot in the style of Figure 4 of the ATLAS paper.** The overlay of the templates (Gamma = 0.7, nominal, 3 GeV) with a ratio
to the nominal one is the plot the task already makes. Two plot options bring it closer to the paper:
`--general-settings "errors=False,ratio_range=0.95;1.05"` removes the MC error bars and sets the ratio axis to
0.95-1.05 (`plot_width_templates` in [uic/plotting/plot_functions_width.py](uic/plotting/plot_functions_width.py)). The
closest existing region to panel (a) (mu+jets, >= 2 b-tags, |eta| > 1) is category `1m` with the variable
`gen_mt_tmpl-gen_mtbar_tmpl-mlb_btagged`; the b-tag multiplicity and |eta| categories do not exist yet. The bin-to-bin
scatter of the ratio is the MC statistics of the 2-file sample (the shifted templates are weighted versions of the same
events), and should shrink with the full dataset. The `--general-settings` are not part of the task's output name, so a
second run with other options needs `--remove-output 0,a,y`.

Checks done (outside law, in the columnar sandbox):

- **Closure on toys:** a sample generated with Gamma_0 = 1.33 GeV, reweighted to 0.5, 1, 3, 5 and 8 GeV, against samples
  really generated with those widths (4 million events, masses truncated to the axis range like the real sample): the
  yields agree to 0.1 % or better and the shapes to chi2 / ndf of 0.6 to 1.8. The same test without truncating the
  toys fails (chi2 / ndf up to 500), because the 1.2 % of events outside the axes keep weight 1: a sample with
  events beyond the axes needs wide enough axes.
- **Cell averaging against exact per-event weights** (same events, so no statistical noise in the difference): worst bin
  below 0.1 % for Gamma >= 0.5 GeV, about 0.4 % at 0.2 GeV and 1.3 % at 0.1 GeV with the 0.1 GeV peak cells (1.5 % and
  2.3 % with 0.5 GeV cells). On the 62,080 cached real events the differences are far inside the statistical noise
  (chi2 / ndf below 0.01 for Gamma >= 1 GeV).
- **The plot function** runs on the cached real events (31,518 events with a b-tagged paired jet, the variables and
  objects of the real config): 55 templates, the nominal one reproduces the plain histogram, 0.08 % of the signal is
  outside the gen axes. `--print-status` of the law call resolves, with only histogramming and plotting to run.

What the log table shows: the effective statistics of a template shrinks away from Gamma_0, N_eff / nominal =
0.55 at 3 GeV, 0.25 at 5 GeV, 0.11 at 8 GeV and 0.09 at 0.2 GeV, **0.03 at 0.1 GeV and 0.01 at 0.01 GeV**. Those
templates are known only to a few percent per bin (the template statistical uncertainty of the ATLAS paper).

Not done: `tt_dl` and `tt_fh` are not reweighted yet (their gen columns have to be produced first; pass
`signal_process=tt_sl;tt_dl;tt_fh`), only the nominal shift, and only the regions that exist (`incl`, `1e`, `1m`).
The task `cf.PlotWidthTemplates` itself has run (2026-12-03, `width_templates.sh`, six calls in about 10 minutes, one sandbox
entry each, after an earlier version of the script had made the merged histograms): the six `.npz` files and plots are in
`mtt_store/new_analysis_mtt/cf.PlotWidthTemplates/.../tw_v1/`, and one more call (`1m`, `mlb_btagged`, `errors=False`,
`ratio_range=0.95;1.05`, png and pdf) made the Figure-4-style plot; only that PNG has the new style, the other five PNGs
have the default style with error bars. The `.npz` files do not depend on the plot options. See "Where to pick up" in
TOP_WIDTH_PLAN.md for what comes next.
[scripts/top_width/mlb_templates.sh](scripts/top_width/mlb_templates.sh) is superseded by `width_templates.sh` (it has the
old 150-195 GeV axes and lists several categories and variables in one call).

## Step 3a: signal-only fit, proof of concept (2026-12-03)

A fit of the width to the templates, without backgrounds, as a proof of concept on the limited sample: the same code is
meant to run unchanged on the full dataset. It needs only numpy and scipy and reads the template `.npz` files.

| File | Content |
|---|---|
| [uic/fit/width_fit.py](uic/fit/width_fit.py) | `load_templates`, `TemplateModel` (cubic spline in Gamma per reco bin), `q_curve` / `fit_gamma` (the likelihood scan with the normalisation profiled out, interval from q = q_min + 1), `asimov_fit`, `toy_fits`, `leave_one_out` |
| [scripts/top_width/width_fit.py](scripts/top_width/width_fit.py) | runs all checks on template files and prints the tables; `--output-dir` also writes plots; `--toys 0` skips the pseudo-experiments (the single Asimov fits and the interpolation check take about 35 s per file); usage in its docstring (run it in the columnar sandbox, `source uic_setup.sh` first) |

How it works (explained in the docstrings): the prediction in a reco bin is nu * T_i(Gamma); for a Poisson likelihood the
best normalisation nu is known in closed form (total data over total template), so q(Gamma) is a one-dimensional curve; its
minimum is the width and the distance to q_min + 1 the uncertainty (asymmetric if the curve is). The templates exist only
on the ATLAS grid (steps of 0.1 GeV), but the expected statistical error of the data at the luminosity of the templates is
below that step, so the templates are interpolated in Gamma with a cubic spline per bin; the grid itself is unchanged.

Results on the first template files (category `incl`, 2-file sample, 40 reco bins of `mlb`, 38 of `mlb_btagged`; the
numbers are for the luminosity of the templates, 2.79 / 1.42 million events):

- **Closure:** a fit of the prediction itself returns the true width to 1e-7 GeV for every width tried (0.7-3 GeV). A
  synthetic template family with a known width dependence gives pulls of width 0.98 to 1.02 and the correct scaling of the
  error with the number of events.
- **Expected statistical error of the data** (Asimov), which agrees with an independent Fisher-information estimate made
  before the fit existed (0.0234 / 0.0279 GeV at 1.33 GeV):

| true Gamma [GeV] | `mlb` | `mlb_btagged` | ratio |
|---|---|---|---|
| 0.7 | 0.0092 | 0.0102 | 1.11 |
| 1.0 | 0.0156 | 0.0180 | 1.15 |
| 1.33 | 0.0231 | 0.0275 | 1.19 |
| 2.0 | 0.0344 | 0.0405 | 1.18 |
| 3.0 | 0.0393 | 0.0415 | 1.06 |

  So requiring the paired jet to be b-tagged (half of the events) costs 6-19 % in the statistical error of the data, not
  the 40 % that halving the events would give, because the retained events carry more information (the purity in step 0b
  goes from 38 % to 69 %). This is the data statistics only, signal only: backgrounds and systematic uncertainties are
  not in it, and they are where a requirement on the b-tag is expected to matter.
- **Interpolation:** leaving one grid point out and fitting its exact template (the spline then bridges 0.2 GeV, twice the
  real spacing) gives a bias below 0.02 sigma_stat for Gamma >= 0.7 GeV and 0.2 sigma_stat at 0.4 GeV.
- **Pseudo-experiments, fluctuated data** (200 per width): mean pull between -0.11 and +0.06 (the statistical error of a
  mean of 200 pulls is 0.07), pull width 1.00 to 1.12 (`mlb`) and 0.97 to 1.06 (`mlb_btagged`): the fit is unbiased and
  its interval is calibrated.
- **Pseudo-experiments, fluctuated templates** (the templates varied within the statistics of the MC sample, one common
  factor per bin for all Gamma, as ATLAS did for the template statistical uncertainty): the fitted width spreads by
  0.08 / 0.12 / 0.19 / 0.29 / 0.33 GeV (`mlb`, at 0.7 / 1.0 / 1.33 / 2.0 / 3.0 GeV), that is **about 8 times the
  statistical error of the data**. With 45,000 effective MC events (22,600 for `mlb_btagged`) the template statistics
  dominate the uncertainty in this sample, which is why the fit is to be run with the full dataset.
- **A small bias** shows up when the templates are fluctuated: at 1.33 GeV the mean fitted width is +0.023 GeV above the true
  one (3 x 500 toys, +-0.005), about a tenth of the template spread, and +0.018 GeV when the data are fluctuated as
  well. A 200-toy run had hidden it. A second-order effect of the template fluctuations is the natural explanation (not
  verified); it should shrink with the MC statistics, so it is to be rechecked with the full dataset.

Not in 3a: backgrounds, data, several regions, nuisance parameters. That is 3b (see TOP_WIDTH_PLAN.md).

## Open issues

1. **Assignment purity (most important).** Only 50.8 % of the jets paired with the lepton are b-tagged,
   while a mostly correct assignment should approach the b-tagging efficiency. The chi2 uses masses only,
   no b-tagging. ATLAS used b-tagging in the assignment and got the leptonic b right 65–75 % of the time.
   **Measured against gen on 2026-12-03 (see "Step 0b"):** 38 % (>= 1 b-tag) and 51 % (>= 2 b-tags) of the pairings are
   correct; 69 % when the paired jet is required to be b-tagged (50 % of the events). A b-tag-aware assignment is out of
   scope for now (2026-12-03); whether to require the b-tag on the paired jet is still open.
2. **`dr_min_bl` loses 38 % of events**, mostly events with no b-tagged jet on the hadronic side. This is
   probably the same assignment problem.
3. ~~Sample m_t and Γ₀ are copied from ATLAS~~ **Resolved 2026-12-03:** fitted on `gen_mt` and `gen_mtbar`, M = 172.49 GeV
   and Γ₀ = 1.325 +- 0.006 GeV, consistent with the assumed 172.5 and 1.33 GeV (see "Step 0a").

## Next steps

The current order of work is in [TOP_WIDTH_PLAN.md](TOP_WIDTH_PLAN.md); item 3 below (a per-Γ weight producer) is
superseded by the histogram design of the "Width templates" section.

1. ~~Measure the assignment purity~~ Done (step 0b, 2026-12-03, see above).
2. Depending on that result, either require `TopWidth.lep_jet_is_b` in a category (costs about half the
   events), or add b-tagging to the assignment as a separate option. The latter must not change the
   default combinatorics, because Alex's observables depend on it.
3. Write the width-weight producer: one Breit–Wigner reweighting column per Γt, normalised before selection.
4. Add the categories: e/μ × 1b/≥2b (`1b`/`2b` are commented out in `uic/config/categories.py`) × jet |η|.
5. Fit: first a standalone Python fit on the histograms, later combine with profiled systematics.
6. Validate with reweighting closure, pull and linearity toys, and an alternative-width sample if one exists.

Physics caveats from the paper: Γt is degenerate with m_t (a 0.5 GeV shift in m_t moves Γt by up to about
0.2 GeV), and off-shell and tt̄/Wt interference effects are not modelled (ATLAS cross-checked with
m_lb < 150 GeV).
