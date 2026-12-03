# Plan: `data_fail_lepton_jet_2d_selection` shadow dataset (QCD-like template from data)

Branch: `feature/data_fail_lepton_jet_2d_selection` (off `lauti`, `master` already merged). Work only in `uic/`; `mtt/` and `law.cfg` stay untouched. Runs under `LAW_CONFIG_FILE=uic_law.cfg`.

Status: planned 2026-11-03. **Implemented 2026-11-04 (config + selector + categories), not yet run through any `law` task**: only the config load was checked in Python under `uic_law.cfg` (7 shadow datasets with the right ids/tags/files, `data` group unchanged, 44 categories = the old 37 + 7 `pt_high` ones, nothing removed). Steps 2 onwards of the Verification section are still to do. The baseline (`scripts/selection_scripts/baseline_2dfail.sh`) had not been run when the edits were made, so a baseline run now uses the new code; the change is additive, so existing datasets should select identically.

Deviations from the plan as first written:
- `pt_regime` is already in `cfg.x.keep_columns` (`uic_config.py`, `cf.ReduceEvents`), so no `keep_columns` change was needed.
- The `pt_high` combinations are made by a **second** `create_category_combinations` call in `add_categories_selection` (groups lepton, n_top_tags, pt_regime). Adding `pt_regime` to the existing call replaced `1m__0t`, `1e__1t`, ... (the default categories) by their `pt_high` versions, because an incomplete group is required in every combination it takes part in. Resulting names: `pt_high`, `0t__pt_high`, `1t__pt_high`, `1m__0t__pt_high`, `1m__1t__pt_high`, `1e__0t__pt_high`, `1e__1t__pt_high` (no `1m__pt_high`, no jet-count versions). Id of `pt_high` is 10_000_000 (it was 50000 until 2026-12-03, which is reserved for the commented-out `1b` category); the combinations are 10_000_010 to 10_000_022. Anything produced with the old id needs `category_ids` rerun with a new `--version`.
- Dataset names are `data_fail_lepton_jet_2d_mu_<era>` (era `c`..`i`).

## Context

QCD MC makes spikes: a single event with a huge weight lands in a bin. Idea: take the real-data events that **fail** the lepton-jet 2D cut (`JetLepton2DCut`, only ever applied to `pt_regime == 2`), treat them as their own dataset, and use it like a QCD sample. If its shapes match QCD MC it can later be scaled to it, without weight spikes.

A near-identical design exists in the deprecated `../tt_semileptonic_2` (`l2dfail_<data dataset>`, files `QCD_DATA_DRIVEN.md`, `tt_semileptonic/config/datasets_helper.py:85-146`, `tt_semileptonic/selection/default.py:178-185`). It was **never run**; port it by reading, not copying (different columnflow version and structure).

## Decisions (made with Lautaro)

- **Location:** `uic/` only.
- **Classification:** dataset is `is_data=True` (so selection/weights use the data path: no `genWeight`, `LHE.HT`, pileup, SFs), attached to its **own new process** `data_fail_lepton_jet_2d` with `is_data=False` (so plots stack it like MC), not a child of `qcd` (keeps it comparable to MC QCD instead of summed into it). Safe for the framework: the only users of process-level `is_data` are plotting (`columnflow/plotting/plot_util.py:531,904`) and inference.

## Design

1. **Dataset helper** in `uic/config/datasets_uic.py`, next to `data_datasets` (line 16): `data_fail_lepton_jet_2d_datasets(config, limit_dataset_files, log)`.
   - For each muon data dataset (`has_tag("is_mu_data")`, i.e. `data_mu_c`..`i`), build a new dataset with `config.add_dataset(...)` from `orig.info["nominal"]` (`keys`, `n_files`, `n_events`), `is_data=True`, `aux=dict(orig.aux)`, same tags as the original **plus** a new tag `is_data_fail_lepton_jet_2d`.
   - Name `data_fail_lepton_jet_2d_mu_c` etc. Must NOT start with `data_` + `mu`/`e` followed by anything the tag logic or groups match: the existing `data` group globs `data_mu_*`/`data_egamma_*` (`uic/config/defaults_and_groups.py:104`) so the new names stay outside it. Keep the original `is_mu_data` tag, because `data_trigger_veto` builds `sel_veto` only under a stream tag (`uic/selection/data_trigger_veto.py:98-106`) and would raise `UnboundLocalError` without it.
   - Unique id: `orig.id + 500_000_000` (check no collision with cmsdb ids).
   - Re-apply the `limit_dataset_files` loop (it is per helper, not central).
   - Muon streams only. Old study: 0 of 667 high-pt electron events fail the cut vs 138 of 7882 for muons, and empty datasets crash `cf.ProduceColumns` (0-row-group parquet, `IndexError`).
2. **Process + wiring** in `uic/config/run3/uic_config.py`: after `data_datasets(...)` (line 116) add the process (`cfg.add_process(name="data_fail_lepton_jet_2d", id=..., is_data=False, label=...)`) and call the helper. This must happen before `verify_config_processes` (line 245), the colors dict (line 195, add a colour, otherwise it falls back to grey) and the per-dataset `event_weights` loop (line 737, otherwise the dataset lacks `x.event_weights`).
3. **Selector inversion** in `uic/selection/default.py`, replacing `results += lepton_jet_2d_results` (line 113):
   ```python
   if self.dataset_inst.has_tag("is_data_fail_lepton_jet_2d"):
       results.steps.JetLepton2DCut = ~lepton_jet_2d_results.steps.JetLepton2DCut
   else:
       results += lepton_jet_2d_results
   ```
   The step name `JetLepton2DCut` must stay (it is in `selector_step_groups`, `missing_selector_step_strategy = raise`). Only high-pt events can fail, so low-pt events drop out automatically. The shadow carries no `is_qcd` tag (so `qcd_spikes`, which reads `LHE.HT`, never runs), still gets `JSON` (is_data) and `TriggerVeto` (not MC).
4. **Groups** in `uic/config/defaults_and_groups.py`: process group `data_fail_lepton_jet_2d: [...]` (near line 64) and dataset group `data_fail_lepton_jet_2d: ["data_fail_lepton_jet_2d_*"]` (near line 104). Do NOT add it to `bkg` or `qcd`, so default plots and the `data` group are unchanged.
5. **High-pt category.** QCD MC passes the 2D cut, so it contains low-pt events the shadow cannot; compare only in `pt_regime == 2`. `uic/config/categories.py` has no `pt_low`/`pt_high`. Add a `pt_high` categorizer (`uic/selection/categories.py`, pattern at lines 23-35) reading `pt_regime`, and combine it with lepton and top-tag categories (see the deviations above). `pt_regime` is already in `cfg.x.keep_columns`, so `category_ids` can rerun in `cf.ProduceColumns`.
6. **Weights / scaling:** no code. Data datasets get weight 1 from `all_weights` (columnflow `histogramming/default.py`). Compare shapes with `--shape-norm`; later scale with `--process-settings "data_fail_lepton_jet_2d,scale=<x>"`.

## Known limitations (state them, do not solve now)

- The shadow also contains prompt tt / W+jets with a lepton near a jet (no MC subtraction).
- `TriggerVeto` (removing overlap between data streams) applies to data only. The HLT requirement itself is built in `mtt/selection/lepton.py` with no MC/data split, so QCD MC is triggered too (corrected 2026-11-05; this line used to say QCD MC has no trigger step).
- The shadow only covers `pt_regime == 2`: even a perfect match says nothing about QCD with low-pt muons. Removing this limitation is the next step, see "Next step: low-pt regime".
- QCD MC has no HT < 200 GeV bins; low statistics in `1t` categories.

## Deciding whether the shadow is comparable to QCD MC

Written 2026-11-05 from reading the code and from physics reasoning. Nothing here has been run, so the expected behaviour below is still to be tested.

### Comparisons to make

Data failing the cut vs QCD MC passing it (Verification step 3) mixes two questions. Split it into:

1. **QCD MC fail vs QCD MC pass:** the decisive test of whether failing events describe passing ones. It does not involve data.
2. **Data fail vs QCD MC fail:** the like-for-like check on the region itself.
3. **tt̄ and W+jets MC in the fail region:** measures the prompt contamination; look at it vs `ttbar_mass`.

`default_without_2d_selection` is listed in `uic_law.cfg` and could provide the MC fail samples (it has no 2D step, so the events still need splitting into fail and pass). QCD statistics in the fail region may be poor.

### Variables, in priority order

| Priority | Variable | What it tells you | Plottable now? |
|---|---|---|---|
| 1 | Δφ(μ, MET), m_T(μ, MET) | In QCD, MET comes from a neutrino near the muon or from jet mismeasurement. Prompt tt̄/W should show the W Jacobian shape in m_T. | No |
| 2 | `n_bjet`, b-tag score of the jet closest to the muon | Muons inside jets are probably mostly from b/c decays, while passing QCD may have a different origin mix. | `n_bjet` yes, score no |
| 3 | `muon_pt`, `puppi_met_pt` | The most direct kinematic check; the shapes are sculpted by the 55 and 70 GeV cuts. | Yes |
| 4 | Lepton charge (μ⁺/μ⁻) | W+jets is charge-asymmetric and tt̄ is not, while QCD should be roughly symmetric. It also assigns the top in `tanh_y`. | No |
| 5 | p_T(closest jet) / p_T(μ) | How much of the jet is the muon. | No |
| 6 | `jet1_pt`, `n_jet` | Overall event activity. | Yes |
| 7 | `ttbar_mass`, `chi2`, `tanh_y_18bin`, `cos_theta_star` | The distributions the template finally has to describe. The final test rather than a diagnostic. | Yes |

**`jet_lep_pt_rel` and `jet_lep_delta_r` cannot test the match.** The shadow is defined by ΔR ≤ 0.4 and p_T,rel ≤ 25 GeV, and QCD MC passes the cut, so the two samples do not overlap in that plane. These plots only check that the inversion worked: the shadow should stop sharply at those edges.

### Things to watch

- **`ttbar_mass`:** a lepton close to its b jet is also what boosted tops look like, so tt̄ contamination should grow with m_tt. This could be the main limitation of the method.
- **`chi2` and `ttbar_mass`:** `jet_selection` has no lepton cleaning (`mtt/selection/jets.py:56-60`), so the jet containing the muon can enter the reconstruction. If the muon's momentum is also in that jet it is counted twice, which would shift both variables in the shadow only. Whether it is in the jet's momentum has not been checked.

### Still to do

- Add the missing variables to `uic/`: Δφ(μ, MET), m_T(μ, MET), lepton charge, closest-jet b-tag score, and p_T(closest jet) / p_T(μ).
- Add `n_bjet` and `tanh_y_18bin` to the `variables` list in `scripts/selection_scripts/baseline_2dfail.sh`.

## Next step: low-pt regime

Added 2026-11-05. The shadow currently covers `pt_regime == 2` only, because the 2D cut is only applied to high-pt leptons. **What needs to be implemented next is to incorporate the low-pt regime** in the same way: take the isolation requirement that the low-pt lepton already has and use its inverse, just as the 2D cut is inverted for high-pt. The shadow then holds the events that fail the isolation (low pt) or the 2D cut (high pt).

What the code does today (`mtt/selection/lepton.py`, read, not run):

- Low-pt muons (30 < pt <= 55 GeV) must pass `CutBasedIdTight` and the isolation `PfIsoTight` (`iso.column >= iso.min_value`, lines 166-174). High-pt muons have no isolation here; the 2D cut replaces it.
- **The isolation is inside the lepton object mask** (`lepton_mask_lowpt`), not a separate step like `JetLepton2DCut`. A low-pt muon that fails it is not selected as a lepton at all, so the event gets `pt_regime = 0` and fails the `Lepton` step. The `~step` trick used for the 2D cut therefore does not work as is.
- The same mask feeds the additional-lepton veto (`add_leptons` contains `~lepton_mask`, line 193). A non-isolated muon that passes the looser veto cuts is a veto lepton today, so the veto would reject exactly the events wanted for the shadow.
- Electrons: low-pt isolation is part of the ID (MVA WP80 with isolation, `mtt/selection/lepton.py:62`). Only muon shadows are made (see Design point 1), so the electron case is not needed yet.

Things to decide / do:

1. Where the inversion lives. For the shadow datasets, the low-pt mask has to use `iso < min_value` instead of `>=` (same ID, same kinematics), keeping a single muon. Likely a flag read from the dataset tag `is_data_fail_lepton_jet_2d`, as in `lepton_jet_2d_or_fail` (`uic/selection/lepton_jet_2d_fail.py`), but `lepton_selection` is shared by many consumers, so check how the tag reaches it without touching `mtt/`.
2. `pt_regime` for these events must be 1 (low-pt), so that `pt_high` and a new `pt_low` category separate the two regimes.
3. The additional-lepton veto must not count the inverted-isolation muon as a second lepton.
4. A `pt_low` categorizer and combinations (the same pattern as `pt_high` in `uic/selection/categories.py`). Compare in `pt_low` and `pt_high` separately, plus the inclusive one.
5. Re-check the trigger logic: the HLT requirement and `data_trigger_veto` depend on `pt_regime`, so low-pt events have to go through the same paths.
6. Update the limitation above and the comparison to QCD MC: the like-for-like region for QCD MC is then "fails the isolation" at low pt and "fails the 2D cut" at high pt.

Needs a fresh `--version` from `cf.SelectEvents` onwards. Nothing of this is implemented.

## Verification

All `law run` commands are run by the user; Claude only runs `law index`, `--print-status`, `--print-deps`.
1. `export LAW_CONFIG_FILE=$MTT_BASE/uic_law.cfg; law index --verbose`. Load check in Python that the process, 7 datasets, groups and tag exist, and that `data` group still has only the real data (count unchanged).
2. `law run cf.SelectEvents --version dfl2d_v1 --config run3_mtt_2024_nano_v15_limited_new --dataset data_fail_lepton_jet_2d_mu_c --calibrators skip_jecunc --selector default --branch 0`; expect it to run, and a non-empty event count.
3. Then `cf.ReduceEvents`, `cf.ProduceColumns --producers category_ids,uic,features,weights,add_prod_cats`, and a `cf.PlotVariables1D` with `--datasets qcd_*,data_fail_lepton_jet_2d_mu_*`, `--processes qcd,data_fail_lepton_jet_2d`, `--categories 1m__0t__pt_high` (name depends on how the category is added), `--shape-norm`, `--cms-label wip`.
4. Sanity check: shadow count in `1m__0t__pt_high` over all 7 eras should match the number of high-pt events failing the cut in real data. The old study had 138 (131 after trigger veto) on 2 files per era.
5. Regression: rerun the existing smoke chain on `tt_sl_powheg` with a new `--version`; the selector change must not alter MC/data behaviour. Use a fresh `--version` for everything, since selection changed.

## Files to modify

`uic/config/datasets_uic.py`, `uic/config/run3/uic_config.py`, `uic/selection/default.py`, `uic/config/defaults_and_groups.py`, `uic/selection/categories.py` + `uic/config/categories.py` (pt_high). Update `AGENTS.md` (new dataset, tag, process, how to run) once it works.
