# COLUMNS.md — columns created by the mttbar / UIC code

What each column is, and where it is created. Written 2026-12-03 from the code on branch `lauti`
@ `31cd12d`, **by reading it; nothing was run and no output file was opened**. If this file
disagrees with the code or with a real `ProduceColumns` output, trust those and fix this file.

Scope: columns that *this repo's code* creates, step by step, in the order of the columnflow chain
(`CalibrateEvents` → `SelectEvents` → `ReduceEvents` → `ProduceColumns`). NanoAOD input columns
are not listed, except when this code overwrites them.

---

## Conventions and which code runs

- **Sentinels.** Floats that are undefined are filled with `EMPTY_FLOAT = -99999.0`
  (`modules/columnflow/columnflow/columnar_util.py:50`). Integer counts use `-1`. Always cut
  `!= EMPTY_FLOAT` before taking means or filling histograms. Many `TTbar.*` columns are
  `EMPTY_FLOAT` in a large fraction of events by construction (see 4.3).
- **Naming.** Nested columns are written `Collection.field` (e.g. `TTbar.chi2`). Jagged ones (one
  list per event) are marked *jagged*. `{a,b}` is shorthand for several columns.
- **Columns written outside the `produces` set.** The `uic` producer declares only `TTbar.*`
  (plus the producers it calls), but it also writes `GenTTbar.ttbar_mass` and `GenTTbar.mass_diff`.
  `GenTTbar.*` is covered by `ttbar_gen`. Check `produces` before assuming a column is saved.
- **`uic/` vs `mtt/`.** All paths below are `uic/...`. Under `uic_law.cfg` the default producer chain is
  `uic.production.default`, which imports `features` and `weights` by object from `mtt.production.*`
  (the files are identical to `uic/`'s) and `uic` from `uic.production.ttbar_reco_uic`. Selectors
  and calibrators come from `mtt.*`/`uic.*` copies that are byte-identical except where noted.
  Under `law.cfg` the chain is `mtt.production.default`, which also runs the old `ttbar` producer
  first (4.5); it writes a subset of the `uic` columns, which `uic` then overwrites.
  See AGENTS.md, "Which code actually runs".
- **Default chain** (`uic/production/default.py`), in execution order:
  `uic` → `features` → `weights` → `category_ids` → `top_width_observables`.

---

## 0. Overview: which step writes what

| Step | Columns (details in the section given) |
|---|---|
| `CalibrateEvents` | `Jet.{pt,mass,rawFactor,...}` rewritten, `PuppiMET.{pt,phi}` rewritten, `*.pt_raw`, `*.pt_unsmeared`, `deterministic_seed`, `mc_weight` (§1) |
| `SelectEvents` | `channel_id`, `pt_regime`, `Lepton.*`, `Jet.jetId`, `FatJet.jetId`, `cutflow.*`, `category_ids`, `process_id`, `mc_weight` (§2) |
| `ReduceEvents` | object collections (`BJet`, `LightJet`, `FatJetTopTag...`), `GenPartonTop.*`, `GenVBoson.*` (§3) |
| `ProduceColumns` (default chain) | `Lepton.*`, `NeutrinoCandidates`, `TTbar.*`, `GenTTbar.*`, `TopWidth.*`, features, weights, `category_ids` (§4) |

---

## 1. Calibration (`CalibrateEvents`)

Default calibrator is `skip_jecunc` (`mtt/calibration/default.py:34`, defaults in
`mtt/config/defaults_and_groups.py`). Not in `uic/`; `uic_law.cfg` also loads it from `mtt.calibration`.

| Column | What | Created in |
|---|---|---|
| `deterministic_seed` | per-event random seed (needed by JER smearing) | `deterministic_seeds`, columnflow `production/cms/seeds.py:125` |
| `mc_weight` | generator weight (MC only) | `mc_weight`, columnflow `production/cms/mc_weight.py:40` |
| `Jet.{pt,mass,rawFactor,chEmEF,muEF}` (also `eta,phi` rewritten) | jets with the lepton contribution removed: JEC is reverted, the lepton four-vector is subtracted from jets with a matched lepton, `rawFactor` is set to 0 | `jet_lepton_cleaner`, `mtt/calibration/jets.py:92-238` |
| `Jet.{pt,mass}`, `Jet.rawFactor` | nominal JEC applied to the cleaned jets | `jec_ak4_nominal` (derived from columnflow `jec_ak4`), `mtt/calibration/jets.py:22` |
| `Jet.{pt,mass}_raw` | pt/mass with JEC removed | columnflow `calibration/cms/jets.py:351-352` |
| `Jet.{pt,mass}_unsmeared`, `Jet.{pt,mass}_jer_{up,down}` | before JER smearing; JER shifts. MC only | `jer_ak4_nominal`, columnflow `calibration/cms/jets.py:836, 1052` |
| `FatJet.*` same set as `Jet.*` | AK8 JEC (nominal) and JER (MC) | `jec_ak8_nominal`, `jer_ak8_nominal`, `mtt/calibration/jets.py:40-57` |
| `PuppiMET.{pt,phi}` | MET propagated from the AK4 JEC/JER; `*_unsmeared` and `*_jer_{up,down}` for MC | columnflow `calibration/cms/jets.py:449-450, 990-991, 1064` (AK8 propagation is switched off) |

`skip_jecunc` runs `jet_lepton_cleaner` and then `jet_energy` (`mtt/calibration/jets.py:60`, which
bundles the four nominal JEC/JER calibrators above; JER only for MC). `skip_jecunc_wo_cleaner`
(`mtt/calibration/default.py:49`) is the same without `jet_lepton_cleaner`. The `default`
calibrator (`:21`) uses columnflow's `jets` instead, which also creates the per-source JEC
uncertainty columns (`Jet.{pt,mass}_jec_<source>_{up,down}` and the MET counterparts); not
inspected further.

---

## 2. Selection (`SelectEvents`)

Selector `default` (`uic/selection/default.py`). The selector writes these columns to the selection
output; `ReduceEvents` then keeps the ones listed in `cfg.x.keep_columns`
(`uic/config/run3/uic_config.py:1048`).

| Column | Type / values | What | Created in |
|---|---|---|---|
| `channel_id` | int8: `1` = e, `2` = mu, `0` = undefined (no lepton, or both e and mu) | lepton flavour of the selected single lepton | `lepton_selection`, `uic/selection/lepton.py:499` |
| `pt_regime` | int8: `0` none, `1` low-pt lepton, `2` high-pt lepton | which lepton p_T regime the event is in; drives the lepton-jet 2D cut and the data trigger veto | `uic/selection/lepton.py:502` (computed in `electron_selection`/`muon_selection`, `:94-98`, `:204-208`) |
| `Lepton.{pt,eta,phi,mass}` | one record per event; zeros if no lepton | the selected lepton, muon or electron chosen by `channel_id` | `choose_lepton`, `uic/production/lepton.py:55`, called at `uic/selection/lepton.py:511` |
| `Jet.jetId` | uint8 | AK4 jet ID recomputed with correctionlib. Only when `cfg.x.recompute_jet_id` (true for NanoAOD v15); for v12 the stored flag is used | `jet_id`, columnflow `production/cms/jet.py:115`, via `uic/selection/jets.py:41` |
| `FatJet.jetId` | uint8 | same for AK8 jets | `fatjet_id` (derived from `jet_id`), via `top_tagged_jets_init`, `uic/selection/jets.py:260` |
| `category_ids` | *jagged* int | ids of all categories the event belongs to, at selection time (channel, n top-tags, n jets, ...). Rewritten after `ProduceColumns` (§4.8) | `category_ids`, columnflow `production/categories.py:65` |
| `process_id` | int32 | id of the process the event belongs to | `process_ids`, columnflow `production/processes.py:33` |
| `mc_weight` | float32 | generator weight (MC) | `mc_weight` (also in §1) |
| `cutflow.*` | see below | per-event features used by the cutflow and control plots | `cutflow_features`, `uic/selection/cutflow_features.py:30-71` |

`cutflow.*` (all after object selection, so counts refer to selected objects):

| Columns | What |
|---|---|
| `cutflow.jet{1..4}_{pt,eta}`, `cutflow.fatjet{1..4}_{pt,eta}` | p_T and η of the four leading AK4 / AK8 jets (of all jets in the event, not only the selected ones); `EMPTY_FLOAT` if the event has fewer |
| `cutflow.{muon,electron}_{pt,eta}` | leading selected muon / electron |
| `cutflow.n_{jet,bjet,lightjet}` | selected AK4 jets, b-tagged, and not b-tagged (`n_jet` is the sum) |
| `cutflow.n_toptag`, `cutflow.n_toptag_delta_r_lepton` | top-tagged AK8 jets, and those also separated from the lepton in ΔR |
| `cutflow.n_{muon,electron}` | selected leptons |
| `cutflow.lhe_ht` | LHE H_T (MC, not diboson) |

The selection also stores event-level step masks and stats, but those are not event columns.
`met_filters`, `json_filter`, `jet_veto_map`, `data_trigger_veto`, `qcd_spikes` and
`lepton_jet_2d_or_fail` only create selection *steps*, no columns.

---

## 3. Reduction (`ReduceEvents`)

Reducer `default` (`mtt/reduction/default.py`, no `uic/` copy; `cf_default` does the masking).

- **Object collections** are built from the selection's object indices, so these exist only after
  reduction: `Muon`, `VetoMuon`, `Electron`, `VetoElectron` (`uic/selection/lepton.py`),
  `Jet`, `BJet`, `LightJet`, `LooseJet` (`uic/selection/jets.py:105`; `BJet` = b-tagged jets passing the working
  point, `LightJet` = the rest, `LooseJet` = looser jet definition), `FatJet`, `FatJetTopTag`,
  `FatJetTopTagDeltaRLepton` (`:233`; top-tagged AK8 jets, the last one also separated from the
  lepton in ΔR). Which fields they keep is set by `cfg.x.keep_columns["cf.ReduceEvents"]`.
- `GenPartonTop.{pt,eta,phi,mass,pdgId}`: last-copy gen tops. Only for datasets tagged `is_sm_ttbar`.
  `uic/production/gen_top.py:115-143` (`gen_parton_top`).
- `GenVBoson.{pt,eta,phi,mass,pdgId}`: gen W/Z. Only for datasets tagged `is_v_jets`.
  `uic/production/gen_v.py:19-82` (`gen_v_boson`).

---

## 4. Production (`ProduceColumns`, default chain)

### 4.1 `Lepton` and `NeutrinoCandidates`

| Column | What | Created in |
|---|---|---|
| `Lepton.{pt,eta,phi,mass}` | selected lepton (see §2); rewritten here by `uic` | `choose_lepton`, `uic/production/lepton.py:55` |
| `NeutrinoCandidates.{pt,eta,phi,mass}` | *jagged*: 1 or 2 neutrino candidates per event. p_T and φ are those of `PuppiMET`; p_z solves the W-mass constraint (m_W = 80 GeV): two solutions if the discriminant is positive, otherwise its real part. Massless | `neutrino_candidates`, `uic/production/neutrino.py:122` |

### 4.2 `TTbar.*`: reconstruction (producer `uic`, `uic/production/ttbar_reco_uic.py`)

χ² reconstruction of the semileptonic tt̄ system: all assignments of lepton, neutrino candidate
and jets to the leptonic and hadronic top, lowest χ² wins. Resolved events use AK4 jets;
boosted events (≥ 1 top-tagged AK8 jet separated from the lepton) use the AK8 jet as hadronic
top. Parameters: `cfg.x.ttbar_reco_settings`, `cfg.x.chi2_parameters`
(`uic/config/run3/uic_config.py:567` and `:550`). Writes: lines 810-884.

| Column(s) | What |
|---|---|
| `TTbar.{pt,eta,phi,mass}` | tt̄ system (sum of the two reconstructed tops), lab frame |
| `TTbar.top_had_{pt,eta,phi,mass}`, `TTbar.top_lep_{pt,eta,phi,mass}` | hadronically / leptonically decaying top |
| `TTbar.top_{pt,eta,phi,mass}`, `TTbar.antitop_{pt,eta,phi,mass}` | the same two tops, relabelled by the lepton charge: lepton < 0 → leptonic top is the antitop, so `top` = hadronic top; otherwise `top` = leptonic top. A missing charge counts as positive |
| `TTbar.bjet_had_{pt,eta,phi,mass}` | b-jet of the hadronic top. Resolved: the jet with the highest b-tag score among the hadronic jets that also pass the working point. Boosted: the subjet of the top-tagged AK8 jet with the higher subjet b-score (no working-point requirement). `EMPTY_FLOAT` if none |
| `TTbar.bjet_lep_{pt,eta,phi,mass}` | b-jet of the leptonic top, same rule as resolved (always from AK4 jets) |
| `TTbar.n_bjet_had`, `TTbar.n_bjet_lep` | number of b-tagged jets among the jets assigned to that top (0 for `n_bjet_had` in boosted events) |
| `TTbar.n_jet_had`, `TTbar.n_jet_lep`, `TTbar.n_jet_sum` | number of jets assigned to each top, and the sum (`-1` if reconstruction failed; `n_jet_had = 0` in boosted events) |
| `TTbar.jet_idxs_had`, `TTbar.jet_idxs_lep` | *jagged*: indices of the assigned jets. **Positions in the list returned by `uic.production.reco_jets.reco_jets`, not in `events.Jet`**; resolve them only through that function (see `reco_jets.py` docstring) |
| `TTbar.chi2_had`, `TTbar.chi2_lep`, `TTbar.chi2` | χ² of the hadronic top (boosted: from the AK8 soft-drop mass), of the leptonic top, and total. `chi2pass` category: `chi2 < 30` |
| `TTbar.top_had_energy`, `TTbar.top_lep_energy` | **transverse mass** m_T = √(m² + p_T²) of each top, not the energy, despite the name (the code comments on this at `:763`) |
| `TTbar.cos_theta_star`, `TTbar.abs_cos_theta_star` | cos θ* and |cos θ*|: angle between the tt̄ flight direction (lab) and the leptonic top in the tt̄ rest frame |

### 4.3 `TTbar.*`: charge asymmetry and spin / entanglement observables (same producer)

All use the lepton-charge top/antitop assignment above, and are `EMPTY_FLOAT` where the
reconstruction fails or the column is masked as described.

| Column(s) | What |
|---|---|
| `TTbar.delta_y` | Δ\|y\| = \|y_t\| − \|y_t̄\|, with y = asinh(p_z / m_T) (AN-26-039 observable) |
| `TTbar.tanh_y` | tanh(Δ\|y\|), the bounded variable that is fitted in 18 bins on [−1, 1] |
| `TTbar.cos_theta` | cos of the production angle of the top in the tt̄ rest frame w.r.t. the fixed beam axis (0, 0, 1), i.e. k̂·p̂. **Not** `cos_theta_star` |
| `TTbar.lepton_{k,n,r}` | direction of the lepton in the rest frame of the leptonic top, projected on the helicity basis (k, n, r) built from the *top* (not antitop) in the tt̄ rest frame (`lv_nrk`, `uic/production/util.py:186`) |
| `TTbar.bjet_{k,n,r}` | the same for the hadronic b-jet in the rest frame of the hadronic top, same basis |
| `TTbar.cos_phi` | cosine of the opening angle between the lepton and b-jet directions, = Σ lepton_i · bjet_i (i = k, n, r) |
| `TTbar.cos_phi_tilde` | same with the n-component of one of them sign-flipped (entanglement observable φ̃) |
| `TTbar.top_lepton_{k,n,r}` | `lepton_{k,n,r}` kept only when the lepton is positive (the lepton comes from the top), otherwise `EMPTY_FLOAT` |
| `TTbar.top_bjet_{k,n,r}` | `bjet_{k,n,r}` kept only when the lepton is negative (the hadronic top is the top) |
| `TTbar.atop_lepton_{k,n,r}` | `−lepton_{k,n,r}` kept only when the lepton is negative (antitop side, basis (−k, −n, −r) of arXiv:1508.05271) |
| `TTbar.atop_bjet_{k,n,r}` | `−bjet_{k,n,r}` kept only when the lepton is positive |

The four `top_*`/`atop_*` families are disjoint in the events they fill, so the polarisation and
spin-correlation sums can combine them with the right spin-analysing power for each.

**Caveat (AGENTS.md, known problem 8):** the `n` and `r` columns and the angles built from them
(`lepton_{n,r}`, `bjet_{n,r}`, `top_*_{n,r}`, `atop_*_{n,r}`, `cos_phi`, `cos_phi_tilde`) were found
to contain many `inf`/`NaN` values (24-63% of events in the limited `tt_sl_powheg` sample).
Not diagnosed. Mask non-finite values before averaging.

### 4.4 `TTbar.gen_*` and `GenTTbar.*`: generator level (MC only)

`ttbar_gen` (`uic/production/ttbar_gen.py`) finds the tt̄ decay products in `GenPart` and writes
**indices into the event's `GenPart` list**, not four-vectors; to use them do `events.GenPart[events.GenTTbar.top_1]`.
Single particles are stored as a one-element (or empty) list so they can index the original array.
The `_1` / `_2` suffix labels the two decay chains in `GenPart` order, not top vs antitop (take the
sign of `GenPart.pdgId` for that).

| Column(s) | What |
|---|---|
| `GenTTbar.{hp_top_1,hp_top_2}` | hard-process top quarks |
| `GenTTbar.{top_1,top_2}` | last copy (before decay) of the two tops |
| `GenTTbar.{w_1,w_2}` | W bosons of each top |
| `GenTTbar.{b_1,b_2}` | b quarks of each top |
| `GenTTbar.{lep_1,lep_2}`, `GenTTbar.{nu_1,nu_2}` | charged lepton and neutrino (e, μ only) from each W; *jagged*, empty if hadronic or τ |
| `GenTTbar.{q_1,q_2}` | light quarks (u, d, c, s) from each W; *jagged*, empty if leptonic |
| `GenTTbar.{jet_b_1,jet_b_2,jet_q_1,jet_q_2}` | `GenJet` indices matched to the quarks within ΔR < 0.2 |
| `GenTTbar.is_semileptonic` | bool: gen-level one W → qq̄ and the other W without quarks (includes W → τν) |
| `GenTTbar.ttbar_mass`, `GenTTbar.mass_diff` | m(tt̄) of the two gen tops without reco matching, and its difference to `TTbar.gen_mass` (written by `uic`, `ttbar_reco_uic.py:972-973`) |

Written by `uic` (`ttbar_reco_uic.py:945-973`) after matching the gen tops to the reco tops by
ΔR (so "had"/"lep" here follow the reco assignment):

| Column(s) | What |
|---|---|
| `TTbar.gen_top_had_{pt,eta,phi,mass}`, `TTbar.gen_top_lep_{...}` | gen top matched to the reco hadronic / leptonic top |
| `TTbar.gen_w_had_{...}`, `TTbar.gen_w_lep_{...}` | W of each |
| `TTbar.gen_{pt,eta,phi,mass}` | gen tt̄ system (sum of the matched tops) |
| `TTbar.gen_top_had_delta_r`, `TTbar.gen_top_lep_delta_r`, `TTbar.gen_delta_r` | ΔR between reco and gen: hadronic top, leptonic top, tt̄ |
| `TTbar.gen_cos_theta_star`, `TTbar.gen_abs_cos_theta_star` | gen-level counterpart of `cos_theta_star` |
| `TTbar.gen_delta_y`, `TTbar.gen_tanh_y` | gen-level Δ\|y\| and tanh Δ\|y\|; top/antitop taken from the pdgId sign, no reco matching (used by the template method) |
| `TTbar.gen_{top,atop}_{lepton,bjet,dquark}_{k,n,r}` (18 columns) | parton-level truth for the spin observables, same (k, n, r) convention as §4.3. The d-type quark is the down-type quark of the hadronic W. Only filled for gen e/μ + jets events. `uic/production/ttbar_gen_spin.py` → `mtt/production/ttbar_gen_spin.py:36-114` |

The same 18 `gen_*` spin columns can also be made standalone, without reco objects, with the
producer `gen_spin` (use after the `no_selection` selector).

### 4.5 `TTbar.*` from the old `ttbar` producer (`law.cfg` chain only)

`mtt/production/ttbar_reco.py` (Johanna's, unchanged) writes only the plain reconstruction subset:
`TTbar.{pt,eta,phi,mass}`, `TTbar.top_{had,lep}_{pt,eta,phi,mass}`, `TTbar.top_{had,lep}_energy`,
`TTbar.n_jet_{had,lep,sum}`, `TTbar.jet_idxs_{had,lep}`, `TTbar.chi2*`, `TTbar.cos_theta_star`,
`TTbar.abs_cos_theta_star`, and the `TTbar.gen_*` / `GenTTbar.*` match columns for MC. The `uic`
producer writes all of these too, which is why `uic/production/default.py` runs only `uic`.
It has no `delta_y`, `tanh_y`, `bjet_*`, spin or `top_*`/`antitop_*` columns.

### 4.6 `TopWidth.*` (producer `top_width_observables`, `uic/production/top_width_observables.py`)

For the top-width template fit. Must run in the same `ProduceColumns` call as `uic`, after it
(needs `TTbar.jet_idxs_*`).

| Column | Type | What |
|---|---|---|
| `TopWidth.mlb` | float | invariant mass of the lepton and the single jet assigned to the leptonic top. Only filled if exactly one jet is assigned (`TTbar.n_jet_lep == 1`), else `EMPTY_FLOAT` (`_m_lb`, `:37`) |
| `TopWidth.lep_jet_is_b` | bool | that jet is b-tagged (matched to `BJet` within ΔR < 0.01) |
| `TopWidth.dr_min_bl` | float | ΔR between the hadronic b-jet and the closest other jet assigned to the hadronic top. Only in resolved events with a b-tagged hadronic jet and ≥ 1 other hadronic jet (`_dr_min_bl`, `:71`) |
| `TopWidth.lep_jet_origin` | int8, MC | what the jet in `mlb` really is, by ΔR < 0.4 to the gen quarks: `0` b of the leptonic top (correct), `1` b of the hadronic top, `2` quark from the hadronic W, `3` none nearby, `-1` undefined (`_lep_jet_origin`, `:109`) |
| `TopWidth.gen_mt`, `TopWidth.gen_mtbar` | float32, MC | generated (Breit-Wigner) mass of the last-copy top / antitop, for width reweighting (`_gen_top_masses`, `:160`) |

### 4.7 Features (`features`, `uic/production/features.py`; imported from `mtt.production.features`)

| Column | What |
|---|---|
| `n_jet`, `n_fatjet`, `n_bjet`, `n_muon`, `n_electron` | number of objects in the reduced collections (`Jet`, `FatJet`, `BJet`, `Muon`, `Electron`). Not the same as `cutflow.n_*` (see §2) |
| `ht` | scalar sum of `Jet.pt` |
| `dijet_mass`, `dijet_delta_r` | invariant mass and ΔR of the two leading jets (missing if < 2 jets) |
| `jet_lep_pt_rel`, `jet_lep_delta_r` | p_T,rel and ΔR between the lepton and the closest jet with p_T > 15 GeV. Used for the lepton-jet 2D cut studies |

### 4.8 Weights (`weights`, `uic/production/weights.py`; imported from `mtt.production.weights`)

MC only. `cfg.x.year == 2024` takes the `upart_btag_weights` branch.

| Column(s) | What | Created in |
|---|---|---|
| `electron_weight{,_up,_down}` | electron ID/reco scale factor, e with 20 ≤ p_T < 1000 GeV (2024) | `electron_weights`, columnflow `production/cms/electron.py:176` |
| `muon_weight{,_up,_down}` | muon scale factor, μ with p_T ≥ 30 GeV and \|η\| < 2.4 | `muon_weights`, columnflow `production/cms/muon.py:127` |
| `btag_weight` | b-tag shape SF, jets with p_T ≥ 100 GeV and \|η\| < 2.5 | `upart_btag_weights` (2024) or `btag_weights` (2022/23), columnflow `production/cms/btag.py` |
| `btag_weight_{fsrdef,hdamp,isrdef,jer,jes,mass,statistic,tune}_{up,down}` | b-tag SF uncertainties (2024 only; the list is `btag_uncs` in `weights.py:25`) | same |
| `normalization_weight` | cross section × lumi / sum of MC weights | `normalization_weights`, columnflow `production/normalization.py:337` |
| `mc_weight` | generator weight (also from calibration and selection) | `mc_weight` |
| `pu_weight`, `pu_weight_minbias_xs_{up,down}` | pileup reweighting and its variations | `pu_weight`, columnflow `production/cms/pileup.py:54` |

**Declared but not created.** `weights_init` adds `top_pt_weight{,_up,_down}` (and for Run 2
`vjets_weight*`, `toptag_weight*`) to `produces`, but the producers that fill them are not called
for 2024: the `top_pt_weight` call is commented out (`weights.py:75-76`), and the Run 2 ones sit
under `if self.config_inst.x.run == 2`. Do not expect these columns in a Run 3 output.
`l1_ecal_prefiring_weight*` is commented out everywhere.

### 4.9 `category_ids`

`category_ids` is **rewritten** by `ProduceColumns` (`weights`-chain `category_ids` in `default`,
and again alone by `add_prod_cats`, `ttbar_reco_uic.py:1001`). It is the same column as in §2,
now including the categories that need `TTbar.*` (χ² pass/fail, |cos θ*| bins, the
entanglement regions of `uic/production/categories.py`). New categories do not show up in an
old `SelectEvents` output unless you use a new `--version` (AGENTS.md, "Framework gotchas").

---

## 5. Producers outside the default chain

Not run by `--producer default`; select them by name.

| Producer | Columns | Where |
|---|---|---|
| `ml_inputs` | `MLInput.n_jet`, `MLInput.n_fatjet`; `MLInput.jet_{energy,pt,eta,phi,mass,btagUParTAK4B}_{1..5}`; `MLInput.fatjet_{energy,pt,eta,phi,msoftdrop,tau21,tau32,tau1,tau2,tau3}_{1..3}`; `MLInput.lepton_{energy,pt,eta,phi}`; `MLInput.met_{pt,phi}` (all float32, default −10 when absent; the b-tag score is read from the configured column but always stored as `btagUParTAK4B`). Also runs `weights` | `uic/production/ml_inputs.py:43-170` |
| `uic_spanet` | `SPANetTarget.{jet_b_had,jet_q1,jet_q2,jet_b_lep}` (int64 indices into the full `Jet`, −1 if unmatched), `SPANetTarget.{lepton_matched,is_semileptonic}` (bool), `SPANetTarget.{nu_px,nu_py,nu_pz,nu_eta}` (gen neutrino, `EMPTY_FLOAT` if missing). Training truth for SPANet. Use as `--producers default,uic_spanet`. **Same module also defines a second, unregistered `uic`**; do not load both | `uic/production/ttbar_reco_uic_spanet.py:451-523` |
| `gen_spin` | the 18 `TTbar.gen_{top,atop}_{lepton,bjet,dquark}_{k,n,r}` columns plus `GenTTbar.*`, without reco objects (§4.4) | `mtt/production/ttbar_gen_spin.py:120` |
| `gen_top_decay_products` | `GenTopDecay` (*jagged*, one element per hard top; its decay products) | `uic/production/gen_top.py:21-97`; not called by anything in the default chain |
| `gen_parton_top`, `gen_v_boson` | `GenPartonTop.*`, `GenVBoson.*`; already run in the reducer (§3) | `uic/production/gen_top.py`, `gen_v.py` |
| `top_pt_weight` | `top_pt_weight{,_up,_down}` (SM tt̄ only; `_up` = 1.5× weight) | `uic/production/gen_top.py:161-195`; commented out in `weights` |
| `vjets_weight`, `toptag_weights`, `l1_prefiring_weights` | `vjets_weight{,_up,_down}`, `toptag_weight{,_up,_down}`, `l1_ecal_prefiring_weight{,_up,_down}` | `gen_v.py:99`, `toptag.py:19`, `l1_prefiring.py:25`; Run 2 inputs, not usable for 2024 as configured |

### ML models (`ml_models`, `mtt.ml.*`)

Written by `MLEvaluation`, not `ProduceColumns`:

- **`spanet`** (`mtt/ml/spanet.py:51-52, 61-76, 601-645`, Alex's SPANet jet assignment, resolved events
  only): `TTbarSPANet.*` has the same observable names as the §4.2-4.3 `TTbar.*` columns
  (`TTBAR_OBSERVABLE_NAMES`, `ttbar_reco_uic_spanet.py:204`) plus `TTbarSPANet.{top_lep_reg_*,reg_*}`
  (leptonic top and tt̄ with the SPANet-regressed neutrino). `SPANet.*` holds the raw outputs:
  assigned slots `ht_b, ht_q1, ht_q2, lt_b, lt_l`, truth comparison `{ht,lt,is}_correct` and
  `chi2_{ht,lt,is}_correct` (0 unmatched, 1 wrong, 2 correct), `n_bjet_{had,lep}`, assignment and
  detection probabilities, regressed neutrino `nu_reg_{px,py,pz}`, and `SPANet.is_evaluated`.
  See `docs/spanet_reconstruction.md`.
- **`add_ml_cats`** (`mtt/ml/categories.py:66`): `mlscore.max_score` and a rewritten `category_ids`.
- **`prepml`** (`mtt/ml/stats.py:50`): `event_weight` (full MC weight, for `PrepareMLEvents`).

---

## 6. Things to keep in mind

1. **`TTbar.top_*_energy` is m_T**, not E (§4.2).
2. **`TTbar.cos_theta` ≠ `TTbar.cos_theta_star`** (§4.3).
3. **`lepton_*` / `bjet_*` belong to the leptonic / hadronic top**, not to the top / antitop; use
   the `top_*` / `atop_*` columns for polarisation and correlation sums.
4. **Non-finite values** in the `n`, `r` and angle columns (§4.3) are not fixed.
5. **Gen indices vs four-vectors.** `GenTTbar.*` are indices; `TTbar.gen_*` are four-vector components (§4.4).
6. **`TTbar.jet_idxs_*` are not indices into `Jet`** (§4.2).
7. **Gen-level columns need `GenPart` after reduction.** `uic` attaches the `GenPart` behaviour
   itself; whether `hasFlags` works on reduced files was unverified (AGENTS.md, known problem 5).
8. **Where a column is written but not in `produces`** (`GenTTbar.ttbar_mass`, `GenTTbar.mass_diff`,
   `TTbar.gen_*`), it is still saved today because `produces` has `TTbar.*`/`GenTTbar.*` wildcards
   (`ttbar_gen` for the latter). A new column outside these namespaces needs its own entry.
9. **Declared-but-absent weights** (§4.8).
