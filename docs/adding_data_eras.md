# Adding a new data era to the UIC m(ttbar) analysis

This guide explains how a data-taking era (e.g. "2023postBPix", or a future "2025") gets into the
analysis, what has to be touched, how to find the right correction names, and how to check that it
works. It is written for analysts working in this repository who are new to columnflow.

The 2022/2023 Run 3 eras were added following exactly this recipe; that change is used as the
worked example in [section 6](#6-worked-example-adding-20222023-nanoaod-v12). Every place it touched
is marked in the code with the comment `# Implementing new eras - Alex`, so
`grep -rn "Implementing new eras" uic mtt modules/cmsdb` shows a complete list of edit points.

---

## 1. How the pieces fit together

```
cmsdb campaign  ──►  order.Analysis  ──►  order.Config (one per era and statistics variant)  ──►  law tasks
(datasets,           (analysis_uic.py)    built by add_new_config() in uic_config.py              (--config <name>)
 processes, xsecs)
```

- **Campaign** (`modules/cmsdb/cmsdb/campaigns/<campaign>/`): describes one data-taking period
  for one NanoAOD version. It holds the list of datasets (DAS keys, number of files and events,
  the physics processes they belong to) and some metadata in `campaign.x`:

  | field                 | example (2023 postBPix) | used for                                               |
  |-----------------------|-------------------------|--------------------------------------------------------|
  | `x.run`               | `3`                     | Run 2 vs Run 3 branches                                |
  | `x.year`              | `2023`                  | most era switches                                      |
  | `x.version`           | `12`                    | NanoAOD version (tagger columns, jet id, CAT lookup)   |
  | `x.postfix`           | `"BPix"`                | JEC/JER names, CAT lookup, MET-phi file names          |
  | tags                  | `{"BPix", "postBPix"}`  | e.g. `campaign.has_tag("preBPix")` in `corrections.py` |

  Processes and their cross sections live in `modules/cmsdb/cmsdb/processes/`.
  cmsdb is a git **submodule**, so changes there show up as a modified submodule (`m modules/cmsdb`)
  and should eventually go upstream.

- **Analysis** ([uic/config/run3/analysis_uic.py](../uic/config/run3/analysis_uic.py)): creates the
  `order.Analysis` objects. The UIC workflow uses `analysis_mtt_new` (name `new_analysis_mtt`), which is
  the default analysis in [uic_law.cfg](../uic_law.cfg). This file imports the campaigns and calls
  `add_new_config` once per era and statistics variant.

- **Config** ([uic/config/run3/uic_config.py](../uic/config/run3/uic_config.py), `add_new_config`):
  everything era dependent, such as datasets, luminosity, triggers, taggers, corrections, external
  files, shifts and defaults. It sets `cfg.x.cpn_tag`, the string that most per-era dictionaries are
  keyed by:

  | year | `cpn_tag`                          | built from                         |
  |------|------------------------------------|------------------------------------|
  | 2022 | `2022preEE`, `2022postEE`          | `campaign.x.EE` (set in analysis)  |
  | 2023 | `2023preBPix`, `2023postBPix`      | `campaign.x.BPix` (set in analysis)|
  | 2024 | `2024`                             | year only                          |

  `campaign.x.EE` / `campaign.x.BPix` are **not** part of cmsdb; they are set in `analysis_uic.py`
  right after the campaign import.

- **Config names and ids.** Each era gets three configs. They differ only in how many files per dataset
  are processed:

  | variant          | name suffix              | `limit_dataset_files` |
  |------------------|--------------------------|-----------------------|
  | full statistics  | `_new`                   | –                     |
  | limited          | `_limited_new`           | 2                     |
  | medium limited   | `_medium_limited_new`    | 10                    |

  Ids follow `3_YY_xP`: `3` = Run 3, `YY` = year, `x` = variant (1/2/3 as in the table), `P` = part of
  the year (1 = pre EE/BPix or the only part, 2 = post). For example, `run3_mtt_2023_postBPix_nano_v12_limited_new` has
  id `3_23_22`. The helper `_add_config_variants` in `analysis_uic.py` builds the names and ids.

- **Code that runs on events.** Calibrators, selectors and producers live in two parallel packages:
  `mtt/` and `uic/`. Most `uic/` modules **import their building blocks from `mtt/`**, for example
  `uic/selection/default.py` uses `mtt.selection.jets` and `mtt.selection.data_trigger_veto`, and
  `uic/production/default.py` uses `mtt.production.ttbar_reco_uic`. The copies are kept identical, so
  **edit both** (`diff mtt/selection/jets.py uic/selection/jets.py` should print nothing).

---

## 2. Checklist for a new era

Work through the list top to bottom. Each item names the file and what to look for. "Tag dictionary"
means a dict keyed by `cpn_tag` (or `(run, cpn_tag)`); a missing key gives a `KeyError` or
`ValueError: ... Unsupported run/tag combination` when the config is built.

### 2.1 Campaign in cmsdb

1. Check whether the campaign exists: `ls modules/cmsdb/cmsdb/campaigns/`. Prefer the official
   NanoAOD campaigns (`run3_<year>_<part>_nano_v<N>`) over custom ones.
2. Check that the datasets you need are really defined. Many entries in cmsdb are **commented out**,
   for example when their process is missing. Grep only active lines:
   ```bash
   grep -h '^\s*name="w_lnu[^"]*"' modules/cmsdb/cmsdb/campaigns/<campaign>/*.py
   ```
3. Adding a dataset or a DAS key to cmsdb: each `cpn.add_dataset(...)` needs `name`, a unique `id`,
   `processes=[procs.<process>]`, `keys=[<DAS dataset names>]`, `n_files`, `n_events` and, for data,
   `aux={"era": ...}`. A dataset can have several keys. `n_files`/`n_events` are the totals over all
   keys. Get the numbers from DAS:
   `dasgoclient -query="file dataset=<key> | count(file.name), sum(file.nevents)"`.
4. Cross sections: every MC process needs `xsecs[13.6]` (or the campaign's `ecm`). See
   [2.4](#24-cross-sections).

### 2.2 Register the configs

In [analysis_uic.py](../uic/config/run3/analysis_uic.py):

```python
from cmsdb.campaigns.run3_2025_nano_v15 import campaign_run3_2025_nano_v15  # noqa

(
    config_2025_new,
    config_2025_limited_new,
    config_2025_medium_limited_new,
) = _add_config_variants(campaign_run3_2025_nano_v15, "2025", 25, 1)
```

In [uic_config.py](../uic/config/run3/uic_config.py), extend the year checks at the top of
`add_new_config` (`assert campaign.x.year in [...]`, `implemented_years`) and the `corr_postfix`
logic if the new year is split into parts.

### 2.3 Datasets

[uic/config/datasets_uic.py](../uic/config/datasets_uic.py) has one function per process group
(`data_datasets`, `dy_datasets`, `w_lnu_datasets`, `qcd_datasets`, `st_datasets`, `zprime_datasets`, …).
Each has a tag dictionary `datasets[run][cpn_tag]`, and `data_datasets` has the data-era letters
(`data_eras`). Add a key for the new tag with dataset names that exist in the campaign.

Things to watch:
- Sample naming and binning change between campaigns (HT-binned vs jet-binned vs inclusive; LO vs
  NLO). Pick the closest equivalent and leave a comment explaining why.
- Data JEC: if the JME data correction for several eras is combined (for example 2022 C and D use one
  `RunCD` set), set `ds.x.jec_era` in `data_datasets`. Otherwise columnflow builds `Run<era>` from the
  dataset's `aux["era"]`.
- Processes: datasets are only added if their process (or a parent) is registered in the config.
  `add_new_config` adds `procs.n.dy`, `procs.n.qcd`, … (see "add processes and datasets"). If you use
  a new process tree, add it there.

### 2.4 Cross sections

Missing cross sections only fail late, in `normalization_weights`. `add_new_config` therefore calls
`set_missing_xsecs(cfg)`, which:
- fills values from `MISSING_XSECS_13P6` in `uic_config.py` (add entries there, in pb, with a source
  comment, e.g. XSDB);
- logs a warning listing MC processes that still have no cross section.

`qcd_datasets` additionally **skips** QCD datasets without a cross section and logs them. That way the
config still builds, but those bins are missing until a value is added.

### 2.5 Luminosity, golden JSON, normtag

In `uic_config.py`:
- `cfg.x.luminosity`: integrated luminosity in pb⁻¹ plus its uncertainty, from the PdmV Run 3 twiki
  (https://twiki.cern.ch/twiki/bin/view/CMS/PdmVRun3Analysis).
- `external_files.lumi.golden` / `.normtag`: tag dictionaries keyed by year.

### 2.6 CAT metadata (`CATInfo`)

All correction files (JME, BTV, EGM, MUO, LUM, DC) are taken from the central CAT area on cvmfs:

```
/cvmfs/cms-griddata.cern.ch/cat/metadata/<POG>/Run<run>-<era>-NanoAODv<N>/<snapshot>/<file>
```

The `cat_info` dict in `uic_config.py` is keyed by `(year, campaign.x.postfix, vnano)` and maps to a
`CATInfo(era=..., snapshot=CATSnapshot(btv=..., jme=..., ...))`. For a new era:
1. Find the era string: `ls /cvmfs/cms-griddata.cern.ch/cat/metadata/JME/`. For example,
   `Run3-23DSep23-Summer23BPix-NanoAODv12` gives `era="23DSep23-Summer23BPix"`.
2. Pick a snapshot date per POG: `ls .../<POG>/Run3-<era>-NanoAODv<N>/` (dated folders and `latest`).
   Pinning dates keeps results reproducible.
3. Check that the file names used by `add_external(...)` exist in those folders. File names are not
   always stable: for example, the AK8 file is `fatJet_jerc.json.gz` in every Run 3 snapshot, not
   `fat_jet_jerc.json.gz`. Pileup is `puWeights.json.gz` for 2022/23 and `puWeights_BCDEFGHI.json.gz` for 2024.

Documentation: https://cms-analysis-corrections.docs.cern.ch

### 2.7 Jet energy corrections (JEC/JER)

`jerc_cfg` in [uic/config/corrections.py](../uic/config/corrections.py) builds the campaign and
version strings. columnflow combines them into correction names like:

```
<jec_campaign>_<version>_MC_L2Relative_AK4PFPuppi          # MC
<jec_campaign>_<jec_era>_<version>_DATA_L2Relative_AK4PFPuppi   # data, if data_per_era=True
<jec_campaign>_<version>_DATA_L2Relative_AK4PFPuppi        # data, if data_per_era=False
<jer_campaign>_<jer_version>_MC_PtResolution_AK4PFPuppi
```

Always compare against the keys in the file ([section 3](#3-finding-the-right-correction-keys)).
Versions differ between neighbouring eras. Example: 2023 preBPix is `Summer23Prompt23_V2`, while
2023 postBPix is `Summer23BPixPrompt23_V3`.

### 2.8 Taggers

- Working points: `btag_params` / `toptag_params` in [uic/config/taggers.py](../uic/config/taggers.py)
  (tag dictionaries). Sources: BTV wiki (https://btv-wiki.docs.cern.ch/ScaleFactors/) and JMAR.
- Tagger **columns** depend on the NanoAOD version, not the year. `add_new_config` chooses them
  once in the `tagger_cfg` block:

  | NanoAOD | AK4 b tag        | AK8 subjet b tag | top tag                              | WP key       |
  |---------|------------------|------------------|--------------------------------------|--------------|
  | v15     | `btagUParTAK4B`  | `btagUParTAK4B`  | GlobalParT3 (`TopbWqq`, `TopbWq`, `QCD`) | `UParTAK4`, `GloParTv3` |
  | v12     | `btagDeepFlavB`  | `btagDeepB`      | `particleNetWithMass_TvsQCD`         | `deepjet`, `particle_net` |

  These go into `cfg.x.jet_selection.ak4.btagger`, `.ak8.toptagger` and `.ak8.subjet_btagger`.
  The selectors and producers (`jets.py`, `ttbar_reco_uic*.py`, `ml_inputs.py`) read the column names
  from there, so a new NanoAOD version only needs a new branch in `tagger_cfg`.
- b-tag scale factors: `btag_sf_cfg` in `corrections.py`. The `discriminator` must match the correction
  set (DeepJet score for `deepJet_shape`). The `jec_sources` must exist as `jes<source>` systematics in
  the file.

### 2.9 Jet ID

The columnflow `jet_id` producers recompute the jet ID with correctionlib. That needs
`Jet.chMultiplicity`/`neMultiplicity` and FatJet energy fractions, which only newer NanoAOD versions
store. `cfg.x.recompute_jet_id` (`True` for v15, `False` for v12) controls this. When it is `False`,
the stored `jetId` flag is used. That is fine for this analysis: the known v12 jet-ID bug only
affects |η| > 2.7, and the analysis selects jets with |η| < 2.5.

### 2.10 Lepton scale factors

`lepton_sf_cfg` in `corrections.py` (tag dictionary). The electron entry needs `id_sf_names` and
`reco_sf_names`. The campaign string (the `year` input of `Electron-ID-SF`) is era specific, e.g.
`2022Re-recoBCD`, `2022Re-recoE+PromptFG`, `2023PromptC`, `2023PromptD`, `2024Prompt`. Muon SF names
come from `muon_Z.json.gz`.

### 2.11 Triggers and MET filters

`cfg.x.triggers` is built from `common_triggers` plus optional per-era `era_trigger_overrides`
(`uic_config.py`). Check the paths against real files of the era (both the branch and a non-zero
pass rate; see [section 4](#4-validating-a-new-era)). `data_trigger_veto` skips paths that are
missing in a file and logs a warning once per path.

MET filters: `cfg.x.met_filters`, from the JME MET filter twiki.

### 2.12 Shifts, defaults and groups

- Shifts in `add_shifts` (`uic_config.py`): the b-tag uncertainty names differ between correction
  sets (2024 UParT `kinfit` vs 2022/23 DeepJet shape).
- [uic/config/defaults_and_groups.py](../uic/config/defaults_and_groups.py): per-era overrides for
  defaults (e.g. `inference_model`, which should point to a Z' mass point that exists in the era),
  process groups (signal list) and dataset groups.
- `process_settings_groups["default"]` is derived from the first Z' dataset in the config.

### 2.13 Columns kept after reduction

`cfg.x.keep_columns["cf.ReduceEvents"]` in `uic_config.py`. Columns that don't exist in a file are
ignored, but the columns you need must be listed. The tagger columns are added from `tagger_cfg`
automatically.

---

## 3. Finding the right correction keys

Correction files are gzipped JSON (correctionlib format). List the correction names and inputs in the
columnflow sandbox:

```bash
source setup.sh dev
cf_sandbox venv_columnar
correction summary /cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-23CSep23-Summer23-NanoAODv12/2025-10-07/jet_jerc.json.gz | less
```

Or with plain Python (works outside the sandbox too):

```python
import gzip, json
f = "/cvmfs/cms-griddata.cern.ch/cat/metadata/BTV/Run3-22CDSep23-Summer22-NanoAODv12/2025-08-20/btagging.json.gz"
for c in json.load(gzip.open(f))["corrections"]:
    print(c["name"], [i["name"] for i in c["inputs"]])
```

To list the allowed values of a category input, such as the b-tag `systematic` or the electron
`year`/`WorkingPoint`, walk the `data` tree for nodes with `"nodetype": "category"` and `"input": <name>`
and print their `content[*].key`.

What to check per POG:

| POG | file                     | check                                                            |
|-----|--------------------------|------------------------------------------------------------------|
| JME | `jet_jerc.json.gz`, `fatJet_jerc.json.gz` | JEC campaign/version/era, JER campaign/version  |
| JME | `jetid.json.gz`          | correction names and required inputs                            |
| JME | `jetvetomaps.json.gz`    | exists (columnflow takes the first correction in the file)       |
| BTV | `btagging.json.gz`       | correction set name, `systematic` values (`up_jes<source>`)      |
| EGM | `electron.json.gz`       | `year` string and `WorkingPoint` values                          |
| MUO | `muon_Z.json.gz`         | SF correction names                                              |
| LUM | `puWeights*.json.gz`     | file name                                                        |

References: CAT docs (https://cms-analysis-corrections.docs.cern.ch), JERC
(https://cms-jerc.web.cern.ch/Recommendations/), BTV (https://btv-wiki.docs.cern.ch), EGM and MUO POG
twikis, PdmV Run 3 (https://twiki.cern.ch/twiki/bin/view/CMS/PdmVRun3Analysis).

---

## 4. Validating a new era

Always start the environment with the UIC setup, so that `uic_law.cfg` (and `analysis_uic.py`) is
used: `source setup.sh dev`. Plain `source setup.sh` picks up `law.cfg` and the `mtt` analysis.

1. **Config builds.** All configs must build without errors:
   ```bash
   cf_sandbox venv_columnar 'python -c "from uic.config.run3.analysis_uic import ana_new; print([c.name for c in ana_new.configs])"'
   ```
   Read the warnings: missing cross sections, skipped QCD bins, `verify_config_processes`.
2. **Columns exist in the files.** Open one MC and one data file of the era with uproot and check the
   branches you rely on (tagger scores, jet ID inputs, HLT paths). Files are on the DESY dCache NFS
   mount, e.g. `/pnfs/desy.de/cms/tier2/store/mc/Run3Summer22NanoAODv12/...`.
   ```python
   import uproot
   t = uproot.open(path)["Events"]
   print([k for k in t.keys() if k.startswith(("Jet_btag", "FatJet_particleNet", "HLT_IsoMu"))])
   ```
3. **Calibrators, selectors and producers resolve their columns.** Instantiate them on the config and
   compare `inst.used_columns` against the file branches:
   ```python
   from columnflow.selection import Selector
   import uic.selection.default  # registers the selectors
   sel = Selector.get_cls("default")(inst_dict=dict(analysis_inst=ana_new, config_inst=cfg, dataset_inst=cfg.get_dataset("tt_sl_powheg")))
   print(sorted(map(str, sel.used_columns)))
   ```
4. **Task graph.** `law run cf.ProduceColumns --version test --config <cfg>_limited_new --dataset tt_sl_powheg --producer uic --print-status 1`
5. **Run on limited statistics.** This needs a grid proxy (`voms-proxy-init -voms cms -rfc`) for the
   DAS queries in `cf.GetDatasetLFNs`. Run a few datasets through to histograms:
   ```bash
   law run cf.PlotVariables1D --version <v> --config run3_mtt_2023_postBPix_nano_v12_limited_new \
       --datasets tt_sl_powheg,data_mu_d1 --processes tt_sl,data \
       --producers category_ids,uic,features,weights,add_prod_cats \
       --variables muon_pt,jet1_pt --categories incl
   ```
   The scripts in [scripts/alex_testing/](../scripts/alex_testing/) are good templates.
6. **Compare with an existing era.** If you touched shared code, check that the older configs didn't
   change. Dump `cfg.x` (jet selection, keep_columns, triggers, datasets, shifts) before and after, and
   diff the two.

Common errors:

| symptom                                                         | usual cause                                                     |
|-----------------------------------------------------------------|-----------------------------------------------------------------|
| `ValueError: ... Unsupported run/tag combination`               | tag dictionary in `datasets_uic.py` has no entry for the era    |
| `KeyError: '2025'` in `taggers.py` / `corrections.py`           | missing tag dictionary entry                                    |
| `object 'xyz_madgraph' not known to index ...Dataset`           | dataset name not (actively) defined in the cmsdb campaign       |
| `object 'run3_mtt_...' not known to index ...Config` in law     | wrong setup (`law.cfg` instead of `uic_law.cfg`), or config not registered |
| `... did not use any columns matching: Jet.xyz` / missing column| column name differs in this NanoAOD version (see 2.8/2.9)       |
| `KeyError` on a correction name during calibration/selection    | JEC/JER/SF campaign or version string not in the correction file |
| normalization producer fails on a process                       | no cross section at 13.6 TeV (see 2.4)                          |

---

## 5. Things that are era dependent but easy to forget

- The data stream names change: 2022C has both `SingleMuon` (early runs) and `Muon` (from run
  ~356386), and 2023 has `Muon0`/`Muon1` and `EGamma0`/`EGamma1`. A cmsdb data dataset can combine
  several DAS keys; make sure none is missing, otherwise data/MC is off by the missing luminosity.
- Different eras may need different MC samples (HT-binned vs jet-binned); document the choice.
- Plot and inference defaults that name a specific signal mass point.
- ML models (SPANet, DNN inputs) trained on one NanoAOD version see different input distributions in
  another (e.g. UParT vs DeepJet b-tag scores).

---

## 6. Worked example: adding 2022/2023 (NanoAOD v12)

Campaigns: `run3_2022_preEE_nano_v12`, `run3_2022_postEE_nano_v12`, `run3_2023_preBPix_nano_v12`,
`run3_2023_postBPix_nano_v12`. All edit points are marked `# Implementing new eras - Alex`.

| area | change |
|------|--------|
| `analysis_uic.py` | import the four campaigns, set `x.EE`/`x.BPix`, add 12 configs via `_add_config_variants` (ids `3_22_x1/x2`, `3_23_x1/x2`) |
| `datasets_uic.py` | DY: `dy_m50toinf_{1..4}j_madgraph`; W: `w_lnu_amcatnlo` (only inclusive NLO is active in v12); QCD: muon/EM/bcToE-enriched pythia bins, with bins lacking a 13.6 TeV xsec skipped; 2022preEE data `jec_era="RunCD"` |
| `uic_config.py` | DY/QCD/W added for all years; `tagger_cfg` per NanoAOD version (+ `subjet_btagger`); per-era trigger structure; `recompute_jet_id`; colours and process settings for all years; `fatJet_jerc.json.gz` for all eras; `set_missing_xsecs` |
| `corrections.py` | b-tag discriminator `btagDeepFlavB` for `deepJet_shape`, JES sources trimmed to those in the file; 2023 preBPix JEC version V2; electron reco SF names for 2022/2023 |
| `defaults_and_groups.py` | per-era default inference model |
| `jets.py` (mtt + uic) | top-tag branch by column configuration instead of year; optional jet ID recomputation |
| `ttbar_reco_uic*.py`, `ml_inputs.py` (mtt + uic) | b-tag columns read from the config instead of hard-coded `btagUParTAK4B` |
| `data_trigger_veto.py` (mtt + uic) | missing paths are skipped with a warning (before, a single missing path reset the whole trigger group to False) |
| cmsdb `run3_2022_preEE_nano_v12/data.py` | `/SingleMuon/Run2022C-22Sep2023-v1/NANOAOD` added to `data_mu_c` (35 files, 20,162,441 events counted from the DESY replica; to be cross-checked on DAS) |

What was verified:
- all 15 configs build;
- every MC process in the configs has a 13.6 TeV cross section;
- tagger, jet ID, MET and lepton columns exist in real v12 MC and data files;
- all configured HLT paths exist and fire at unprescaled rates in 2022C/D/F and 2023C/D data;
- correction names and campaigns match the CAT files;
- the 2024 config is unchanged apart from the intended additions.

### Open items (physics decisions for the group)

- **QCD.**
  - No EM- or bcToE-enriched QCD bin, and three muon-enriched bins (`pt170to300`, `pt470to600`,
    `pt1000toinf`), have a 13.6 TeV cross section in cmsdb. They are currently skipped. To enable them,
    add the values to `MISSING_XSECS_13P6` (XSDB).
  - The muon- and EM-enriched samples overlap. They carry the tags `is_qcd_mu` / `is_qcd_em`, so they
    can be assigned to the muon and electron channels respectively, or replaced by a data-driven estimate.
- **W+jets in 2022/2023** is the inclusive NLO sample only, which has little statistics in the boosted
  phase space.
- **Top-tag scale factors** are not applied in any Run 3 year. The ParticleNet working points for
  2022/2023 come from a JMAR talk.
- **SPANet / ML inputs** were trained on 2024 (UParT b-tag scores). For v12 the DeepJet score is used
  under the same input name, so either retrain or use the χ² reconstruction for 2022/2023.
- **χ² reconstruction parameters** are Run 2 values (AN2019_197) for all years.
- **Not applied yet (all eras):** electron scale and smearing, MET-φ corrections, top-pT reweighting,
  V+jets k-factors.
- **2023 data JEC:** the CAT file has a single `Summer23Prompt23_V2_DATA` set (no per-run residuals),
  so `data_per_era=False` is correct for now. Re-check this when JME releases run-dependent residuals.
