# Background handling in semileptonic ttbar: literature notes

Search done 2026-11-04 on branch `feature/data_fail_lepton_jet_2d_selection`. Nothing described here has been implemented or run. Yields and percentages from other analyses come from their own selections, so use them as guidance and measure the values for this analysis.

## Summary

- The data-driven QCD template (`DATA_FAIL_LEPTON_JET_2D.md`) follows the standard CMS sideband approach, except that it does not subtract prompt MC yet.
- W+jets may matter more than QCD at high mass. In the CMS boosted A_C analysis, W+jets is larger than QCD in every category.
- Best first rejection study: measure the background composition per category, then test a 2-b-tag category, p_T^miss and m_T(W) cuts.
- A multiclass DNN already exists in `mtt/ml/`, but it has no QCD class and has not been tested here.
- Any tighter rejection must be checked for shaping of the A_C and spin observables, not just for S/B.

## How far each source was checked

| Level | Sources |
|---|---|
| Read the relevant sections of the paper | TOP-21-014, TOP-23-007, TOP-18-013, TOP-22-012, HIG-24-010, B2G-22-005, ATLAS 2006.13076 |
| Search summary or review only, so confirm before citing | ABCDisCo, ABCDnn, SPANet, UParT notes, arXiv:1803.03991, arXiv:1701.06228, ATLAS 2509.16039, all tW references |

## Key papers

| Paper | QCD / non-top estimate | Rejection handles |
|---|---|---|
| [CMS-TOP-21-014](https://arxiv.org/abs/2208.02751): boosted A_C, m_tt > 750 GeV | Simulation, with the rate floated in the fit | 2D cut (ΔR > 0.4 or pT,rel > 25 GeV), p_T^miss, at least 1 b tag |
| [CMS-TOP-23-007](https://arxiv.org/abs/2409.11067): spin and entanglement, resolved only | Multijet + EW template from 0-b-tag data, with tt̄ and single top subtracted; MC transfer factors | NN reconstruction score: rejects S_NN < 0.1, splits the rest into S_low/S_high |
| [CMS-TOP-18-013](https://arxiv.org/abs/2008.07860): high-pT tops, ℓ+jets channel | Sideband with inverted isolation and relaxed ID, with signal and other backgrounds subtracted; normalization from the fit | Top tagging categories |
| [CMS-TOP-22-012](https://arxiv.org/abs/2303.10680): first 13.6 TeV σ(tt̄) | Shape from isolation-fail events; normalization from a 1-jet, 1-b region using the pass/fail ratio, binned in lepton pT and \|η\| | Jet and b-jet multiplicity |
| [ATLAS 2006.13076](https://arxiv.org/abs/2006.13076): σ(tt̄), ℓ+jets, no NN | Matrix method, 50% normalization uncertainty | p_T^miss and m_T(W) cuts; 1-b and 2-b regions with a different discriminant in each |
| [CMS-B2G-22-005](https://arxiv.org/abs/2410.20601): t* → tg | Non-top from a data control region that fails the b tag; transfer function from simulation | DNN with DDT decorrelation against S_T |

### Numbers worth keeping

**TOP-21-014, yields after the fit (m_tt > 750 GeV):**
- W+jets is about 4–14% of the total, and QCD about 0–4%.
- W+jets is larger than QCD in every category.
- p_T^miss cuts: μ+jets > 50 GeV and p_T^miss + pT > 150 GeV; e+jets > 120 GeV, which the paper credits with reducing QCD.

**TOP-23-007, multijet + EW fraction:**

| Category | Multijet + EW |
|---|---|
| 1b, S_low | about 6.6% |
| 1b, S_high | 2.4% |
| 2b, S_low | 1.1% |
| 2b, S_high | 0.2% |

- Single top is about 1.4–4%.
- The 0-b-tag control region shows a data excess of about 20%, and normalization uncertainties reach about 50%.

**ATLAS 2006.13076, expected background fractions (calculated here from its yield table):**

| Region | W+jets | Single top | Multijet |
|---|---|---|---|
| ≥4 jets, 1 b | about 8% | about 6% | about 5% |
| 4 jets, 2 b | about 2% | largest background | |
| ≥5 jets, 2 b | about 2% | largest background | |

- Muon channel: p_T^miss + m_T(W) > 60 GeV.
- Electron channel: p_T^miss > 30 GeV and m_T(W) > 30 GeV.

## This analysis compared with the literature

| Handle | Here | Literature |
|---|---|---|
| 2D lepton cut | ΔR > 0.4 or pT,rel > 25 GeV (`uic/config/run3/uic_config.py:370-371`) | Same as TOP-21-014 |
| b tagging | At least 1 medium UParT b tag | TOP-21-014 also requires at least 1; ATLAS also uses exactly-2-b regions |
| Top tagging | GloParT, with `0t`/`1t` categories | No GloParT performance numbers found |
| p_T^miss, muon | > 70 GeV (`uic_config.py:361-363`) | TOP-21-014: > 50 GeV and p_T^miss + pT > 150 GeV |
| p_T^miss, electron | > 60 GeV | TOP-21-014: > 120 GeV |
| m_T(W) | No cut found in `uic/selection/default.py` or the category files | ATLAS uses one against multijet |
| Reconstruction quality | χ² < 30 categories (`uic_config.py:510`) | TOP-23-007 uses an NN score |

TOP-21-014 only covers m_tt > 750 GeV, so its p_T^miss cuts may be too tight for the full mass range.

## Options for better rejection, ranked

1. **Measure the composition first.** Get yields per category (`0t`/`1t`, 1b/2b, `chi2pass`) to see whether W+jets, single top or QCD matters most here.
2. **Add a 2-b-tag category, mainly against W+jets.** At high boost the second b may sit inside the AK8 jet. `SubJet.btagUParTAK4B` is already kept, so a subjet tag could cover that case. This subjet idea is a suggestion, not something taken from a paper.
3. **Use the existing DNN, against W+jets and single top.** See the next section.
4. **Scan p_T^miss and add m_T(W), against QCD.** Start with the electron channel.
5. **Tighten reconstruction quality, against all non-tt̄.** SPANet is the natural upgrade: [its newer version](https://arxiv.org/abs/2309.01886) has a signal-vs-background output, but no background-rejection numbers for lepton+jets tt̄ were found.
6. **Expect single top to be the hardest.** Most tW-vs-tt̄ classifiers found, such as [ATLAS 2407.15594](https://arxiv.org/abs/2407.15594), are dilepton. The one [single-lepton ATLAS record](https://inis.iaea.org/records/7eebx-4am85) has not had its date or details checked.

## The existing DNN

- `mtt/ml/derived/mtt_simple.py` defines a `DenseClassifier` with classes `tt`, `st`, `dy` and `w_lnu`.
- QCD is not a training class, so do not assume the DNN rejects it.
- `dnn_tt`, `dnn_st` and `dnn_other` categories are referenced in `uic/config/defaults_and_groups.py:239-247`.
- `ml_modules` (`uic_law.cfg:35`, `law.cfg:33`) lists `mtt.ml.simple` and `mtt.ml.simple_pimped`. These files do not exist, so they are skipped silently.
- The default `ml_model` is `None` (`uic/config/defaults_and_groups.py:29`).
- Still to check: whether it trains under the current setup, and whether its inputs correlate with the spin and A_C observables.

## Risk: shaping the measured observables

Rejection can distort the variables being measured, which matters more for A_C and spin than for a cross section. p_T^miss and m_T(W) cuts act on the neutrino and lepton, so they are expected to shape `cos_phi`, `cos_theta` and `tanh_y`. This expectation is reasoning, not a published result.

For any candidate cut, compare the signal shape of these observables with and without it.

B2G-22-005 offers a tested fix. It reweights backgrounds in training and applies a DDT shift, which keeps tt̄ efficiency flat against S_T at a 30% working point. The same idea could keep efficiency flat against m_tt.

## QCD estimate: implications for the shadow dataset

1. **Subtract prompt MC.** The sideband analyses above do this, and `DATA_FAIL_LEPTON_JET_2D.md` lists it as a known limitation. Contamination was about 15–20% in [arXiv:1803.03991](https://arxiv.org/abs/1803.03991).
2. **Test whether the 2D-fail shape transfers to the signal region.** Failing events have a lepton close to a jet, which could distort m_tt and the spin angles. None of these papers tests this for a 2D-fail sideband. It needs a closure test in QCD MC, which the MC spikes will limit.
3. **Consider a 0-b-tag template as a cross-check.** It should have many more events than the shadow dataset (138 events on 2 files per era in the old study), but it mixes QCD and EW, and TOP-23-007 saw the large uncertainties listed above.
4. **Include the template's statistical uncertainty.** TOP-22-012 notes that its bin-by-bin statistical uncertainties are not negligible for the nonprompt template.

## Longer-term ML estimation methods

No top ℓ+jets analysis using these was found.

- **[ABCDisCo](https://arxiv.org/abs/2007.14400):** trains a classifier to be decorrelated from a second variable, so an ABCD estimate stays valid.
- **[CMS-HIG-24-010](https://arxiv.org/abs/2604.27044):** an HH→4b analysis that reweights data from a control region with a DNN, using the mean of 20 trainings. It relies on a large control sample, which the shadow dataset may not have.
- **ABCDnn:** a normalizing flow used in the [CMS four-top analysis](https://arxiv.org/abs/2303.03864). The dedicated method paper, MLG-23-004, was still in progress in the sources found.
- **[ML in top physics review](https://arxiv.org/abs/2503.04289):** an overview, with little on event classification for lepton+jets tt̄.

## Gaps in the search

- No 2024-data ℓ+jets tt̄ result, and no source on QCD MC weight spikes.
- The CMS full Run 2 tt̄ resonance paper and any Run 3 multiclass DNN result were not found. CMS internal notes are not publicly searchable. `AN_v12_mli_*` variable names suggest a related note, and Johanna may know the closest reference.
- [UParT v2](https://btv-public.docs.cern.ch/DPNotesRun3/DP-2025-081/DP-2025-081) improves c and light-jet rejection, but its availability in the NanoAOD v15 samples was not checked. See also the [Run 3 heavy-flavor tagging overview](https://arxiv.org/abs/2412.05863).
- How [ATLAS 2509.16039](https://arxiv.org/abs/2509.16039) applies the matrix method was not read in detail.
