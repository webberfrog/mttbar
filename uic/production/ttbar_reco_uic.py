# coding: utf-8

"""
Column production methods related to ttbar mass reconstruction with angular variables
"""
import itertools
import math
import law

from law.util import human_duration

from columnflow.production import Producer, producer
from columnflow.production.categories import category_ids
from columnflow.util import maybe_import
from columnflow.columnar_util import set_ak_column, EMPTY_FLOAT, attach_coffea_behavior

from mtt.config.categories import add_categories_production
from mtt.util import iter_chunks
from mtt.production.util import (
    ak_argcartesian, ak_arg_grouped_combinations, lv_xyzt, lv_mass, lv_sum, lv_nrk,
)
from mtt.production.lepton import choose_lepton
from mtt.production.neutrino import neutrino_candidates
from mtt.production.ttbar_gen import ttbar_gen
from mtt.production.ttbar_gen_spin import gen_spin_observables
from mtt.profiling_tools import Profiler
from uic.production.reco_jets import reco_jets

ak = maybe_import("awkward")
np = maybe_import("numpy")
coffea = maybe_import("coffea")
maybe_import("coffea.nanoevents.methods.nanoaod")

logger = law.logger.get_logger(__name__)


def _rapidity(lv):
    """
    Rapidity y = asinh(p_z / m_T) of a four-vector, with p_z = pT sinh(eta) and
    m_T = sqrt(m^2 + pT^2). Equivalent to 1/2 ln((E + p_z) / (E - p_z)) with the full energy E,
    but numerically stable.
    """
    m_t = np.sqrt(lv.mass ** 2 + lv.pt ** 2)
    return np.arcsinh(lv.pt * np.sinh(lv.eta) / m_t)


@producer(
    uses={
        choose_lepton, neutrino_candidates, category_ids, #adapt choose lepton to pass this column
        "channel_id",
        "Jet.pt", "Jet.eta", "Jet.phi", "Jet.mass",
        "BJet.pt", "BJet.eta", "BJet.phi", "BJet.mass",
        "FatJetTopTagDeltaRLepton.pt", "FatJetTopTagDeltaRLepton.eta",
        "FatJetTopTagDeltaRLepton.phi", "FatJetTopTagDeltaRLepton.mass",
        "FatJetTopTagDeltaRLepton.msoftdrop", 
        "FatJetTopTagDeltaRLepton.subJetIdx1", "FatJetTopTagDeltaRLepton.subJetIdx2",
        # Implementing new eras - Alex
        # (subjet b-tag column is added in the init from the config, NanoAOD-version dependent)
        "SubJet.pt", "SubJet.eta", "SubJet.phi", "SubJet.mass",
        "Electron.charge", "Muon.charge",
    },
    produces={
        choose_lepton, neutrino_candidates, category_ids,
        "TTbar.*",
    },
)
def uic(
    self: Producer,
    events: ak.Array,
    task: law.Task,
    # algorithm tweaks
    merge_mode="eager",
    # profiling/reporting options
    profile_memory=False,
    profile_time=True,
    verbose_level=1,
    **kwargs,
) -> ak.Array:
    """
    Reconstruct the ttbar pair in the semileptonic decay mode.
    This is done by evaluating all possibilities of assigning the lepton,
    jets, and neutrino to the hadronic and leptonic legs of the decay,
    in terms of a chi2 metric. The configuration with the lowest
    chi2 out of all possibilities is selected.

    Parameters:
      - *n_jet_max*: limit the number of jets per event to at most this number
      - *n_jet_lep_range*: minimum and maximum number of jets that can be assigned to the leptonic top decay
      - *n_jet_had_range*: minimum and maximum number of jets that can be assigned to the hadronic top decay
      - *n_jet_ttbar_range*: minimum and maximum number of jets that can be assigned to the ttbar decay overall
        (if *None* or omitted, will be inferred from *n_jet_lep_range* and *n_jet_had_range*)
      - *jet_topjet_min_dr*: AK4 jets closer than this to a top-tagged AK8 jet are not used (default 1.2,
        i.e. AK8 radius + AK4 radius); config only, read by `uic.production.reco_jets.reco_jets`

    The jet list is built by `uic.production.reco_jets.reco_jets`; the stored `TTbar.jet_idxs_{lep,had}`
    are positions in that list (see that module).

    The parameter values can be provided as keyword arguments or via a configuration entry:

    .. code-block:: python

        cfg.x.ttbar_reco_settings = {
            "n_jet_max": 9,
            "n_jet_lep_range": (1, 2),
            "n_jet_had_range": (2, 6),
            "n_jet_ttbar_range": (3, 6),
        }

    """
    # -- obtain settings from kwargs or config
    settings = self.config_inst.x.ttbar_reco_settings
    for setting in ("n_jet_max", "n_jet_lep_range", "n_jet_had_range", "n_jet_ttbar_range", "max_chunk_size"):
        setting_value = kwargs.get(setting, settings.get(setting, None))
        if setting_value is None and setting != "n_jet_ttbar_range":
            raise ValueError(f"setting '{setting}' must be provided via config or kwargs.")
        settings[setting] = setting_value

    # store settings in local variables
    n_jet_max = settings["n_jet_max"]
    n_jet_ttbar_range = settings["n_jet_ttbar_range"]
    n_jet_lep_range = settings["n_jet_lep_range"]
    n_jet_had_range = settings["n_jet_had_range"]
    max_chunk_size = settings["max_chunk_size"]

    # resolve max chunk size if dynamic
    if callable(max_chunk_size):
        max_chunk_size = max_chunk_size(self.dataset_inst)

    # infer missing settings
    if n_jet_ttbar_range is None:
        n_jet_ttbar_range = (
            n_jet_lep_range[0] + n_jet_had_range[0],
            n_jet_lep_range[1] + n_jet_had_range[1],
        )

    # check range values are meaningful
    for range_par in n_jet_lep_range, n_jet_had_range, n_jet_ttbar_range:
        assert len(range_par) == 2
        assert range_par[0] >= 1
        assert range_par[1] <= n_jet_max

    # validate merging mode
    assert merge_mode in ("eager", "lazy"), f"invalid merge_mode '{merge_mode}'"
    task.publish_message(f"merge mode is '{merge_mode}'")

    # load coffea behaviors for simplified arithmetic with vectors
    events = ak.Array(events, behavior=coffea.nanoevents.methods.nanoaod.behavior)
    events["Jet"] = ak.with_name(events.Jet, "PtEtaPhiMLorentzVector")
    events["BJet"] = ak.with_name(events.BJet, "PtEtaPhiMLorentzVector")
    events["FatJetTopTagDeltaRLepton"] = ak.with_name(events.FatJetTopTagDeltaRLepton, "PtEtaPhiMLorentzVector")
    events = attach_coffea_behavior(
        events,
        collections={"GenPart": {"type_name": "GenParticle", "skip_fields": "*Idx*G"}},
    )

    # reconstruct neutrino candidates
    events = self[neutrino_candidates](events, **kwargs)
    nu_cands = events["NeutrinoCandidates"]

    # get leptons
    events = self[choose_lepton](events, **kwargs)
    lepton = events["Lepton"]

    # select the charge of the single lepton chosen for this event
    # (mirrors the channel-based muon/electron selection done in `choose_lepton`;
    # a plain `Muon.charge + Electron.charge` is invalid since the two collections
    # have independent, generally unequal, per-event lengths)
    lepton_charge = ak.firsts(
        ak.concatenate(
            [
                ak.mask(events.Muon.charge, events.channel_id == 2),
                ak.mask(events.Electron.charge, events.channel_id == 1),
            ],
            axis=1,
        ),
        axis=1,
    )

    # -- AK8 jets: only top-tagged jets well separated from main lepton
    topjet = events.FatJetTopTagDeltaRLepton

    # tag events as boosted if there is at least one AK8 jet
    is_boosted = ak.fill_none(ak.num(topjet, axis=1) >= 1, False)

    # -- AK4 jets: the first `n_jet_max` jets, well separated from the top-tagged AK8 jets;
    # the jet indices stored below are positions in this list (see uic.production.reco_jets)
    jet = reco_jets(events, settings)

    # per-jet b-tag flag, obtained by geometric matching against the (separately
    # b-tag-selected) `BJet` collection. Every b-tagged jet is by construction also
    # part of the main `Jet` collection, so matching by (near-zero) delta-R against
    # the same physical jet is robust and avoids needing the raw tagger score/working
    # point again at this stage.
    dr_jet_bjet = ak.min(jet.metric_table(events.BJet), axis=2)
    jet_is_b = ak.fill_none(dr_jet_bjet < 0.01, False)

    # raw b-tag discriminant score per jet, used to rank candidates if more than
    # one jet in the hadronic-top combination passes the b-tag working point
    btag_column = self.config_inst.x.jet_selection.ak4.btagger.column
    jet_btag_score = jet[btag_column]

    # split jet array into boosted/resolved cases
    jet_resolved = ak.where(
        is_boosted,
        [[]],
        jet,
    )
    jet_boosted = ak.where(
        ~is_boosted,
        [[]],
        jet,
    )

    # pack arrays to ensure contiguous memory
    # and trim unreachable entries
    jet_resolved = ak.to_packed(jet_resolved)
    jet_boosted = ak.to_packed(jet_boosted)

    # make lorentz vectors
    topjet_lv = lv_xyzt(topjet)
    jet_lv = {
        "resolved": lv_xyzt(jet_resolved),
        "boosted": lv_xyzt(jet_boosted),
    }
    lepton_lv = lv_xyzt(ak.unflatten(lepton, counts=1))
    nu_cands_lv = lv_xyzt(nu_cands)

    # -- handle combinatorics

    # helper functions for choosing best-chi2 combination
    # after *each round* of combinatorics
    def merge_sequential(best_results, new_results):
        if best_results is None:
            best_results = new_results
        else:
            # update results if chi2 decreases
            new_chi2, best_chi2 = new_results["chi2"], best_results["chi2"]
            update = (new_chi2 < best_chi2)
            # handle missing values
            update = ak.fill_none(
                ak.where(ak.is_none(update), ~ak.is_none(new_chi2), update),
                False,
            )
            best_results = {
                res_var: ak.to_packed(ak.where(
                    update,
                    new_results[res_var],
                    best_results[res_var],
                ))
                for res_var in best_results
            }

        return best_results

    # helper functions for choosing best-chi2 combination
    # after *all rounds* of combinatorics
    def merge_all(comb_results):
        comb_specs = list(comb_results)
        result_vars = list(comb_results[comb_specs[0]])
        comb_results_merged = {
            result_var: ak.to_packed(ak.concatenate(
                [
                    ak.singletons(
                        comb_result[result_var],
                        axis=0,
                    )
                    for comb_result in comb_results.values()
                ],
                axis=1,
            ))
            for result_var in result_vars
        }

        # choose combination with smallest chi2
        best_comb_idx = ak.argmin(
            comb_results_merged["chi2"],
            axis=1,
            keepdims=True,
        )
        best_results = {
            result_var: ak.firsts(comb_results_merged[result_var][best_comb_idx])
            for result_var in comb_results_merged
        }

        return best_results

    # timer contexts for monitoring runtime
    def profile_task(name, min_verbose_level=0, indent_level=0, **kwargs):
        """
        Create a context manager for profiling and reporting
        execution status of code sections.
        """
        return Profiler(
            task_name=name,
            # report on task completion
            msg_func=(
                task.publish_message  # FIXME broken after cf_taf
                if verbose_level >= min_verbose_level
                else None
            ),
            # indent messages for structured output
            indent_str="  " * indent_level,
            n_cols_text=max(50, 80 - 2 * indent_level),
            # trigger manual garbage collection after task
            gc_on_exit=True,
            # enable/disable profiling metrics
            prof_mem=profile_memory,
            prof_time=profile_time,
            # allow users to supply other kwargs
            **kwargs,
        )

    # helper function for reconstructing ttbar decay
    # builds all possible ways of arranging combinations into
    # groups with fixed sizes (`n_jets`)
    def ttbar_combinatorics(jet_lv, topjet_lv, topjet_msoftdrop, lepton_lv, nu_cands_lv, n_jets, regime="resolved"):
        """
        Reconstruct the leptonically and hadronically decaying top quarks
        from combinations of final-state objects.

        These should be provided as arrays of Lorentz vectors as follows:
          * AK4 jets (`jet_lv`),
          * top-tagged AK8 jets (`topjet_lv`) (boosted regime only),
          * softdrop-mass of top-tagged AK8 jets (`topjet_msoftdrop`) (boosted regime only),
          * leptons (`lepton_lv`),
          * neutrino candidates (`nu_cands_lv`).

        The `regime` argument can be either "resolved" or "boosted".

        In the `resolved` regime, the decays of both top quarks are reconstructed
        from AK4 jets. In this case, `n_jets` should be a tuple (`n_jet_lep`, `n_jet_had`),
        indicating how many jets should be assigned to the leptonically  and hadronically
        decaying top quark, in that order.

        In the `boosted` regime, the hadronically decaying top quark is identified with
        the (highest-pt) top-tagged AK8 jet, and only the decay of the leptonically decaying
        top quark is reconstructed from AK4 jets. In this case, `n_jets` should be a
        tuple with a single element (`n_jet_lep`), indicating how many jets should be mapped
        to the leptonically decaying top quark.
        """
        # validate inputs
        if regime == "resolved":
            assert len(n_jets) == 2, (
                f"`n_jets` must have length 2 (lep, had) "
                f"for resolved regime, got {len(n_jets)}"
            )
            is_boosted_regime = False
            n_jet_lep, n_jet_had = n_jets

        elif regime == "boosted":
            assert len(n_jets) == 1, (
                f"`n_jets` must have length 1 (lep) "
                f"for boosted regime, got {len(n_jets)}"
            )
            is_boosted_regime = True
            n_jet_lep = n_jets[0]

        else:
            assert False, f"unknown regime: {regime}"

        # jet index combinations for all possible groupings of jets
        # into two distinct sets with sizes `n_jet_lep` and `n_jet_had`
        with profile_task(
            f"build jet index combinations {n_jets}",
            indent_level=2,
            min_verbose_level=2,
        ):
            jet_idx_combs = ak_arg_grouped_combinations(
                jet_lv,
                group_sizes=n_jets,
                axis=1,
            )
            if is_boosted_regime:
                jet_idx_comb_lep = jet_idx_combs[0]
            else:
                jet_idx_comb_lep, jet_idx_comb_had = jet_idx_combs

        # index configurations for all choices of lepton, neutrino candidate,
        # and jet combination mapped to leptonic decay
        with profile_task(
            f"build lepton/neutrino/jet combination product {n_jets}",
            indent_level=2,
            min_verbose_level=2,
        ):
            lnu_jetcomb_idx_prod = ak_argcartesian(
                lepton_lv,
                nu_cands_lv,
                jet_idx_comb_lep[0],
            )

        # retrieve chi2 parameters from config
        chi2_pars = self.config_inst.x.chi2_parameters[regime]

        # -- set up hypotheses for leptonically decaying tops

        with profile_task(
            f"sum over leptonic jets {n_jets}",
            indent_level=2,
            min_verbose_level=2,
        ):
            jet_sum_lep = lv_sum((
                jet_lv[jet_idx]
                for jet_idx in jet_idx_comb_lep
            ))

        with profile_task(
            f"construct leptonic top hypotheses {n_jets}",
            indent_level=2,
            min_verbose_level=2,
        ):
            hyp_top_lep = (
                lepton_lv[lnu_jetcomb_idx_prod[0]] +
                nu_cands_lv[lnu_jetcomb_idx_prod[1]] +
                jet_sum_lep[lnu_jetcomb_idx_prod[2]]
            )

        # calculate hypothesis chi2 scores
        with profile_task(
            f"calculate chi2 for hypotheses {n_jets}",
            indent_level=2,
            min_verbose_level=2,
        ):
            hyp_top_lep_chi2 = ((hyp_top_lep.mass - chi2_pars.m_lep) / chi2_pars.s_lep) ** 2
            # store number of jets matched to leptonic decay
            hyp_n_jet_lep = ak.ones_like(hyp_top_lep_chi2, dtype=np.uint8) * n_jet_lep

        # -- set up hypotheses for hadronically decaying tops

        if regime == "resolved":
            with profile_task(
                f"sum over hadronic jets {n_jets}",
                indent_level=2,
                min_verbose_level=2,
            ):
                jet_sum_had = lv_sum((
                    jet_lv[jet_idx]
                    for jet_idx in jet_idx_comb_had
                ))

            with profile_task(
                f"construct hadronic top hypotheses {n_jets}",
                indent_level=2,
                min_verbose_level=2,
            ):
                hyp_top_had = jet_sum_had[lnu_jetcomb_idx_prod[2]]

            with profile_task(
                f"calculate chi2 for hypotheses {n_jets}",
                indent_level=2,
                min_verbose_level=2,
            ):
                hyp_top_had_chi2 = ((hyp_top_had.mass - chi2_pars.m_had) / chi2_pars.s_had) ** 2
                # store number of jets matched to hadronic decay
                hyp_n_jet_had = ak.ones_like(hyp_top_had_chi2, dtype=np.uint8) * n_jet_had

        # reduce hypotheses based on minimal total chi2 score
        with profile_task(
            f"select best hypothesis {n_jets}",
            indent_level=2,
            min_verbose_level=2,
        ):
            if is_boosted_regime:
                hyp_top_chi2 = hyp_top_lep_chi2
            else:
                hyp_top_chi2 = hyp_top_lep_chi2 + hyp_top_had_chi2

            hyp_top_chi2_argmin = ak.argmin(hyp_top_chi2, axis=1, keepdims=True)

            # store final leptonic top
            top_lep = ak.firsts(hyp_top_lep[hyp_top_chi2_argmin])
            n_jet_lep = ak.firsts(hyp_n_jet_lep[hyp_top_chi2_argmin])
            top_lep_chi2 = ak.firsts(hyp_top_lep_chi2[hyp_top_chi2_argmin])

            # get mapped jet indices
            jetcomb_idx = lnu_jetcomb_idx_prod[2][hyp_top_chi2_argmin]
            jet_idxs_lep = ak.concatenate([
                jet_idx[jetcomb_idx]
                for jet_idx in jet_idx_comb_lep
            ], axis=1)

            # store final hadronic top
            if is_boosted_regime:
                top_had = ak.firsts(topjet_lv)
                top_had_chi2 = ((ak.firsts(topjet_msoftdrop) - chi2_pars.m_had) / chi2_pars.s_had) ** 2
                n_jet_had = ak.zeros_like(n_jet_lep, dtype=np.uint8)
                # array of empty lists
                jet_idxs_had = ak.values_astype(
                    ak.drop_none(
                        ak.mask(
                            hyp_top_chi2_argmin,
                            ak.zeros_like(hyp_top_chi2_argmin, dtype=bool),
                            valid_when=True,
                        ),
                    ),
                    np.uint8,
                )
            else:
                top_had = ak.firsts(hyp_top_had[hyp_top_chi2_argmin])
                top_had_chi2 = ak.firsts(hyp_top_had_chi2[hyp_top_chi2_argmin])
                n_jet_had = ak.firsts(hyp_n_jet_had[hyp_top_chi2_argmin])
                jet_idxs_had = ak.concatenate([
                    jet_idx[jetcomb_idx]
                    for jet_idx in jet_idx_comb_had
                ], axis=1)

            # store final chi2 score
            chi2 = top_had_chi2 + top_lep_chi2

        return {
            "top_had": top_had,
            "top_lep": top_lep,
            "n_jet_had": n_jet_had,
            "n_jet_lep": n_jet_lep,
            "jet_idxs_had": jet_idxs_had,
            "jet_idxs_lep": jet_idxs_lep,
            "top_had_chi2": top_had_chi2,
            "top_lep_chi2": top_lep_chi2,
            "chi2": chi2,
        }

    # threads over all allowed multiplicities of jets
    # assigned to the leptonic and hadronic top quark decays
    def main_loop(
        jet_lv,
        topjet_lv,
        topjet_msoftdrop,
        lepton_lv,
        nu_cands_lv,
        regime,
    ):
        # obtain all possible jet multiplicities for leptonic top decay
        iter_n_jets = [range(n_jet_lep_range[0], n_jet_lep_range[1] + 1)]

        # resolved case: extend iterator list to cover hadronic top decay
        if regime == "resolved":
            iter_n_jets.append(range(n_jet_had_range[0], n_jet_had_range[1] + 1))

        # loop over all jet multiplicities and collect results
        comb_results = None if merge_mode == "eager" else {}
        total_merge_time = 0.
        for n_jets in itertools.product(*iter_n_jets):

            # skip if too few/many jets mapped to overall ttbar decay
            n_jet_ttbar = sum(n_jets)
            if (
                regime == "resolved" and
                not (n_jet_ttbar_range[0] <= n_jet_ttbar <= n_jet_ttbar_range[1])
            ):
                continue

            # do the reconstruction
            with profile_task(
                f"{regime} reco with {n_jets} jets",
                indent_level=1,
                min_verbose_level=1,
            ):
                results = ttbar_combinatorics(
                    jet_lv,
                    topjet_lv,
                    topjet_msoftdrop,
                    lepton_lv,
                    nu_cands_lv,
                    n_jets=n_jets,
                    regime=regime,
                )

            if merge_mode == "eager":
                # merge results immediately
                with profile_task(
                    "merge to current best results",
                    indent_level=1,
                    min_verbose_level=2,
                ) as t:
                    comb_results = merge_sequential(comb_results, results)

                if profile_time:
                    total_merge_time += t.duration
            else:
                # add results to a dict to be merged later
                comb_results[n_jets] = results

        # finally merge comb_results across all values of `n_jets`
        if merge_mode == "lazy":
            with profile_task(
                "merge results for all combination multiplicities",
                indent_level=1,
                min_verbose_level=2,
            ):
                comb_results = merge_all(comb_results)

        # if merging was done eagerly, report on cumulated time spent
        if profile_time and merge_mode == "eager" and verbose_level >= 2:
            self.task.publish_message(
                "total time spent merging: "
                f"{human_duration(seconds=total_merge_time)}",
            )

        return comb_results

    def apply_chunked(func, arrays, max_chunk_size, **kwargs):
        """
        Apply function `func` to identically-sized `arrays` in a chunked way
        and merge the results. The `func` should return an `ak.Array` or a
        dictionary containing `ak.Array` objects.
        """
        result = None
        size = len(arrays[0])
        n_chunks = max(1, int(math.ceil(size / max_chunk_size)))
        task.publish_message(
            f"processing {size} events in {n_chunks} sub-chunks",
        )
        for i_chk, arrays_chk in enumerate(
            iter_chunks(*arrays, max_chunk_size=max_chunk_size),
        ):
            with profile_task(
                f"processing sub-chunk {i_chk + 1}/{n_chunks}",
            ):

                new_result = func(*arrays_chk, **kwargs)

                if result is None:
                    result = new_result
                elif isinstance(result, ak.Array):
                    result = ak.to_packed(ak.concatenate([result, new_result], axis=0))
                elif isinstance(result, dict):
                    assert set(result) == set(new_result)
                    result = {
                        key: ak.to_packed(ak.concatenate([result[key], new_result[key]], axis=0))
                        for key in result
                    }

        return result

    # apply main loop in both regimes
    comb_results = {}

    for regime in ("resolved", "boosted"):
        comb_results[regime] = apply_chunked(
            main_loop,
            (
                jet_lv[regime],
                topjet_lv,
                topjet.msoftdrop,
                lepton_lv,
                nu_cands_lv,
            ),
            regime=regime,
            max_chunk_size=max_chunk_size,
        )

    # merge regimes
    with profile_task("merge resolved and boosted reconstructions"):
        result_keys = set(comb_results["resolved"])
        assert result_keys == set(comb_results["boosted"]), \
            "resolved and boosted result keys mismatched"
        comb_results = {
            key: ak.to_packed(ak.where(
                is_boosted,
                comb_results["boosted"][key],
                comb_results["resolved"][key],
            ))
            for key in result_keys
        }

    # store final top
    top_had = lv_mass(comb_results["top_had"])
    top_lep = lv_mass(comb_results["top_lep"])

    # store mapped jet indices and counts
    jet_idxs_had = comb_results["jet_idxs_had"]
    jet_idxs_lep = comb_results["jet_idxs_lep"]
    n_jet_had = comb_results["n_jet_had"]
    n_jet_lep = comb_results["n_jet_lep"]

    # -- identify the b-jet assigned to the hadronic top decay
    # resolved regime: among the AK4 jets assigned to the hadronic top decay,
    # take the one with the highest b-tag score that also passes the b-tag
    # working point (result is missing if none of them do)
    had_jets = jet[jet_idxs_had]
    had_jet_is_b = jet_is_b[jet_idxs_had]
    had_jet_btag_score = jet_btag_score[jet_idxs_had]

    had_bjets = had_jets[had_jet_is_b]
    had_bjet_scores = had_jet_btag_score[had_jet_is_b]
    n_bjet_had = ak.fill_none(ak.num(had_bjets, axis=1), 0)

    bjet_score_argmax = ak.argmax(had_bjet_scores, axis=1, keepdims=True)
    hadronic_b_resolved = ak.firsts(had_bjets[bjet_score_argmax])

    # boosted regime: the hadronic top is identified with a single merged AK8 jet
    # with two soft-drop subjets; pick whichever subjet has the higher b-tag score
    # as a stand-in for "the" hadronic b-jet (subjet indices are local to the
    # per-event `SubJet` collection, with -1 meaning "no such subjet")
    topjet_full = ak.firsts(topjet)  # full FatJetTopTagDeltaRLepton record, one candidate per boosted event

    subjet_idx1 = ak.mask(topjet_full.subJetIdx1, topjet_full.subJetIdx1 >= 0)
    subjet_idx2 = ak.mask(topjet_full.subJetIdx2, topjet_full.subJetIdx2 >= 0)
    subjet1 = ak.firsts(events.SubJet[ak.singletons(subjet_idx1)])
    subjet2 = ak.firsts(events.SubJet[ak.singletons(subjet_idx2)])

    subjets = ak.concatenate([ak.singletons(subjet1), ak.singletons(subjet2)], axis=1)
    # Implementing new eras - Alex
    subjet_btag_column = self.config_inst.x.jet_selection.ak8.subjet_btagger.column
    subjet_score_argmax = ak.argmax(subjets[subjet_btag_column], axis=1, keepdims=True)
    hadronic_b_boosted = lv_mass(ak.firsts(subjets[subjet_score_argmax]))

    # combine both regimes per event, same pattern used to merge `comb_results`
    hadronic_b = lv_mass(ak.zip({
        var: ak.where(
            is_boosted,
            getattr(hadronic_b_boosted, var),
            getattr(hadronic_b_resolved, var),
        )
        for var in ("pt", "eta", "phi", "mass")
    }))

    # -- identify the b-jet assigned to the leptonic top decay
    # the leptonic top is built from AK4 jets in both regimes: among them, take
    # the one with the highest b-tag score that also passes the b-tag working
    # point (result is missing if none of them do)
    lep_jets = jet[jet_idxs_lep]
    lep_jet_is_b = jet_is_b[jet_idxs_lep]
    lep_jet_btag_score = jet_btag_score[jet_idxs_lep]

    lep_bjets = lep_jets[lep_jet_is_b]
    lep_bjet_scores = lep_jet_btag_score[lep_jet_is_b]
    n_bjet_lep = ak.fill_none(ak.num(lep_bjets, axis=1), 0)

    lep_bjet_score_argmax = ak.argmax(lep_bjet_scores, axis=1, keepdims=True)
    leptonic_b = lv_mass(ak.firsts(lep_bjets[lep_bjet_score_argmax]))

    # store final chi2 scores
    top_had_chi2 = comb_results["top_had_chi2"]
    top_lep_chi2 = comb_results["top_lep_chi2"]
    chi2 = comb_results["chi2"]

    # sum over top quarks to form ttbar system
    ttbar = lv_mass(top_had + top_lep)

    # -- calculate cos(theta*)

    # boost lepton + leptonic top quark to ttbar rest frame
    top_lep_ttrest = top_lep.boost(-ttbar.boostvec)
    top_had_ttrest = top_had.boost(-ttbar.boostvec)

    # get cosine from three-vector dot product and magnitudes
    cos_theta_star = ttbar.pvec.dot(top_lep_ttrest.pvec) / (ttbar.pvec.p * top_lep_ttrest.pvec.p)
    abs_cos_theta_star = abs(cos_theta_star)

    # -- calculate energy of hadronic and leptonic top
    top_had_energy = np.sqrt((top_had.mass) ** 2 + (top_had.pt) ** 2)
    top_lep_energy = np.sqrt((top_lep.mass) ** 2 + (top_lep.pt) ** 2)

    
    # -- calculate asymmetry -Alex

    # use lepton charge to decide which reconstructed top is the "top" vs "antitop"
    lepton_is_negative = ak.fill_none(lepton_charge < 0, False)

    top = ak.to_packed(ak.where(lepton_is_negative, top_had, top_lep))
    antitop = ak.to_packed(ak.where(lepton_is_negative, top_lep, top_had))

    # |y_t|, |y_tbar| (note: top_*_energy above is the transverse mass m_T, not E, so it must not
    # be used in 1/2 ln((E + p_z) / (E - p_z)))
    y_t = abs(_rapidity(lv_mass(top)))
    y_tbar = abs(_rapidity(lv_mass(antitop)))
    delta_y = y_t - y_tbar
    tanh_y = np.tanh(delta_y)

    # -- calculate angular vars for entanglement/spin-correlation observables

    # physical top quark (not antitop), boosted into the ttbar rest frame,
    # reusing the top_had/top_lep boosts already computed above
    top_ttrest = ak.to_packed(ak.where(lepton_is_negative, top_had_ttrest, top_lep_ttrest))

    # orthonormal helicity basis (k, n, r) in the ttbar rest frame, with the fixed lab-frame
    # beam axis (0, 0, 1) as reference direction (see `lv_nrk`)
    nrk = lv_nrk(top_ttrest)

    # propagate the lepton and the hadronic b-jet from the lab frame into the
    # rest frame of their own parent top (lab -> ttbar rest frame -> parent-top
    # rest frame), then take their direction of flight there
    lepton_ttrest = lv_mass(lepton).boost(-ttbar.boostvec)
    lepton_topframe = lepton_ttrest.boost(-top_lep_ttrest.boostvec)
    lepton_dir = lepton_topframe.pvec / lepton_topframe.pvec.p

    hadronic_b_ttrest = hadronic_b.boost(-ttbar.boostvec)
    hadronic_b_topframe = hadronic_b_ttrest.boost(-top_had_ttrest.boostvec)
    hadronic_b_dir = hadronic_b_topframe.pvec / hadronic_b_topframe.pvec.p

    # project both directions onto the shared (k, n, r) basis
    lepton_k = lepton_dir.dot(nrk["k"])
    lepton_n = lepton_dir.dot(nrk["n"])
    lepton_r = lepton_dir.dot(nrk["r"])

    bjet_k = hadronic_b_dir.dot(nrk["k"])
    bjet_n = hadronic_b_dir.dot(nrk["n"])
    bjet_r = hadronic_b_dir.dot(nrk["r"])

    # cos_phi: cosine of the opening angle between the two decay-product
    # directions, each expressed in its own parent's rest frame
    cos_phi = lepton_k * bjet_k + lepton_n * bjet_n + lepton_r * bjet_r

    # cos_phi_tilde: same, but with the n-component of the *physical top's*
    # decay product sign-flipped.
    cos_phi_tilde = lepton_k * bjet_k - lepton_n * bjet_n + lepton_r * bjet_r


    # write out columns
    for var in ("pt", "eta", "phi", "mass"):
        events = set_ak_column(events, f"TTbar.top_had_{var}", ak.fill_none(getattr(top_had, var), EMPTY_FLOAT))
        events = set_ak_column(events, f"TTbar.top_lep_{var}", ak.fill_none(getattr(top_lep, var), EMPTY_FLOAT))
        events = set_ak_column(events, f"TTbar.{var}", ak.fill_none(getattr(ttbar, var), EMPTY_FLOAT))
        events = set_ak_column(events, f"TTbar.top_{var}", ak.fill_none(getattr(top, var), EMPTY_FLOAT))
        events = set_ak_column(events, f"TTbar.antitop_{var}", ak.fill_none(getattr(antitop, var), EMPTY_FLOAT))
        events = set_ak_column(events, f"TTbar.bjet_had_{var}", ak.fill_none(hadronic_b[var], EMPTY_FLOAT))
        events = set_ak_column(events, f"TTbar.bjet_lep_{var}", ak.fill_none(leptonic_b[var], EMPTY_FLOAT))
    #Alex angular vars
    events = set_ak_column(events, "TTbar.n_bjet_had", n_bjet_had)
    events = set_ak_column(events, "TTbar.n_bjet_lep", n_bjet_lep)
    events = set_ak_column(events, "TTbar.cos_phi", ak.fill_none(cos_phi, EMPTY_FLOAT))
    events = set_ak_column(events, "TTbar.cos_phi_tilde", ak.fill_none(cos_phi_tilde, EMPTY_FLOAT))
    events = set_ak_column(events, "TTbar.cos_theta", ak.fill_none(nrk["cos_theta"], EMPTY_FLOAT))
    events = set_ak_column(events, "TTbar.lepton_k", ak.fill_none(lepton_k, EMPTY_FLOAT))
    events = set_ak_column(events, "TTbar.lepton_n", ak.fill_none(lepton_n, EMPTY_FLOAT))
    events = set_ak_column(events, "TTbar.lepton_r", ak.fill_none(lepton_r, EMPTY_FLOAT))
    events = set_ak_column(events, "TTbar.bjet_k", ak.fill_none(bjet_k, EMPTY_FLOAT))
    events = set_ak_column(events, "TTbar.bjet_n", ak.fill_none(bjet_n, EMPTY_FLOAT))
    events = set_ak_column(events, "TTbar.bjet_r", ak.fill_none(bjet_r, EMPTY_FLOAT))

    # charge-corrected top/antitop assignment of the (k, n, r) decay-product observables.
    #
    # `lepton_k/n/r` and `bjet_k/n/r` are always attached to the *leptonically*/*hadronically*
    # decaying top, not to "the top quark" vs "the antitop quark" -- which one is which flips
    # event by event with the lepton charge (a W+ -> l+ nu comes from the top, a W- -> l- nubar
    # from the antitop; same logic as `lepton_is_negative` used above for `top`/`antitop`).
    # Since the lepton and the b-jet have different spin-analyzing power, extracting the
    # top/antitop polarization vectors and the spin correlation matrix from these observables
    # requires keeping the two charge sub-samples (and thus source particles) separate rather
    # than combining lepton_k/n/r and bjet_k/n/r into a single "top" observable directly. Each
    # of the following columns is therefore masked to EMPTY_FLOAT outside the event sub-sample
    # in which it is meaningful, so that a downstream expectation-value calculation can combine
    # the (disjoint) sub-samples with the correct spin-analyzing power for each.
    #
    # Axis convention (Bernreuther, Heisler & Si, arXiv:1508.05271): the top-side decay product
    # is projected onto (k, n, r), the antitop-side one onto (-k, -n, -r). `lepton_*`/`bjet_*`
    # above use the shared top-based basis (as needed for cos_phi), so the antitop-side values
    # are sign-flipped here.
    for component, lep_val, bjet_val in (
        ("k", lepton_k, bjet_k),
        ("n", lepton_n, bjet_n),
        ("r", lepton_r, bjet_r),
    ):
        events = set_ak_column(
            events, f"TTbar.top_lepton_{component}",
            ak.fill_none(ak.where(lepton_is_negative, EMPTY_FLOAT, lep_val), EMPTY_FLOAT),
        )
        events = set_ak_column(
            events, f"TTbar.top_bjet_{component}",
            ak.fill_none(ak.where(lepton_is_negative, bjet_val, EMPTY_FLOAT), EMPTY_FLOAT),
        )
        events = set_ak_column(
            events, f"TTbar.atop_lepton_{component}",
            ak.fill_none(ak.where(lepton_is_negative, -lep_val, EMPTY_FLOAT), EMPTY_FLOAT),
        )
        events = set_ak_column(
            events, f"TTbar.atop_bjet_{component}",
            ak.fill_none(ak.where(lepton_is_negative, EMPTY_FLOAT, -bjet_val), EMPTY_FLOAT),
        )
    events = set_ak_column(events, "TTbar.top_had_energy", ak.fill_none(top_had_energy, EMPTY_FLOAT))
    events = set_ak_column(events, "TTbar.top_lep_energy", ak.fill_none(top_lep_energy, EMPTY_FLOAT))
    events = set_ak_column(events, "TTbar.n_jet_had", ak.fill_none(n_jet_had, -1))
    events = set_ak_column(events, "TTbar.n_jet_lep", ak.fill_none(n_jet_lep, -1))
    events = set_ak_column(events, "TTbar.n_jet_sum", ak.fill_none(n_jet_lep + n_jet_had, -1))
    events = set_ak_column(events, "TTbar.jet_idxs_had", ak.drop_none(jet_idxs_had))
    events = set_ak_column(events, "TTbar.jet_idxs_lep", ak.drop_none(jet_idxs_lep))
    events = set_ak_column(events, "TTbar.chi2_had", ak.fill_none(top_had_chi2, EMPTY_FLOAT))
    events = set_ak_column(events, "TTbar.chi2_lep", ak.fill_none(top_lep_chi2, EMPTY_FLOAT))
    events = set_ak_column(events, "TTbar.chi2", ak.fill_none(chi2, EMPTY_FLOAT))
    events = set_ak_column(events, "TTbar.cos_theta_star", ak.fill_none(cos_theta_star, EMPTY_FLOAT))
    events = set_ak_column(events, "TTbar.abs_cos_theta_star", ak.fill_none(abs_cos_theta_star, EMPTY_FLOAT))
    #Alex asymmetry
    events = set_ak_column(events, "TTbar.delta_y", ak.fill_none(delta_y, EMPTY_FLOAT))
    events = set_ak_column(events, "TTbar.tanh_y", ak.fill_none(tanh_y, EMPTY_FLOAT))


    if self.dataset_inst.is_mc:
        # run producer to obtain gen-level ttbar
        events = self[ttbar_gen](events, **kwargs)
        gen_ttbar = events["GenTTbar"]
        gen_part = events["GenPart"]
        gen_top_1 = ak.firsts(gen_part[gen_ttbar.top_1])
        gen_top_2 = ak.firsts(gen_part[gen_ttbar.top_2])

        # match gen-level tops to hadronic and leptonic reco tops
        dr_top_had_gen_top_1 = top_had.delta_r(gen_top_1)
        dr_top_lep_gen_top_2 = top_lep.delta_r(gen_top_2)
        dr_top_had_gen_top_2 = top_had.delta_r(gen_top_2)
        dr_top_lep_gen_top_1 = top_lep.delta_r(gen_top_1)

        dr_sum_match_12 = dr_top_had_gen_top_1 + dr_top_lep_gen_top_2
        dr_sum_match_21 = dr_top_had_gen_top_2 + dr_top_lep_gen_top_1

        top_had_first = dr_sum_match_12 < dr_sum_match_21
        gen_top_had = ak.where(
            top_had_first,
            gen_top_1,
            gen_top_2,
        )
        gen_top_lep = ak.where(
            top_had_first,
            gen_top_2,
            gen_top_1,
        )
        gen_w_had = gen_part[ak.where(
            top_had_first,
            gen_ttbar.w_1,
            gen_ttbar.w_2,
        )]
        gen_w_lep = gen_part[ak.where(
            top_had_first,
            gen_ttbar.w_2,
            gen_ttbar.w_1,
        )]
        gen_ttbar_lv = lv_mass(gen_top_had) + lv_mass(gen_top_lep)
        gen_ttbar_unmatched = lv_mass(gen_top_1) + lv_mass(gen_top_2)

        # -- calculate gen-level cos(theta*)

        # boost lepton + leptonic top quark to ttbar rest frame
        gen_top_lep_ttrest = lv_mass(gen_top_lep).boost(-gen_ttbar_lv.boostvec)
        gen_cos_theta_star = (
            gen_ttbar_lv.pvec.dot(gen_top_lep_ttrest.pvec) / (gen_ttbar_lv.pvec.p * gen_top_lep_ttrest.pvec.p)
        )
        gen_abs_cos_theta_star = abs(gen_cos_theta_star)

        dr_gen_top_had = lv_mass(gen_top_had).delta_r(top_had)
        dr_gen_top_lep = lv_mass(gen_top_lep).delta_r(top_lep)
        dr_gen_ttbar = gen_ttbar_lv.delta_r(ttbar)

        def set_ak_column_ef(events, name, value):
            """Set float column, replacing missing values by EMPTY_FLOAT."""
            return set_ak_column(events, name, ak.fill_none(value, EMPTY_FLOAT))

        for var in ("pt", "eta", "phi", "mass"):
            events = set_ak_column_ef(events, f"TTbar.gen_top_had_{var}", getattr(gen_top_had, var))
            events = set_ak_column_ef(events, f"TTbar.gen_top_lep_{var}", getattr(gen_top_lep, var))
            events = set_ak_column_ef(events, f"TTbar.gen_w_had_{var}", getattr(gen_w_had, var))
            events = set_ak_column_ef(events, f"TTbar.gen_w_lep_{var}", getattr(gen_w_lep, var))
            events = set_ak_column_ef(events, f"TTbar.gen_{var}", getattr(gen_ttbar_lv, var))
        events = set_ak_column_ef(events, "TTbar.gen_top_had_delta_r", dr_gen_top_had)
        events = set_ak_column_ef(events, "TTbar.gen_top_lep_delta_r", dr_gen_top_lep)
        events = set_ak_column_ef(events, "TTbar.gen_delta_r", dr_gen_ttbar)
        events = set_ak_column_ef(events, "TTbar.gen_cos_theta_star", gen_cos_theta_star)
        events = set_ak_column_ef(events, "TTbar.gen_abs_cos_theta_star", gen_abs_cos_theta_star)

        # -- gen-level charge-asymmetry observable (AN-26-039, Eqs. 17/19); the physical top is
        # the one with positive pdgId
        gen_1_is_top = gen_top_1.pdgId > 0
        gen_top = ak.where(gen_1_is_top, gen_top_1, gen_top_2)
        gen_antitop = ak.where(gen_1_is_top, gen_top_2, gen_top_1)
        gen_delta_y = abs(_rapidity(lv_mass(gen_top))) - abs(_rapidity(lv_mass(gen_antitop)))
        events = set_ak_column_ef(events, "TTbar.gen_delta_y", gen_delta_y)
        events = set_ak_column_ef(events, "TTbar.gen_tanh_y", np.tanh(gen_delta_y))

        # -- gen-level (parton-level) spin observables, as a truth reference for the reco-level
        # `top_*`/`atop_*` columns above (shared with the standalone `gen_spin` producer, see
        # `mtt.production.ttbar_gen_spin`)
        for name, value in gen_spin_observables(events).items():
            events = set_ak_column_ef(events, name, value)

        events = set_ak_column_ef(events, "GenTTbar.ttbar_mass", gen_ttbar_unmatched.mass)
        events = set_ak_column_ef(events, "GenTTbar.mass_diff", gen_ttbar_unmatched.mass - gen_ttbar_lv.mass)

    # recalculate category ids with ttbar information in extra producer

    return events


@uic.init
def uic_init(self: Producer) -> None:
    if hasattr(self, "dataset_inst") and self.dataset_inst.is_mc:
        self.uses |= {ttbar_gen}
        self.produces |= {ttbar_gen}

    # add the configured b-tag discriminant column dynamically, since its name
    # depends on the analysis config (e.g. "btagDeepFlavB")
    config_inst = getattr(self, "config_inst", None)
    if config_inst:
        btag_column = config_inst.x.jet_selection.ak4.btagger.column
        self.uses.add(f"Jet.{btag_column}")
        # Implementing new eras - Alex
        subjet_btag_column = config_inst.x.jet_selection.ak8.subjet_btagger.column
        self.uses.add(f"SubJet.{subjet_btag_column}")


@producer(
    produces={"category_ids"},
    exposed=True,
)
def add_prod_cats(self: Producer, events: ak.Array, **kwargs) -> ak.Array:
    """
    Add production categories to the events.
    """
    if getattr(self.config_inst.x, "added_categories_ml", False):
        logger.warning(
            "production categories have already been added via 'add_categories_ml' "
            "producer; skipping addition via 'add_prod_cats'.",
        )
        return events
    # recalculate category ids with ttbar information
    events = self[category_ids](events, **kwargs)

    return events


@add_prod_cats.requires
def add_prod_cats_reqs(self: Producer, task: law.Task, reqs: dict) -> None:
    if "uic" in reqs or task.producer != "add_prod_cats":
        return

    producer_inst = task.build_producer_inst("uic", params={
        "dataset": task.dataset,
        "dataset_inst": task.dataset_inst,
        "config": task.config,
        "config_inst": task.config_inst,
        "analysis": task.analysis,
        "analysis_inst": task.analysis_inst,
    })
    from columnflow.tasks.production import ProduceColumns
    reqs["uic"] = ProduceColumns.req(
        task,
        producer="uic",
        producer_inst=producer_inst,
    )


@add_prod_cats.setup
def add_prod_cats_setup(
    self: Producer, task: law.Task, reqs: dict, inputs: dict, reader_targets: law.util.InsertableDict,
) -> None:
    reader_targets["columns"] = inputs["uic"]["columns"]


@add_prod_cats.init
def add_prod_cats_init(self: Producer) -> None:
    # add production categories to config
    if not self.config_inst.get_aux("has_categories_production", False):
        add_categories_production(self.config_inst)
        self.config_inst.x.has_categories_production = True

    self.uses.add(category_ids)
    self.produces.add(category_ids)
