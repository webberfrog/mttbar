#!/usr/bin/env bash

#
# Extract the ttbar polarization vectors (P, P-bar) and spin correlation matrix (C) in the
# helicity (k, n, r) basis from expectation values of the lepton/b-jet decay-product angles,
# and plot them in the style of Fig. 17/19 of CMS-TOP-23-007 (arXiv:2409.11067), minus the
# simulation-comparison panel. See `mtt.plotting.plot_functions.plot_spin_density_matrix` for
# the method (a direct expectation-value extraction, not the paper's binned likelihood fit)
# and its caveats.
#

# the 12 charge-corrected 1D observables (see mtt/production/ttbar_reco_uic.py)
vars_1d=(
    top_lepton_k top_lepton_n top_lepton_r
    top_bjet_k top_bjet_n top_bjet_r
    atop_lepton_k atop_lepton_n atop_lepton_r
    atop_bjet_k atop_bjet_n atop_bjet_r
)

# the 18 joint 2D observables needed for the 9 C_ij correlation coefficients
# (one histogram per charge sub-sample per (i, j) pair)
vars_2d=()
for i in k n r; do
    for j in k n r; do
        vars_2d+=("top_lepton_${i}-atop_bjet_${j}")
        vars_2d+=("top_bjet_${i}-atop_lepton_${j}")
    done
done

variables="$(IFS=,; echo "${vars_1d[*]},${vars_2d[*]}")"

# parton-level counterparts (truth reference, MC only), using the b quark of the hadronic top
# as the hadronic-side spin analyzer, i.e. the like-for-like reference of the reco-level b-jet
# observables above (the gen_*_dquark_* columns are also produced if a kappa~1 analyzer is wanted)
gen_vars=()
for role in top atop; do
    for obj in lepton bjet; do
        for c in k n r; do gen_vars+=("gen_${role}_${obj}_${c}"); done
    done
done
for i in k n r; do
    for j in k n r; do
        gen_vars+=("gen_top_lepton_${i}-gen_atop_bjet_${j}")
        gen_vars+=("gen_top_bjet_${i}-gen_atop_lepton_${j}")
    done
done
gen_variables="$(IFS=,; echo "${gen_vars[*]}")"

# same, with the down-type quark from the hadronic W as the hadronic-side analyzer (kappa ~ 1)
gen_vars_dquark=()
for role in top atop; do
    for obj in lepton dquark; do
        for c in k n r; do gen_vars_dquark+=("gen_${role}_${obj}_${c}"); done
    done
done
for i in k n r; do
    for j in k n r; do
        gen_vars_dquark+=("gen_top_lepton_${i}-gen_atop_dquark_${j}")
        gen_vars_dquark+=("gen_top_dquark_${i}-gen_atop_lepton_${j}")
    done
done
gen_variables_dquark="$(IFS=,; echo "${gen_vars_dquark[*]}")"

# common arguments for all tasks
args=(
    # uic_v6 and older were produced before the nrk normalization fix (54db74e) and must not be
    --version uic_v7
    --config run3_mtt_2024_nano_v15_new
    --workers 5
    --workflow htcondor
    --cf.ProduceColumns-htcondor-memory 6GB
    #--remove-output 0,a,y
    --cms-label wip
    --file-types png
)

law run cf.PlotVariables1D \
    --multi-variable \
    --variables "${variables}" \
    --plot-function mtt.plotting.plot_functions.plot_spin_density_matrix \
    --general-settings kappa_lep=1.0,kappa_bjet=-0.39 \
    --categories chi2pass \
    --hist-producer all_weights \
    --processes \
        tt_sl \
    --datasets \
        tt_sl_powheg \
    --producers \
        category_ids,uic,features,weights,add_prod_cats \
    "${args[@]}"

# gen-level truth reference with the same analyzers (lepton + b) and kappa as the reco plot; should
# reproduce arXiv:1508.05271 table 6 up to the Run 3 energy and generator differences
# (C_kk ~ 0.33, C_nn ~ 0.33, C_rr ~ 0.07, C+_rk ~ -0.21, P ~ 0), with larger statistical
# uncertainties than a d-quark analyzer since |kappa_b| ~ 0.39
law run cf.PlotVariables1D \
    --multi-variable \
    --variables "${gen_variables}" \
    --plot-function mtt.plotting.plot_functions.plot_spin_density_matrix \
    --general-settings kappa_lep=1.0,kappa_bjet=-0.39,var_prefix=gen_,had_obj=bjet \
    --plot-suffix gen \
    --categories chi2pass \
    --hist-producer all_weights \
    --processes \
        tt_sl \
    --datasets \
        tt_sl_powheg \
    --producers \
        category_ids,uic,features,weights,add_prod_cats \
    "${args[@]}"

# full-phase-space gen-level reference: same gen observables and kappa as above, but on all
# generated events (no_selection selector, gen-only gen_spin producer), i.e. directly comparable
# to the parton-level predictions of arXiv:1508.05271 (C_kk ~ 0.33, C_nn ~ 0.33, C_rr ~ 0.07,
# C+_rk ~ -0.21, P ~ 0); the difference to the block above shows the effect of the selection.
# Uses the standalone `nosel` category and mc_weight-only weights (the reco-level scale factors in
# all_weights are not available without a selected lepton); simulation only.
law run cf.PlotVariables1D \
    --multi-variable \
    --variables "${gen_variables}" \
    --plot-function mtt.plotting.plot_functions.plot_spin_density_matrix \
    --general-settings kappa_lep=1.0,kappa_bjet=-0.39,var_prefix=gen_,had_obj=bjet \
    --plot-suffix gen_nosel \
    --categories nosel \
    --hist-producer mc_weight_only \
    --selector no_selection \
    --processes \
        tt_sl \
    --datasets \
        tt_sl_powheg \
    --producers \
        gen_spin \
    "${args[@]}"

# full-phase-space gen-level reference with the down-type quark as hadronic-side analyzer
# (kappa ~ 0.97 at NLO): independent of the b-quark analyzing power and of the b-quark shower, so
# comparing with the block above separates b-analyzer effects from the physics
law run cf.PlotVariables1D \
    --multi-variable \
    --variables "${gen_variables_dquark}" \
    --plot-function mtt.plotting.plot_functions.plot_spin_density_matrix \
    --general-settings kappa_lep=1.0,kappa_bjet=0.97,var_prefix=gen_,had_obj=dquark \
    --plot-suffix gen_nosel_dquark \
    --categories nosel \
    --hist-producer mc_weight_only \
    --selector no_selection \
    --processes \
        tt_sl \
    --datasets \
        tt_sl_powheg \
    --producers \
        gen_spin \
    "${args[@]}"
