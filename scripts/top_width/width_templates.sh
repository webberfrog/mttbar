#!/usr/bin/env bash

#
# Top-width step 2: build the width templates of the signal for the whole Gamma grid, one file per category and
# observable, plus a plot of a few of them. The law task `cf.PlotWidthTemplates` (uic/tasks/width.py) keeps the files
# in columnflow's output store next to the plots; see uic/plotting/plot_functions_templates.py for how the templates
# are made and what is in the files.
#
# Needs `uic_law.cfg` and the shared store, so run `source uic_setup.sh` first (it switches the config and sets
# CF_STORE_LOCAL to ../mtt_store), and `law index --verbose` once after pulling (the task is new). It reads the cached
# tw_v1 ProduceColumns output (TopWidth.gen_mt / gen_mtbar / mlb / lep_jet_is_b are already in it) and only makes
# histograms, so it is much lighter than the production.
#
# One law call per category and observable (columnflow orders lists of categories and variables through sets, so a
# list can be mapped to its branches inconsistently; see gen_mass_fit.sh).
#
# Variables of the 3D histogram: gen_mt_tmpl-gen_mtbar_tmpl-<observable>, e.g. ...-mlb_btagged, which keeps only the
# events whose lepton-paired jet is b-tagged (the requirement that is still being decided), or ...-mlb (all events).
#
# Output: $CF_STORE_LOCAL/new_analysis_mtt/cf.PlotWidthTemplates/run3_mtt_2024_nano_v15_limited_new/.../tw_v1/
#   templates__proc_tt_sl__cat_<category>__var_gen_mt_tmpl-gen_mtbar_tmpl-<observable>.npz   (the templates)
#   plot__proc_tt_sl__cat_<category>__var_gen_mt_tmpl-gen_mtbar_tmpl-<observable>.png        (the plot)
# `law run ... --print-output 0` prints the exact paths. Settings for the plot function (--general-settings, optional):
# gammas=<list separated by ;> (default: the ATLAS grid of 55 values), signal_process=tt_sl[;tt_dl;tt_fh],
# plot_gammas=0.7;3.0, relativistic=True|False.
#

: "${MTT_BASE:?run 'source uic_setup.sh' first}"
export LAW_CONFIG_FILE="$MTT_BASE/uic_law.cfg"

common=(
    --version tw_v1
    --config run3_mtt_2024_nano_v15_limited_new
    --calibrators skip_jecunc
    --selector default
    --reducer default
)

for category in ${CATEGORIES:-incl 1e 1m}; do
    for observable in ${OBSERVABLES:-mlb_btagged mlb}; do
        law run cf.PlotWidthTemplates "${common[@]}" \
            --datasets tt_sl_powheg \
            --processes tt_sl \
            --categories "$category" \
            --producers default \
            --hist-producer all_weights \
            --variables "gen_mt_tmpl-gen_mtbar_tmpl-$observable" \
            --cms-label wip \
            --file-types png
    done
done

# Examples: CATEGORIES=incl OBSERVABLES=mlb_btagged bash scripts/top_width/width_templates.sh
# To redo only the plots and files (the histograms stay cached) add `--remove-output 0,a,y` to the law call.
