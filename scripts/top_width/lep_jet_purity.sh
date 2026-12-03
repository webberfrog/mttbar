#!/usr/bin/env bash

#
# Top-width step 0b: how often is the jet that the chi2 assignment pairs with the lepton the b-jet of the leptonic
# top? Reports the purity for two denominators (all events, and events where that b can be reconstructed at all),
# split by the number of b-tags and by whether the paired jet is itself b-tagged
# (uic/plotting/plot_functions_purity.py).
#
# Needs `uic_law.cfg` (the `lep_jet_origin_ext` variable and the `top_width_truth` producer only exist there) and the
# shared store, so run `source uic_setup.sh` first (it switches the config and sets CF_STORE_LOCAL to ../mtt_store).
#
# Step 1 runs one new, light, MC-only producer. It reads the cached tw_v1 selection/reduction and writes its own
# output (prod__top_width_truth), so the cached `default` columns (also used by the gen-mass check) are not touched.
# Step 2 makes the histograms and the plots; run it per category by changing CATEGORIES.
# Both steps are run by the user.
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

# 1. Truth column: does a jet exist near the gen b of the leptonic top? (singular --producer here)
law run cf.ProduceColumns "${common[@]}" --dataset tt_sl_powheg --producer top_width_truth

# 2. Purity tables and plot, one law call per category (see the note in gen_mass_fit.sh: columnflow orders lists of
#    categories / variables through sets, so a list can be mapped to its branches inconsistently). The tables are
#    logged and written to TABLE_FILE with the category name appended (lep_jet_purity_tables_incl.txt, ...).
#    Plural --producers here.
table_file="${TABLE_FILE:-$MTT_BASE/lep_jet_purity_tables.txt}"
for category in ${CATEGORIES:-incl 1e 1m}; do
    law run cf.PlotVariables2D "${common[@]}" \
        --datasets tt_sl_powheg \
        --processes tt_sl \
        --categories "$category" \
        --producers default,top_width_truth \
        --hist-producer all_weights \
        --variables lep_jet_origin_ext-n_bjet \
        --plot-function uic.plotting.plot_functions_purity.plot_lep_jet_purity \
        --general-settings "table_file=$table_file" \
        --cms-label wip \
        --file-types png
done

# Example: CATEGORIES="incl" bash scripts/top_width/lep_jet_purity.sh   (default: incl 1e 1m, separated by spaces)
#          The first law call is cached after its first run.
