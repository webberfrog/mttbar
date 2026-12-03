#!/usr/bin/env bash

#
# Top-width step 0a: is the gen top mass of tt_sl_powheg a Breit-Wigner, and with which mass and width?
# Fits the gen top and antitop mass with a Breit-Wigner and checks the tails (see
# uic/plotting/plot_functions_genmass.py). The result goes to the log and, with `table_file`, to a text file.
#
# Needs `uic_law.cfg` (the gen_mt_wide / gen_mtbar_wide variables only exist there); `.setups/dev.sh` defaults to
# `law.cfg`, so the config is switched below.
#
# Reads the cached tw_v1 ProduceColumns output (it already has TopWidth.gen_mt / gen_mtbar), so only the
# histograms and the plots are made.
#

: "${MTT_BASE:?run 'source setup.sh dev' first}"
export LAW_CONFIG_FILE="$MTT_BASE/uic_law.cfg"

# the text file the tables are also written to (the same tables are logged by the plot task)
table_file="${TABLE_FILE:-$MTT_BASE/gen_mass_fit_tables.txt}"

# One plot per variable: the top (gen_mt_wide) and the antitop (gen_mtbar_wide).
# Settings (--general-settings): fit_window=lo;hi (default: nominal mass +- 15 GeV), relativistic=True|False
# (which form is drawn; both are tabulated), plot_rebin=5 (drawing only), table_file=<path>.
law run cf.PlotVariables1D \
    --version tw_v1 \
    --config run3_mtt_2024_nano_v15_limited_new \
    --datasets tt_sl_powheg \
    --processes tt_sl \
    --categories incl \
    --calibrators skip_jecunc --selector default --reducer default \
    --producers default \
    --hist-producer all_weights \
    --variables gen_mt_wide,gen_mtbar_wide \
    --plot-function uic.plotting.plot_functions_genmass.plot_gen_mass_fit \
    --general-settings "table_file=$table_file" \
    --cms-label wip \
    --file-types png
# Note: with two variables both plots write to the same table_file; the second overwrites the first.
# Run the variables one after the other with different TABLE_FILE values to keep both.
