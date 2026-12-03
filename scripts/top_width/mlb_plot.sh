#!/usr/bin/env bash

#
# ROOT-style m_lb plots (uic.plotting.plot_functions_1d.plot_root_style), full tt_sl_powheg statistics.
# Reuses the cached tw_full_v1 histograms; only the plots are redrawn (--remove-output 0,a,y).
#
# Usage, from anywhere: bash scripts/top_width/mlb_plot.sh
#

cd "$( dirname "${BASH_SOURCE[0]}" )/../.." || exit 1
source uic_setup.sh

law run cf.PlotVariables1D \
    --version tw_full_v1 \
    --config run3_mtt_2024_nano_v15_new \
    --datasets tt_sl_powheg \
    --processes tt_sl \
    --categories incl \
    --calibrators skip_jecunc --selector default --reducer default \
    --producers default \
    --hist-producer all_weights \
    --variables mlb,mlb_btagged \
    --plot-function uic.plotting.plot_functions_1d.plot_root_style \
    --variable-settings "mlb,slice=0j;150j:mlb_btagged,slice=0j;150j" \
    --general-settings "info_text=Reco level (Powheg-Pythia8),process_text=TTToSemiLeptonic" \
    --cms-label pw \
    --file-types png,pdf \
    --remove-output 0,a,y \
    2>&1 | kill_on_str ":("
