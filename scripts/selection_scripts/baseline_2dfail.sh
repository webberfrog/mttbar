#!/usr/bin/env bash

#
# Baseline for the "data failing the lepton/jet 2D cut as QCD" study (branch
# feature/data_fail_lepton_jet_2d_selection). Run BEFORE changing any selection/production code:
# htcondor jobs import the live checkout (htcondor_share_software: True), so editing mtt/ while
# this runs would change the baseline.
#
# 1. cf.PlotCutflow         (needs only SelectEvents + cutflow histograms)
# 2. cf.PlotVariables1D     (full chain, SelectEvents is then already cached)
# Both are run twice: absolute, then shape-normalized (suffix "norm", see below).
#
# Run in tmux/screen on a NAF node, from a shell that did `source setup.sh dev`:
#   bash scripts/selection_scripts/baseline_2dfail.sh
#
# After the 2D-fail change, rerun with a NEW version and the same arguments, e.g.
#   VERSION=2dfail_v1 bash scripts/selection_scripts/baseline_2dfail.sh
# (use CONFIG=run3_mtt_2024_nano_v15_medium_limited_new for a less sparse QCD, but do not mix
# configs within one comparison).
#

# kill_on_str signals the whole process group: job control (set -m) keeps the script itself out of
# it, and pipefail makes the `&&` below stop if the cutflow run fails or is killed
set -m
set -o pipefail

VERSION="${VERSION:-baseline_2dfail}"
CONFIG="${CONFIG:-run3_mtt_2024_nano_v15_limited_new}"
# the defaults reproduce the baseline; override them for the 2D-fail run, e.g.
#   export LAW_CONFIG_FILE=$MTT_BASE/uic_law.cfg && law index --verbose   # once per shell
#   VERSION=dfl2d_limited \
#   PROCESSES=data,tt,qcd,data_fail_lepton_jet_2d \
#   CATEGORIES=incl,1m__0t__pt_high,1m__1t__pt_high \
#   bash scripts/selection_scripts/baseline_2dfail.sh
PROCESSES="${PROCESSES:-data,tt,qcd}"
CATEGORIES="${CATEGORIES:-incl}"

# the shadow process and the pt_high categories only exist in uic/ (uic_law.cfg), not in law.cfg
if [[ "${PROCESSES}${CATEGORIES}" == *data_fail_lepton_jet_2d* || "${CATEGORIES}" == *pt_high* ]] \
        && [[ "${LAW_CONFIG_FILE}" != *uic_law.cfg ]]; then
    echo "needs the UIC config; run: export LAW_CONFIG_FILE=\$MTT_BASE/uic_law.cfg && law index --verbose" >&2
    echo "(LAW_CONFIG_FILE is currently '${LAW_CONFIG_FILE}')" >&2
    exit 1
fi

# WORKERS: number of workflow tasks (about: datasets) the local scheduler drives at the same time;
#   with htcondor each worker submits and polls the jobs of one task, so this is the real limit
#   on how many jobs run in parallel. Each worker is a local process on the submit node.
# TASKS_PER_JOB: branches (input files) processed by one condor job; fewer, longer jobs mean less
#   queue/startup overhead, but less parallelism within a dataset.
# PARALLEL_JOBS: cap on running jobs PER workflow task (total is about WORKERS * PARALLEL_JOBS).
WORKERS="${WORKERS:-20}"
TASKS_PER_JOB="${TASKS_PER_JOB:-2}"
PARALLEL_JOBS="${PARALLEL_JOBS:-20}"

# the condor jobs need a valid grid proxy (an expired one fails late, exit code 40)
if ! voms-proxy-info --exists --valid 24:00 >/dev/null 2>&1; then
    echo "grid proxy missing or valid for < 24h; run: voms-proxy-init -voms cms -rfc -valid 192:00" >&2
    exit 1
fi

# WORKFLOW=htcondor (default) or WORKFLOW=local; the job options only exist for remote workflows
WORKFLOW="${WORKFLOW:-htcondor}"
workflow_args=()
if [[ "${WORKFLOW}" == "htcondor" ]]; then
    workflow_args=(--workflow htcondor --tasks-per-job "${TASKS_PER_JOB}" --parallel-jobs "${PARALLEL_JOBS}")
fi

# common arguments for all tasks
args=(
    --version "${VERSION}"
    --config "${CONFIG}"
    --workers "${WORKERS}"
    "${workflow_args[@]}"
    --calibrators skip_jecunc
    --selector default
    --categories "${CATEGORIES}"
    --cms-label wip
    --file-types png,pdf
    --yscale log
    #--remove-output 0,a,y
)

processes="${PROCESSES}"

# The variable list is a parameter of cf.CreateHistograms/cf.MergeHistograms, so ANY change to it
# (even dropping one variable) recomputes the histograms for every dataset; the upstream
# SelectEvents/ReduceEvents/ProduceColumns outputs stay cached. Keep the default to reuse the
# baseline_2dfail_* histograms; override it with VARIABLES=a,b,c.
variables="${VARIABLES:-ttbar_mass,ttbar_mass_ext,chi2_lt100,cos_theta_star,jet_lep_pt_rel_zoom,jet_lep_delta_r_zoom,muon_pt,electron_pt,puppi_met_pt,jet1_pt,n_jet}"

# PLOT_CUTFLOW=0 skips the cf.PlotCutflow step and only makes the variable plots
plot_cutflow="${PLOT_CUTFLOW:-1}"

# Every plot is made twice: absolute (stacked MC vs data) and shape-normalized (each process scaled
# to its own integral, so the shapes can be compared regardless of yield). --shape-norm is an
# insignificant parameter, i.e. it is NOT part of the output path, so the normalized plots need a
# different --plot-suffix, otherwise law sees the existing plots and skips the task. The
# histograms are cached, so the second pass only redraws. Output names get a "__norm" suffix.
# (to skip the normalized pass: PLOT_VARIANTS="abs" bash scripts/...)
plot_variants=(${PLOT_VARIANTS:-abs norm})

for variant in "${plot_variants[@]}"; do
    if [[ "${variant}" == "norm" ]]; then
        variant_args=(--shape-norm True --plot-suffix norm)
    else
        variant_args=()
    fi

    # "2>&1 | kill_on_str ':('" stops as soon as columnflow reports a failure (":(")
    if [[ "${plot_cutflow}" == "1" ]]; then
        law run cf.PlotCutflow \
            --processes "${processes}" \
            "${variant_args[@]}" \
            "${args[@]}" 2>&1 | kill_on_str ":(" \
        || exit 1
    fi

    law run cf.PlotVariables1D \
        --processes "${processes}" \
        --reducer default \
        --producers default \
        --hist-producer all_weights \
        --variables "${variables}" \
        "${variant_args[@]}" \
        "${args[@]}" 2>&1 | kill_on_str ":(" \
    || exit 1
done
