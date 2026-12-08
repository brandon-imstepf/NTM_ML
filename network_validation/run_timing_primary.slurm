#!/bin/bash -l
# Table 4 run times (R1.m4), re-measured 12/8 with the restructured simulator at
# the primary parameter set (manifests/timing_primary.csv, 30 rows: 6 methods x 5
# repeats; make_timing_primary_manifest.py). All on node07, one CPU thread each,
# in the convention of the accuracy runs (W1 at lambda2 = lambda1; numeric flux
# solved per edge). At most 6 runs at a time, so the node is not oversubscribed.
#
# From network_validation/ on ROMULUS:
#   sbatch --array=1-30%6 run_timing_primary.slurm
# Afterwards (any machine with the outputs):
#   matlab -batch "timing_table3('outputs_timing_primary', 'timing_table4_primary.csv')"
#SBATCH --job-name=timing4
#SBATCH --partition=nodes
#SBATCH --nodelist=node07
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%A_%a.out

set -eo pipefail
VAULT=/home/bimstepf/endor/vault
export NTM_SIM_ROOT=$VAULT/Tau_Transport-jtorok_dev          # restructured code (not _orig)
export SNTM_OUT_DIR=$VAULT/NTM_ML/network_validation/outputs_timing_primary
export SNTM_LAMBDA2_W1=lambda1
export SNTM_FLUX_PER_EDGE=1                                     # ignored by the surrogate runs
mkdir -p "$SNTM_OUT_DIR"

# Refuse to run against the original code: the restructured simulator (11/1,
# speedup.patch) adds adjacency_cached.m; the per-edge flux option was added 11/3.
TN="$NTM_SIM_ROOT/Code/Transport_Network"
[[ -f "$TN/adjacency_cached.m" ]] \
    || { echo "$TN has no adjacency_cached.m: not the restructured simulator" >&2; exit 1; }
grep -q "flux_per_edge" "$TN/NetworkFluxCalculator.m" \
    || { echo "$TN/NetworkFluxCalculator.m has no flux_per_edge option" >&2; exit 1; }

exec bash "$VAULT/NTM_ML/network_validation/run_cases.slurm" manifests/timing_primary.csv 1
