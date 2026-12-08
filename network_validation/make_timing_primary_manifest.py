"""Manifest for the run times of Table 4 (R1.m4), re-measured 12/8 with the
restructured simulator (each compartment ODE solved once per time step) at the
setting of main text Figs. 9 and 10, the primary parameter set: CA1 seed,
gamma1 0.005, lambda1 0.02, delta 20, epsilon 80, init_rescale 0.01,
lambda2 = 0.01 (flux), as in outputs_consistent/rec_l2f__*__CA1__g0.005_l0.02_d20_e80.

REPEATS runs of each method; case ids end in __rep<k>, so each repeat is its
own output file. Submit with run_timing_primary.slurm (node07, one thread,
SNTM_LAMBDA2_W1=lambda1, SNTM_FLUX_PER_EDGE=1), then summarize with
    timing_table3('outputs_timing_primary', 'timing_table4_primary.csv')

    python make_timing_primary_manifest.py
"""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
COLUMNS = ["case_id", "method", "setting_id", "group", "seed", "subset",
           "gamma1", "lambda1", "delta", "epsilon", "init_rescale", "lambda2"]
SUBSET = "Hippocampus+PC+RSP"
METHODS = ["numeric", "lr", "sr", "interp", "gp", "mlp"]   # model order of the paper
REPEATS = 5
SEED, G, L, D, E = "CA1", 0.005, 0.02, 20, 80
SETTING = f"g{G:g}_l{L:g}_d{D:g}_e{E:g}"


def main():
    rows = []
    for rep in range(1, REPEATS + 1):          # repeats interleaved over methods
        for m in METHODS:
            rows.append({
                "case_id": f"timing__{m}__{SEED}__{SETTING}__rep{rep}",
                "method": m, "setting_id": f"timing__{SETTING}__{SEED}",
                "group": "timing_primary", "seed": SEED, "subset": SUBSET,
                "gamma1": G, "lambda1": L, "delta": D, "epsilon": E,
                "init_rescale": 0.01, "lambda2": 0.01,
            })
    out = HERE / "manifests" / "timing_primary.csv"
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS)
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
