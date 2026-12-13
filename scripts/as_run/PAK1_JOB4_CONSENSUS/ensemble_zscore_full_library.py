#!/usr/bin/env python3
"""Ensemble Z-score over the ENTIRE Job 4 Vina library (GNINA not used).

Step 1: Z-score each of the 4 per-chain Vina columns independently.
Step 2: ensemble_zscore = row-wise mean of the 4 Z-scores.
Step 3: sort ascending (lowest / most negative = best).

The input CSV is read only. The output is a NEW file; an existing one is never overwritten.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd
from scipy import stats

BASE = Path("<PROJECT_ROOT>/PAK1_JOB4_RESULTS_FINAL")
CHAINS = ["4zloA", "4zjiA", "4zjiD", "4zjjA"]
VINA_COLS = [f"vina_{c}" for c in CHAINS]
Z_COLS = [f"z_{c}" for c in CHAINS]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vina", type=Path, default=BASE / "RESULTS/final/FINAL_properties.csv")
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "full_library_ensemble_ranked.csv")
    a = ap.parse_args()

    if not a.vina.is_file():
        raise SystemExit(f"FATAL: input not found: {a.vina}")
    if a.out.exists():
        raise SystemExit(f"FATAL: {a.out} already exists; refusing to overwrite. Move or delete it yourself.")
    if a.out.resolve() == a.vina.resolve():
        raise SystemExit("FATAL: output path equals the input path")

    df = pd.read_csv(a.vina, usecols=["ligand_id"] + VINA_COLS)
    n_in = len(df)
    print(f"Compounds in input CSV: {n_in}")
    if df.ligand_id.duplicated().any():
        raise SystemExit("FATAL: duplicate ligand_id values in the input")

    for c in VINA_COLS:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    missing = df[df[VINA_COLS].isna().any(axis=1)]
    if len(missing):
        print(f"WARNING: {len(missing)} compounds missing a Vina score on >=1 chain, dropped: "
              f"{', '.join(missing.ligand_id.head(10))}{' ...' if len(missing) > 10 else ''}", file=sys.stderr)
        df = df.drop(missing.index)

    # Step 1: per-chain Z-score, population std (ddof=0)
    for v, z in zip(VINA_COLS, Z_COLS):
        df[z] = stats.zscore(df[v], ddof=0)

    # Verification: each intermediate Z column has mean 0 and population std 1
    for z in Z_COLS:
        m, s = df[z].mean(), df[z].std(ddof=0)
        print(f"check {z}: mean = {m:.3e}, std(ddof=0) = {s:.12f}")
        assert abs(m) < 1e-9, f"{z} mean is {m}, expected 0"
        assert abs(s - 1) < 1e-9, f"{z} std is {s}, expected 1"

    # Step 2 and 3
    df["ensemble_zscore"] = df[Z_COLS].mean(axis=1)
    assert df.ensemble_zscore.notna().all()
    df = df.sort_values("ensemble_zscore", ascending=True).reset_index(drop=True)
    df.insert(0, "ensemble_rank", range(1, len(df) + 1))

    df.to_csv(a.out, index=False, mode="x", float_format="%.5f")
    print(f"Final number of compounds processed: {len(df)} of {n_in} in the input")
    print(f"Wrote {a.out}")
    print(df.head(10).to_string(index=False))


if __name__ == "__main__":
    main()
