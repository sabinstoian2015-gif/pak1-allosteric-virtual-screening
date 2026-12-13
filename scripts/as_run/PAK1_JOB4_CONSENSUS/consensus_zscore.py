#!/usr/bin/env python3
"""Consensus Z-score ranking of Job 4 docking results (Vina + GNINA).

Inputs are read-only. Output is a NEW file; the script refuses to overwrite one.

  Vina  : per-receptor Vina top-pose scores, mean over the 4 receptors
          (FINAL_properties.csv: vina_4zloA, vina_4zjiA, vina_4zjiD, vina_4zjjA)
  GNINA : minimised Vina affinity (min_affinity) per ligand x receptor, mean over
          the same 4 receptors (gnina_results.csv)

Both scores are kcal/mol, more negative = better, so consensus = mean of the two
Z-scores and the lowest value is the best hit.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd
from scipy import stats

RECEPTORS = ["4zloA", "4zjiA", "4zjiD", "4zjjA"]
BASE = Path("<PROJECT_ROOT>/PAK1_JOB4_RESULTS_FINAL")


def warn(msg):
    print(f"WARNING: {msg}", file=sys.stderr)


def preview(ids, n=8):
    ids = sorted(ids)
    return ", ".join(ids[:n]) + (f", ... (+{len(ids) - n} more)" if len(ids) > n else "")


def load_vina(path):
    cols = [f"vina_{r}" for r in RECEPTORS]
    df = pd.read_csv(path, usecols=["ligand_id"] + cols)
    if df.ligand_id.duplicated().any():
        raise SystemExit(f"FATAL: duplicate ligand_id in {path}")
    for c in cols:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    bad = df[df[cols].isna().any(axis=1)]
    if len(bad):
        warn(f"Vina: {len(bad)} ligands with a missing receptor score dropped: {preview(bad.ligand_id)}")
        df = df.drop(bad.index)
    out = pd.DataFrame({"ligand_id": df.ligand_id, "vina_mean": df[cols].mean(axis=1)})
    return out.set_index("ligand_id")


def load_gnina(path):
    df = pd.read_csv(path, usecols=["ligand_id", "receptor", "status", "min_affinity"])
    notok = df[df.status != "OK"]
    if len(notok):
        warn(f"GNINA: {len(notok)} rows with status != OK dropped")
        df = df[df.status == "OK"]
    df = df.assign(min_affinity=pd.to_numeric(df.min_affinity, errors="coerce"))
    nan_rows = df[df.min_affinity.isna()]
    if len(nan_rows):
        warn(f"GNINA: {len(nan_rows)} rows with missing min_affinity dropped")
        df = df.dropna(subset=["min_affinity"])
    if df.duplicated(["ligand_id", "receptor"]).any():
        raise SystemExit("FATAL: duplicate ligand x receptor rows in GNINA file")
    piv = df.pivot(index="ligand_id", columns="receptor", values="min_affinity")
    missing_cols = [r for r in RECEPTORS if r not in piv.columns]
    if missing_cols:
        raise SystemExit(f"FATAL: GNINA file has no data for receptors {missing_cols}")
    piv = piv[RECEPTORS]
    partial = piv[piv.isna().any(axis=1)]
    if len(partial):
        warn(f"GNINA: {len(partial)} ligands lack a score on >=1 receptor, dropped: {preview(partial.index)}")
        piv = piv.dropna()
    return piv.mean(axis=1).rename("gnina_mean").to_frame()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vina", type=Path, default=BASE / "RESULTS/final/FINAL_properties.csv")
    ap.add_argument("--gnina", type=Path, default=BASE / "instance_backup/full_gnina/gnina_results.csv")
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "consensus_ranked_hits.csv")
    a = ap.parse_args()

    for p in (a.vina, a.gnina):
        if not p.is_file():
            raise SystemExit(f"FATAL: input not found: {p}")
    if a.out.exists():
        raise SystemExit(f"FATAL: {a.out} already exists; refusing to overwrite. Move or delete it yourself.")
    if a.out.resolve() in (a.vina.resolve(), a.gnina.resolve()):
        raise SystemExit("FATAL: output path equals an input path")

    vina, gnina = load_vina(a.vina), load_gnina(a.gnina)
    print(f"Vina ligands: {len(vina)}   GNINA ligands: {len(gnina)}")

    only_v, only_g = vina.index.difference(gnina.index), gnina.index.difference(vina.index)
    if len(only_v):
        warn(f"{len(only_v)} ligands have Vina but no GNINA score, dropped: {preview(only_v)}")
    if len(only_g):
        warn(f"{len(only_g)} ligands have GNINA but no Vina score, dropped: {preview(only_g)}")

    df = vina.join(gnina, how="inner")
    if df.empty:
        raise SystemExit("FATAL: no ligand IDs in common")

    # Z-score per program, population std (ddof=0) so std is exactly 1 afterwards.
    # Computed after the join so both are standardised over the same ligand set.
    df["vina_z"] = stats.zscore(df.vina_mean, ddof=0)
    df["gnina_z"] = stats.zscore(df.gnina_mean, ddof=0)
    df["consensus_z"] = (df.vina_z + df.gnina_z) / 2

    # Verification: each Z column must have mean 0 and std 1.
    for c in ("vina_z", "gnina_z"):
        m, s = df[c].mean(), df[c].std(ddof=0)
        print(f"check {c}: mean = {m:.3e}, std(ddof=0) = {s:.12f}")
        assert abs(m) < 1e-9, f"{c} mean is {m}, expected 0"
        assert abs(s - 1) < 1e-9, f"{c} std is {s}, expected 1"
    assert df[["vina_z", "gnina_z", "consensus_z"]].notna().all().all()

    r = df.vina_mean.corr(df.gnina_mean, method="spearman")
    print(f"Spearman rho between the two score sets: {r:.3f} (high = little independent information)")

    df = df.sort_values("consensus_z").reset_index()
    df.insert(0, "consensus_rank", range(1, len(df) + 1))
    df.to_csv(a.out, index=False, mode="x", float_format="%.5f")
    print(f"Wrote {len(df)} ligands -> {a.out}")
    print(df.head(10).to_string(index=False))


if __name__ == "__main__":
    main()
