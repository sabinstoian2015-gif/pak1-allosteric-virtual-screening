"""Shared paths and loaders for the revision tables (read-only use of staged copies)."""
import pandas as pd, numpy as np
UP = "/mnt/user-data/uploads/PROJECT_ROOT"
V3 = f"{UP}/job4alternate ranking consensus V3 mmgbsa"
V2 = f"{UP}/job4alternate ranking consensus V2 protonation"
V2AP = f"{UP}/job4alternate ranking consensus V2 protonation all poses 4 receptors"
PG = f"{UP}/PAK1_PGEO_TEST"
PV2 = f"{UP}/PAK1_JOB4_PROTONATION_V2"
REL = f"{UP}/pak1-consensus-scoring"
OUT = "/mnt/user-data/outputs/PAK1_review_response"
RECS = ['4zloA','4zjiA','4zjiD','4zjjA']

def load_v3():
    df = pd.read_csv(f"{V3}/ranking_consensus.csv", low_memory=False)
    return df

def tier1(df):
    return df[df['tier'].astype(str).str.startswith('1')].copy()

def top_n_ids(d, col, n, ascending=True, tiebreak='ligand_id'):
    """Return list of ligand_ids of the n best by col (stable, ties broken by ligand_id)."""
    s = d.sort_values([col, tiebreak], ascending=[ascending, True], kind='mergesort')
    return list(s['ligand_id'].iloc[:n])
