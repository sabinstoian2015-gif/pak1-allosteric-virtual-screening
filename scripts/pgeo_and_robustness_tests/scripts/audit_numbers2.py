"""Audit part 2: Pgbsa subset, MM-GBSA residual sign, Table 2 and Table 3 cell by cell, PDB codes, halogens.  Read-only."""
import os, re, csv
import numpy as np, pandas as pd
from scipy import stats
from lxml import etree
from rdkit import Chem

B = "<PROJECT_ROOT>/"
V3 = B + "job4alternate ranking consensus V3 mmgbsa/"
d = pd.read_csv(V3 + "ranking_consensus.csv", low_memory=False)
g = pd.read_csv(V3 + "mmgbsa/gbsa_per_pose.csv")
SP = os.path.join(os.environ.get('SCRATCH_DIR','scratch'),'')
W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"; q = lambda t: "{%s}%s" % (W, t)
out = []
def chk(label, claimed, found, ok=None):
    ok = (str(claimed) == str(found)) if ok is None else ok
    out.append(ok); print(("PASS " if ok else "FAIL ") + "%-58s claimed %-24s found %s" % (label, claimed, found))

print("=== Pgbsa over the 1,000 scored Tier-1 compounds (P093, P136)")
gs = d[d.gbsa_status.astype(str) == "scored"]
chk("scored compounds", 1000, len(gs)); chk("Pgbsa min", 0.5031, round(gs.p_gbsa.min(), 4)); chk("Pgbsa median", 0.748, round(gs.p_gbsa.median(), 3))
chk("with >=2 in-pocket receptors", 983, int((gs.gbsa_n_receptors_used >= 2).sum())); chk("assigned the floor 0.5031", 17, int((gs.gbsa_n_receptors_used < 2).sum()))
chk("all 17 at exactly the floor", True, bool(np.allclose(gs[gs.gbsa_n_receptors_used < 2].p_gbsa, gs.p_gbsa.min())))

print("=== MM-GBSA residual vs heavy atoms in the 'higher = more favourable' orientation (-z)")
el = g[(g.eligible == "Yes") & (g.cohort.astype(str).str.startswith("A"))]
res = {rc: stats.spearmanr(-sub.z, sub.n_heavy_atoms)[0] for rc, sub in el.groupby("receptor")}
print("   rho(-z, HA):", {k: round(float(v), 3) for k, v in res.items()})
chk("residual rho on 4zloA", 0.01, round(res["4zloA"], 2)); chk("residual |rho| max rounds to 0.03", 0.03, round(max(abs(v) for v in res.values()), 2))

print("=== Table 3 cell by cell (v5 docx vs ranking_consensus.csv)")
doc = etree.parse(SP + "v6_in/v5/word/document.xml").getroot()
tbls = list(doc.iter(q("tbl"))); t3 = tbls[2]
rows = list(t3.iter(q("tr")))
def cell_txt(tc): return "".join(t.text or "" for t in tc.iter(q("t")))
def cell_fmt(tc):                       # is any run bold AND underlined?
    for r in tc.iter(q("r")):
        rp = r.find(q("rPr"))
        if rp is not None and rp.find(q("b")) is not None and rp.find(q("u")) is not None and "".join(t.text or "" for t in r.findall(q("t"))).strip(): return True
    return False
t15 = d[d.rank_V3 <= 15].sort_values("rank_V3").reset_index(drop=True)
axes = ["p_dock", "p_cont", "p_geo", "p_gbsa"]; axname = {"docking": "p_dock", "contacts": "p_cont", "pose": "p_geo", "mmgbsa": "p_gbsa"}
bad = 0
for i, tr in enumerate(rows[1:]):
    tcs = tr.findall(q("tc")); tx = [cell_txt(c) for c in tcs]
    r = t15.iloc[i]
    rank, lig = int(tx[0]), tx[1]
    ok = [rank == r.rank_V3, lig == r.ligand_id]
    ok += [close(tx[2], r.p_cons_V3, 0.0006) if False else abs(float(tx[2]) - r.p_cons_V3) < 0.0006]
    ok += [abs(float(tx[3 + k]) - r[a]) < 0.0006 for k, a in enumerate(axes)]
    v = re.match(r"(-?[\d.]+)\s*\((\w+)\)", tx[7].replace("−", "-").strip())
    ok += [abs(float(v.group(1)) - r.best_raw_vina) < 0.006, v.group(2) == r.best_raw_vina_receptor]
    dg = float(re.match(r"-?[\d.]+", tx[8].replace("−", "-").strip()).group(0))
    ref_dg = r.gbsa_dG_mean4
    if lig == "K978-0113":                       # table shows the in-pocket mean (-31.93)
        pk = [r["gbsa_dG_" + rc] for rc in ("4zloA", "4zjiA", "4zjiD", "4zjjA") if str(r["gbsa_pocket_" + rc]) == "Yes"]
        ref_dg = float(np.mean(pk))
    ok += [abs(dg - ref_dg) < 0.006]
    ok += [abs(float(tx[9]) - r.plip_contacts_mean8) < 0.006]
    mwlp = re.match(r"([\d.]+)\s*/\s*([\d.]+)", tx[10]); ok += [abs(float(mwlp.group(1)) - r.mw) < 0.06, abs(float(mwlp.group(2)) - r.logP) < 0.006]
    lim = [a for k, a in enumerate(axes) if cell_fmt(tcs[3 + k])]
    exp_lim = axname[r.weakest_axis_V3]
    ok += [lim == [exp_lim] or (len(lim) >= 1 and exp_lim in lim)]
    if not all(ok):
        bad += 1; print("   ROW", rank, lig, "mismatch flags", ok, "| bold-underlined:", lim, "expected", exp_lim, "| cells:", tx)
chk("Table 3: 15 rows x 11 columns + limiting-axis formatting", "0 mismatching rows", "%d mismatching rows" % bad)

print("=== Table 2 vs crossdock_log.txt")
t2 = tbls[1]
rr = [[cell_txt(c) for c in tr.findall(q("tc"))] for tr in t2.iter(q("tr"))]
log = open(B + "PAK1_JOB4_RESULTS_FINAL/instance_backup2/crossdock_log.txt").read().split("TOP-RANKED POSE RMSD")[1].splitlines()
ln = [l for l in log if l.startswith(("4PV", "4OQ chain", "4OR"))][:4]
bad2 = 0
for row, l in zip(rr[1:], ln):
    vals = re.findall(r"(\d+\.\d+)\*?\s+\(\s*\d+\.\d+\)", l)
    if [f"{float(v):.2f}" for v in vals] != row[1:]: bad2 += 1; print("   mismatch", row, vals)
chk("Table 2 RMSD matrix", "16 of 16 equal", "%d of 16 equal" % (16 - 4 * bad2))
print("   rows:", rr)

print("=== PDB ligand codes and chains (P002)")
ref = B + "PAK1_JOB4_RESULTS_FINAL/instance_backup2/ref/"
for f, ch, code in (("4ZLO.pdb", "A", "4PV"), ("4ZJI.pdb", "B", "4OQ"), ("4ZJI.pdb", "D", "4OQ"), ("4ZJJ.pdb", "A", "4OR")):
    n = len({l[22:26] for l in open(ref + f) if l.startswith("HETATM") and l[17:20] == code and l[21] == ch})
    chk("%s chain %s holds %s" % (f, ch, code), ">0", n, n > 0)

print("=== halogenated aromatic rings in the top 15 (P322: 9 of 15)")
cnt = 0
patt = Chem.MolFromSmarts("[F,Cl,Br,I;X1]-[c]")
names = []
for _, r in t15.iterrows():
    m = Chem.MolFromSmiles(r.smiles_docked_state)
    if m.HasSubstructMatch(patt): cnt += 1; names.append(r.ligand_id)
chk("compounds with an aryl halogen", 9, cnt); print("   ", names)
print("\nSUMMARY: %d checks, %d FAIL" % (len(out), len([o for o in out if not o])))
