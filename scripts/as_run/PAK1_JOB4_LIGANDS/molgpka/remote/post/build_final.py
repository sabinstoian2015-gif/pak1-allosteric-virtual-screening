# Builds the final deliverables from the finished pipeline and checks every step.
#   FINAL_ALL_COMPOUNDS.sdf   one record per compound (6,996), DataWarrior 3D geometry (+ MMFF-H hydrogens), ALL properties
#   FINAL_GNINA_POSES.sdf     one record per (compound, receptor) for the GNINA-selected compounds: GNINA minimised (--minimize --cnn_scoring rescore) pose, same properties + pose-specific ones
#   FINAL_properties.csv      the same properties as a table;  NOVARTIS_CONTACTS_{vina,gnina}.csv  per compound x receptor
#   JOB3_OVERLAP_REPORT.txt   how the old Job 3 top 200 compare with the new one
# usage: build_final.py <outdir> [--W /root/molgpka] [--prefix full]   (paths overridable for the pilot test)
import sys, os, csv, collections, math, argparse
sys.path.insert(0, "/root/molgpka/remote/lig")
from chk import check, done
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--W", default="/root/molgpka"); ap.add_argument("--prefix", default="full"); ap.add_argument("--job3", default="/root/molgpka/job3_ref"); ap.add_argument("--ids", default=None); ap.add_argument("--allow_partial", action="store_true")
A = ap.parse_args(); W, OUT, PF = A.W, A.out, A.prefix; os.makedirs(OUT, exist_ok=True)
R = ["4zloA", "4zjiA", "4zjiD", "4zjjA"]
NOV = {299: "LYS", 315: "GLU", 319: "MET", 328: "VAL", 344: "MET", 406: "THR", 407: "ASP", 408: "PHE"}      # Karpov et al. 2015, real 4ZLO numbering
rd = lambda p: list(csv.DictReader(open(p)))
def fl(x):
    try: return float(x)
    except Exception: return None
# ---------------------------------------------------------------- load
par = {r["ligand_id"]: r for r in rd(f"{W}/work_dw/parents.csv")}; st = {r["ligand_id"]: r for r in rd(f"{W}/work_dw/molgpka_states.csv")}
man = {r["ligand_id"]: r for r in rd(f"{W}/work_dw/manifest.csv")}; fa = {r["ligand_id"]: r for r in rd(f"{W}/work_dw/assay_flags.csv")}
ens = {r["ligand_id"]: r for r in rd(f"{W}/{PF}_gnina_ensemble_scores.csv")}; ids = [l.strip() for l in open(A.ids or f"{W}/work_dw/all_ids.txt") if l.strip()]
gn = collections.defaultdict(dict)
for r in rd(f"{W}/{PF}_gnina/gnina_results.csv"): gn[r["ligand_id"]][r["receptor"]] = r
sel = [l.strip() for l in open(f"{W}/{PF}_gnina_ids.txt") if l.strip()]
if A.allow_partial: sel = [i for i in sel if i in set(ids)]; gn = collections.defaultdict(dict, {i: gn[i] for i in sel if i in gn})   # pilot test only
check("F3a every GNINA-selected compound belongs to the library id list", all(i in set(ids) for i in sel), f"{sum(1 for i in sel if i not in set(ids))} outside")
PL = {}
for s in ("vina", "gnina"):
    PL[s] = collections.defaultdict(lambda: collections.defaultdict(set)); rows = rd(f"{W}/{PF}_plip_{s}_interactions.csv"); PL[s + "_rows"] = rows
    PL[s + "_status"] = {(x["ligand_id"], x["receptor"]): x for x in rd(f"{W}/{PF}_plip_{s}_status.csv")}
    for x in rows:
        if x["resnr_real"]: PL[s][(x["ligand_id"], x["receptor"])][int(x["resnr_real"])].add((x["interaction_type"], x["resname"]))
# ---------------------------------------------------------------- checks on inputs
check("F1 every library id present in parents / states / manifest / assay flags / Vina ensemble table", all(i in par and i in st and i in man and i in fa and i in ens for i in ids), f"{len(ids)} ids")
check("F2 no duplicate ids in the id list", len(set(ids)) == len(ids), f"{len(ids)} ids")
check("F3 GNINA-selected ids are a subset of the library and each has 4 receptors", all(i in gn and set(gn[i]) == set(R) for i in sel), f"{len(sel)} selected")
check("F4 GNINA results exist ONLY for selected ids (no stray rows)", set(gn) == set(sel), f"{len(gn)} vs {len(sel)}")
bad = [(x["ligand_id"], r) for i in sel for r, x in gn[i].items() if x["status"] != "OK" or fl(x.get("min_affinity")) is None or fl(x.get("so_cnn_score")) is None]
check("F5 every selected GNINA pair has status OK and numeric rescore + minimize values", not bad, f"{len(bad)} bad pairs {bad[:3]}")
wrong = collections.Counter(); seen = 0
for s in ("vina", "gnina"):
    for x in PL[s + "_rows"]:
        n = int(x["resnr_real"]) if x["resnr_real"] else None
        if n in NOV: seen += 1; wrong[(s, n, x["resname"])] += 0 if x["resname"] == NOV[n] else 1
check("F6 residue names at the 8 Novartis positions match the expected residue in every PLIP row (offset check)", sum(wrong.values()) == 0, f"{seen} rows checked; mismatches {[(k, v) for k, v in wrong.items() if v]}")
miss_v = [(i, r) for i in ids for r in R if (i, r) not in PL["vina_status"]]; miss_g = [(i, r) for i in sel for r in R if (i, r) not in PL["gnina_status"]]
check("F6a PLIP (Vina poses) analysed every library compound x receptor", not miss_v, f"{len(miss_v)} missing {miss_v[:3]}")
check("F6b PLIP (GNINA poses) analysed every selected compound x receptor", not miss_g, f"{len(miss_g)} missing {miss_g[:3]}")
if miss_v or miss_g: done("STAGE 8 final build (inputs incomplete)")
# ---------------------------------------------------------------- Novartis contacts
def nov(s, i, r):
    d = PL[s].get((i, r), {}); c = sorted(n for n in NOV if n in d); return c
def gate(c): return int(315 in c and (328 in c or 319 in c))
for s in ("vina", "gnina"):
    keys = sorted(k for k in PL[s + "_status"])
    with open(f"{OUT}/NOVARTIS_CONTACTS_{s}.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["ligand_id", "receptor", "pose_source", "n_plip_interactions", "novartis_residues_contacted", "n_novartis_residues", "job3_gate_Glu315_and_Val328_or_Met319"] + [f"{NOV[n].title()}{n}" for n in NOV])
        for (i, r) in keys:
            c = nov(s, i, r); w.writerow([i, r, s, PL[s + "_status"][(i, r)]["n_interactions"], ",".join(map(str, c)), len(c), gate(c)] + [int(n in c) for n in NOV])
# independent recount: rows in the CSV vs sets
for s in ("vina", "gnina"):
    tab = rd(f"{OUT}/NOVARTIS_CONTACTS_{s}.csv"); direct = collections.defaultdict(set)
    for x in PL[s + "_rows"]:
        if x["resnr_real"] and int(x["resnr_real"]) in NOV: direct[(x["ligand_id"], x["receptor"])].add(int(x["resnr_real"]))
    ok = all(int(t["n_novartis_residues"]) == len(direct.get((t["ligand_id"], t["receptor"]), ())) for t in tab)
    check(f"F7 [{s}] Novartis contact counts agree with an independent recount from the raw PLIP rows", ok, f"{len(tab)} complexes")
# ---------------------------------------------------------------- properties per compound
def sg(x, k, nd=3): v = fl(x.get(k)) if x else None; return None if v is None else round(v, nd)
P = {}
for i in ids:
    p = collections.OrderedDict(); s_ = st[i]
    p["ligand_id"] = i; p["parent_neutral_smiles"] = par[i]["parent_neutral_smiles"]; p["final_smiles_protonation_state"] = s_["final_smiles"]; p["net_charge"] = s_["net_charge"]; p["n_borderline_pKa_sites"] = s_["n_borderline"]
    p["mw_parent"] = par[i]["mw"]; p["undefined_stereocentres"] = par[i]["n_stereo_unassigned"]
    for r in R: p[f"vina_{r}"] = ens[i][f"vina_{r}"]
    p["vina_mean_4receptors"] = ens[i]["vina_mean"]; p["rank_vina_mean"] = ens[i]["rank"]; p["selected_for_gnina"] = ens[i]["selected"]
    g = gn.get(i)
    if g:
        for r in R:
            x = g[r]
            for k, nm in (("so_vina", "gnina_rescore_vina"), ("so_cnn_score", "gnina_rescore_cnnscore"), ("so_cnn_affinity", "gnina_rescore_cnnaffinity"), ("min_affinity", "gnina_min_vina"), ("min_rmsd", "gnina_min_rmsd"), ("min_cnn_score", "gnina_min_cnnscore"), ("min_cnn_affinity", "gnina_min_cnnaffinity")):
                p[f"{nm}_{r}"] = sg(x, k)
        p["gnina_min_vina_mean"] = round(sum(fl(g[r]["min_affinity"]) for r in R) / 4, 3); p["gnina_min_cnnscore_mean"] = round(sum(fl(g[r]["min_cnn_score"]) for r in R) / 4, 4)
        p["gnina_min_cnnaffinity_mean"] = round(sum(fl(g[r]["min_cnn_affinity"]) for r in R) / 4, 3)
    for s, lab in (("vina", "plipVINA"), ("gnina", "plipGNINA")):
        if s == "gnina" and not g: continue
        per = {r: nov(s, i, r) for r in R}
        for r in R: p[f"{lab}_novartis_res_{r}"] = ",".join(map(str, per[r])); p[f"{lab}_n_interactions_{r}"] = PL[s + "_status"][(i, r)]["n_interactions"]
        for n in NOV: p[f"{lab}_{NOV[n].title()}{n}_nreceptors"] = sum(n in per[r] for r in R)
        p[f"{lab}_job3gate_nreceptors"] = sum(gate(per[r]) for r in R); p[f"{lab}_job3gate_pass_any"] = int(p[f"{lab}_job3gate_nreceptors"] >= 1); p[f"{lab}_job3gate_pass_ge2"] = int(p[f"{lab}_job3gate_nreceptors"] >= 2)
        p[f"{lab}_mean_n_novartis_res"] = round(sum(len(per[r]) for r in R) / 4, 2)
    f_ = fa[i]
    for k in ("adpglo_verdict", "adpglo_risk_score", "flag_categories", "pains", "brenk", "michael_acceptor", "coumarin", "luciferase_chemotype", "redox_cycler", "chelator", "thiol_reactive", "reactive", "dye_like", "aggregator_risk", "large_fused_aromatic_ge4", "logP"): p[f"assay_{k}"] = f_[k]
    p["run_settings"] = "UniDock1.1.0 vina exh16 nm9 seed42; GNINA1.3.3 seed42 score_only+minimize cnn_scoring=rescore; PLIP3.0.1; DataWarrior 3D coords kept"
    P[i] = p
# ---------------------------------------------------------------- SDF 1: all compounds
sup = Chem.SDMolSupplier(f"{W}/work_dw/ligands_3d.sdf", removeHs=False, sanitize=False); wr = Chem.SDWriter(f"{OUT}/FINAL_ALL_COMPOUNDS.sdf"); n1 = 0; seen_ids = []
for m in sup:
    if m is None: continue
    i = m.GetProp("ligand_id")
    if i not in P: continue
    seen_ids.append(i)
    for k, v in P[i].items():
        if v is not None: m.SetProp(k, str(v))
    wr.write(m); n1 += 1
wr.close()
check("F8 FINAL_ALL_COMPOUNDS.sdf has exactly one record per library compound, same ids", sorted(seen_ids) == sorted(ids), f"{n1} records, {len(set(seen_ids))} unique")
chk_m = {m.GetProp("ligand_id"): m for m in Chem.SDMolSupplier(f"{OUT}/FINAL_ALL_COMPOUNDS.sdf", removeHs=False, sanitize=False) if m}
miss = [i for i in ids if any(not chk_m[i].HasProp(k) for k in ("vina_mean_4receptors", "assay_adpglo_verdict", "rank_vina_mean"))]
check("F9 every record carries Vina + assay-flag properties (read back from the written file)", not miss, f"{len(miss)} records missing")
g_ok = all((chk_m[i].HasProp("gnina_min_vina_mean") == (i in gn)) for i in ids)
check("F10 GNINA properties present exactly for the GNINA-selected compounds (never filled with Vina values or zeros)", g_ok, f"{sum(1 for i in ids if chk_m[i].HasProp('gnina_min_vina_mean'))} with GNINA")
hv = [i for i in ids if sum(1 for a in chk_m[i].GetAtoms() if a.GetAtomicNum() > 1) != int(par[i]["parent_n_heavy"])]
check("F11 heavy-atom count of every record equals the library parent (DataWarrior geometry intact)", not hv, f"{len(hv)} differ {hv[:3]}")
# ---------------------------------------------------------------- SDF 2: GNINA poses
w2 = Chem.SDWriter(f"{OUT}/FINAL_GNINA_POSES.sdf"); n2 = 0; bad_atoms = []; bad_aff = []
for i in sel:
    for r in R:
        m = Chem.MolFromMolFile(f"{W}/{PF}_gnina/min/{r}/{i}.sdf", removeHs=False, sanitize=False)
        if m is None: bad_atoms.append((i, r, "unreadable")); continue
        if m.GetNumAtoms() != int(man[i]["n_atoms"]): bad_atoms.append((i, r, m.GetNumAtoms()))
        if m.HasProp("minimizedAffinity") and abs(float(m.GetProp("minimizedAffinity")) - fl(gn[i][r]["min_affinity"])) > 1e-3: bad_aff.append((i, r))
        for k, v in P[i].items():
            if v is not None: m.SetProp(k, str(v))
        m.SetProp("_Name", f"{i}_{r}"); m.SetProp("pose_receptor", r); m.SetProp("pose_source", "GNINA --minimize --cnn_scoring rescore (Vina top pose as start)")
        c = nov("gnina", i, r); m.SetProp("pose_novartis_residues_plipGNINA", ",".join(map(str, c))); m.SetProp("pose_job3gate_plipGNINA", str(gate(c)))
        c = nov("vina", i, r); m.SetProp("pose_novartis_residues_plipVINA_of_start_pose", ",".join(map(str, c)))
        for k in ("min_affinity", "min_rmsd", "min_cnn_score", "min_cnn_affinity", "so_vina", "so_cnn_score", "so_cnn_affinity"): m.SetProp("pose_" + k, str(gn[i][r][k]))
        w2.write(m); n2 += 1
w2.close()
check("F12 GNINA pose SDF has 4 records per selected compound", n2 == 4 * len(sel), f"{n2} records for {len(sel)} compounds")
check("F13 every pose has the atom count of its docking input (pdbqt) and a readable structure", not bad_atoms, f"{len(bad_atoms)} problems {bad_atoms[:3]}")
check("F14 pose-embedded minimizedAffinity equals the GNINA results table", not bad_aff, f"{len(bad_aff)} differ")
# ---------------------------------------------------------------- table
cols = list(dict.fromkeys(k for i in ids for k in P[i])); wc = csv.DictWriter(open(f"{OUT}/FINAL_properties.csv", "w", newline=""), fieldnames=cols, restval=""); wc.writeheader(); [wc.writerow({k: ("" if v is None else v) for k, v in P[i].items()}) for i in ids]
# ---------------------------------------------------------------- Job 3 overlap
L = []; pr = lambda *a: L.append(" ".join(str(x) for x in a))
new_v = [i for i in sorted(ids, key=lambda i: (float(ens[i]["vina_mean"]), i))][:200]
new_g = sorted(sel, key=lambda i: (P[i]["gnina_min_vina_mean"], i))[:200]
new_c = sorted(sel, key=lambda i: (-P[i]["gnina_min_cnnscore_mean"], i))[:200]
old = {}
rows = rd(f"{A.job3}/JOB3D_ensemble_selection.csv"); old["A_Job3_raw_ensemble_Vina_top200"] = [r["ligand_id"] for r in sorted(rows, key=lambda r: int(r["ensemble_rank"]))[:200]]; old_ids_all = {r["ligand_id"]: r for r in rows}
rows = rd(f"{A.job3}/TOP300_SHORTLIST.csv"); old["B_Job3_TOP300_shortlist_ranks_1-200"] = [r["ligand_id"] for r in sorted(rows, key=lambda r: int(r["rank"]))[:200]]
old["C_Job3_FINAL_200_CANDIDATES_(ten-team analysis)"] = [r["ligand_id"] for r in rd(f"{A.job3}/FINAL_200_CANDIDATES.csv")]
pr("JOB 3 vs JOB 4 - HOW MUCH OF THE OLD TOP 200 SURVIVES THE CORRECTED PIPELINE"); pr("=" * 100)
pr(f"New library: {len(ids)} compounds (Job 3 library: {len(old_ids_all)}).  Old ids absent from the new library: {sum(1 for i in old_ids_all if i not in ens)}")
pr("New top-200 definitions: (V) 200 best ensemble-mean Vina score (4 receptors) - same criterion as Job 3's raw ranking; (G) 200 best mean GNINA minimised Vina score; (C) 200 best mean GNINA CNN score (both among the GNINA-selected top 50%)\n")
res = {}
for ol, ll in old.items():
    absent = [i for i in ll if i not in ens]
    for nl, nn in (("V", new_v), ("G", new_g), ("C", new_c)):
        ov = sorted(set(ll) & set(nn)); res[(ol, nl)] = ov
        pr(f"{ol:55s} vs new-{nl}: {len(ov):3d} / 200 in both lists ({len(ov)/2:.1f}%)" + (f"   [{len(absent)} old ids not in new library]" if absent and nl == 'V' else ""))
    pr("")
common = [i for i in old_ids_all if i in ens]
def rank(v):
    o = sorted(range(len(v)), key=lambda k: v[k]); r = [0.0] * len(v); k = 0
    while k < len(o):
        j = k
        while j + 1 < len(o) and v[o[j + 1]] == v[o[k]]: j += 1
        for t in range(k, j + 1): r[o[t]] = (k + j) / 2 + 1
        k = j + 1
    return r
a = rank([float(old_ids_all[i]["average_vina_score"]) for i in common]); b = rank([float(ens[i]["vina_mean"]) for i in common]); ma, mb = sum(a) / len(a), sum(b) / len(b)
rho = sum((x - ma) * (y - mb) for x, y in zip(a, b)) / math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
pr(f"Spearman rank correlation of ensemble-mean Vina, old vs new, over the {len(common)} shared compounds: rho = {rho:.3f}")
top_old = old["A_Job3_raw_ensemble_Vina_top200"]; rn = {i: k + 1 for k, i in enumerate(sorted(ids, key=lambda i: (float(ens[i]["vina_mean"]), i)))}
rk = sorted(rn[i] for i in top_old if i in rn)
if not rk: pr("None of the old top-200 compounds are in the id list used for this run.")
else: pr(f"Where the 200 old top-Vina compounds land in the new Vina ranking: median new rank {rk[len(rk)//2]}, best {rk[0]}, worst {rk[-1]}; inside new top 200: {sum(1 for x in rk if x<=200)}, top 500: {sum(1 for x in rk if x<=500)}, top 1000: {sum(1 for x in rk if x<=1000)}")
pr("\nNEW top-200 (V) quality control:")
pr(f"  ADP-Glo verdict: {dict(collections.Counter(fa[i]['adpglo_verdict'] for i in new_v))}")
pr(f"  PAINS {sum(1 for i in new_v if fa[i]['pains'])}, Michael acceptor {sum(1 for i in new_v if fa[i]['michael_acceptor'])}, coumarin/chromone {sum(1 for i in new_v if fa[i]['coumarin'])}, luciferase chemotype {sum(1 for i in new_v if fa[i]['luciferase_chemotype'])}, Brenk {sum(1 for i in new_v if fa[i]['brenk'])}")
for s, lab in (("vina", "plipVINA"), ("gnina", "plipGNINA")):
    pool = [i for i in new_v if (i in gn or s == "vina")]
    pr(f"  Job-3 gate (Glu315 + Val328/Met319) in >=1 receptor, {s} poses: {sum(P[i][f'{lab}_job3gate_pass_any'] for i in pool)} of {len(pool)};  in >=2 receptors: {sum(P[i][f'{lab}_job3gate_pass_ge2'] for i in pool)}")
open(f"{OUT}/JOB3_OVERLAP_REPORT.txt", "w").write("\n".join(L) + "\n")
for ol in old:
    for nl, nn in (("V", new_v), ("G", new_g), ("C", new_c)):
        with open(f"{OUT}/overlap_{ol.split('_')[0]}_vs_new{nl}.txt", "w") as f: f.write("\n".join(res[(ol, nl)]) + "\n")
with open(f"{OUT}/NEW_TOP200_by_vina_mean.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["new_rank", "ligand_id", "vina_mean", "gnina_min_vina_mean", "assay_verdict", "plipVINA_gate_nrec", "plipGNINA_gate_nrec", "in_old_A", "in_old_B", "in_old_C", "smiles"])
    for k, i in enumerate(new_v): w.writerow([k + 1, i, ens[i]["vina_mean"], P[i].get("gnina_min_vina_mean", ""), fa[i]["adpglo_verdict"], P[i]["plipVINA_job3gate_nreceptors"], P[i].get("plipGNINA_job3gate_nreceptors", ""), int(i in old["A_Job3_raw_ensemble_Vina_top200"]), int(i in old["B_Job3_TOP300_shortlist_ranks_1-200"]), int(i in old["C_Job3_FINAL_200_CANDIDATES_(ten-team analysis)"]), P[i]["final_smiles_protonation_state"]])
check("F15 each new top-200 list has exactly 200 distinct compounds; every overlap is a subset of both lists", len(set(new_v)) == min(200, len(ids)) and len(set(new_g)) == min(200, len(sel)) and len(set(new_c)) == min(200, len(sel)) and (A.allow_partial or (len(new_v), len(new_g), len(new_c)) == (200, 200, 200)) and all(set(res[(o, n)]) <= set(old[o]) for o in old for n in "VGC"), "")
print("\n".join(L)); done("STAGE 8 final build")
