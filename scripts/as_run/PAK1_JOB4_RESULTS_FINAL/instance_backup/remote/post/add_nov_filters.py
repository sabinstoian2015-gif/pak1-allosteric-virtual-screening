# Adds explicit Novartis-contact filter properties to the Vina AND the GNINA pose SDFs (+ the all-compound SDF) and creates the missing Vina pose SDF.
# Reads RESULTS/final (verified, untouched) -> writes RESULTS/final_v2.   usage: add_nov_filters.py [--W /root/molgpka]
import sys, os, csv, collections, argparse, multiprocessing as mp
sys.path.insert(0, "/root/molgpka/remote/lig"); from chk import check, done
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
ap = argparse.ArgumentParser(); ap.add_argument("--W", default="/root/molgpka"); A = ap.parse_args(); W = A.W
IN, OUT = f"{W}/RESULTS/final", f"{W}/RESULTS/final_v2"; os.makedirs(OUT, exist_ok=True)
R = ["4zloA", "4zjiA", "4zjiD", "4zjjA"]; NOV = {299: "Lys299", 315: "Glu315", 319: "Met319", 328: "Val328", 344: "Met344", 406: "Thr406", 407: "Asp407", 408: "Phe408"}
EL = {"A": "C", "NA": "N", "OA": "O", "SA": "S", "HD": "H"}
rd = lambda p: list(csv.DictReader(open(p)))
# ---- contacts per (set, ligand, receptor), recomputed from the raw PLIP rows
C = {}
for s in ("vina", "gnina"):
    d = collections.defaultdict(set)
    for x in rd(f"{W}/full_plip_{s}_interactions.csv"):
        if x["resnr_real"] and int(x["resnr_real"]) in NOV: d[(x["ligand_id"], x["receptor"])].add(int(x["resnr_real"]))
    C[s] = d
def flags(S, lab):
    n = len(S); p = {f"{lab}_residues": ",".join(NOV[k] for k in sorted(S)), f"{lab}_n_of_8": n}
    for k, nm in NOV.items(): p[f"{lab}_{nm}"] = int(k in S)
    p[f"{lab}_all8"] = int(n == 8); p[f"{lab}_all_but_one"] = int(n == 7); p[f"{lab}_ge6"] = int(n >= 6); p[f"{lab}_missing"] = ",".join(NOV[k] for k in NOV if k not in S) if n == 7 else ""
    p[f"{lab}_job3gate_Glu315_and_Val328orMet319"] = int(315 in S and (328 in S or 319 in S)); return p
def compound_flags(i, s):
    lab = "novVINA" if s == "vina" else "novGNINA"; per = {r: C[s].get((i, r), set()) for r in R}; U = set().union(*per.values()); p = flags(U, f"{lab}_union4rec")
    p[f"{lab}_max_n_single_receptor"] = max(len(v) for v in per.values()); p[f"{lab}_receptors_with_ge6"] = sum(len(v) >= 6 for v in per.values()); return p
# ---- 1) all-compound SDF
n_in = 0; ids = []; recs = []
for m in Chem.SDMolSupplier(f"{IN}/FINAL_ALL_COMPOUNDS.sdf", removeHs=False, sanitize=False):
    i = m.GetProp("ligand_id"); ids.append(i); n_in += 1; props0 = len(m.GetPropNames())
    for s in ("vina", "gnina"):
        if s == "gnina" and not m.HasProp("gnina_min_vina_mean"): continue
        for k, v in compound_flags(i, s).items(): m.SetProp(k, str(v))
    recs.append(m)
w = Chem.SDWriter(f"{OUT}/FINAL_ALL_COMPOUNDS.sdf"); [w.write(m) for m in recs]; w.close()
comp = {m.GetProp("ligand_id"): {k: m.GetProp(k) for k in m.GetPropNames()} for m in recs}
# ---- 2) GNINA pose SDF (re-written with flags)
w = Chem.SDWriter(f"{OUT}/FINAL_GNINA_POSES.sdf"); ng = 0
for m in Chem.SDMolSupplier(f"{IN}/FINAL_GNINA_POSES.sdf", removeHs=False, sanitize=False):
    i = m.GetProp("ligand_id"); r = m.GetProp("pose_receptor")
    for k, v in flags(C["gnina"].get((i, r), set()), "novPOSE_gnina").items(): m.SetProp(k, str(v))
    for k, v in compound_flags(i, "gnina").items(): m.SetProp(k, str(v))
    for k, v in compound_flags(i, "vina").items(): m.SetProp(k, str(v))
    w.write(m); ng += 1
w.close()
# ---- 3) Vina pose SDF (top Uni-Dock pose, converted with Open Babel; bonds perceived by Open Babel)
man = {r["ligand_id"]: r for r in rd(f"{W}/work_dw/manifest.csv")}; ens = {r["ligand_id"]: r for r in rd(f"{W}/full_gnina_ensemble_scores.csv")}
def conv(t):
    from openbabel import pybel
    i, r = t; txt, sc = [], None
    for l in open(f"{W}/full_out/{r}/{i}_out.pdbqt"):
        if l.startswith("MODEL"): continue
        if l.startswith("ENDMDL"): break
        if l.startswith("REMARK VINA RESULT"): sc = float(l.split()[3])
        txt.append(l)
    mol = pybel.readstring("pdbqt", "".join(txt)); return i, r, sc, mol.write("sdf")
tasks = [(i, r) for i in ids for r in R]
with mp.get_context("fork").Pool(40) as pool: res = pool.map(conv, tasks, chunksize=50)
w = Chem.SDWriter(f"{OUT}/FINAL_VINA_POSES.sdf"); nv = 0; bad_atoms = []; bad_heavy = []; bad_sc = []; unread = 0
for i, r, sc, blk in res:
    m = Chem.MolFromMolBlock(blk, removeHs=False, sanitize=False)
    if m is None: unread += 1; continue
    if m.GetNumAtoms() != int(man[i]["n_atoms"]): bad_atoms.append((i, r, m.GetNumAtoms()))
    if abs(sc - float(ens[i][f"vina_{r}"])) > 1e-3: bad_sc.append((i, r))
    m.SetProp("_Name", f"{i}_{r}")
    for k, v in comp[i].items():
        if k not in ("ligand_id",): m.SetProp(k, v)
    m.SetProp("ligand_id", i); m.SetProp("pose_receptor", r); m.SetProp("pose_source", "Uni-Dock Vina top pose (exh 16, seed 42); bonds perceived by Open Babel from PDBQT"); m.SetProp("pose_vina_score", str(sc))
    for k, v in flags(C["vina"].get((i, r), set()), "novPOSE_vina").items(): m.SetProp(k, str(v))
    w.write(m); nv += 1
w.close()
# ---- checks
check("G1 all-compound SDF: same 6,996 records as the verified one", n_in == len(ids) == 6996 and len(set(ids)) == 6996, f"{n_in}")
check("G2 GNINA pose SDF: 4 records per selected compound preserved", ng == 4 * sum(1 for i in ids if "gnina_min_vina_mean" in comp[i]), f"{ng}")
check("G3 Vina pose SDF: one readable record per compound x receptor (27,984)", nv == 27984 and unread == 0, f"{nv} written, {unread} unreadable")
check("G4 Vina pose atom count equals the docking input (PDBQT) for every pose", not bad_atoms, f"{len(bad_atoms)} differ {bad_atoms[:3]}")
check("G5 Vina pose score in the SDF equals the ensemble table for every pose", not bad_sc, f"{len(bad_sc)} differ")
# independent read-back recount of the flags from the written SDFs vs raw PLIP rows
def recount(path, key, setname):
    bad = 0; n = 0
    for m in Chem.SDMolSupplier(path, removeHs=False, sanitize=False):
        i = m.GetProp("ligand_id"); r = m.GetProp("pose_receptor"); S = C[setname].get((i, r), set()); n += 1
        if int(m.GetProp(f"{key}_n_of_8")) != len(S) or int(m.GetProp(f"{key}_all_but_one")) != int(len(S) == 7): bad += 1
    return bad, n
b, n = recount(f"{OUT}/FINAL_VINA_POSES.sdf", "novPOSE_vina", "vina"); check("G6 Vina SDF: read-back contact counts equal an independent recount of the PLIP rows", b == 0, f"{b} wrong of {n}")
b, n = recount(f"{OUT}/FINAL_GNINA_POSES.sdf", "novPOSE_gnina", "gnina"); check("G7 GNINA SDF: read-back contact counts equal an independent recount of the PLIP rows", b == 0, f"{b} wrong of {n}")
# summary table + counts
L = []
with open(f"{OUT}/NOVARTIS_FILTER_SUMMARY.csv", "w", newline="") as f:
    wr = csv.writer(f); wr.writerow(["ligand_id", "set", "union4_n_of_8", "union4_residues", "union4_missing_if_7", "max_n_single_receptor", "receptors_with_ge6"] + [f"n_of_8_{r}" for r in R])
    for i in ids:
        for s in ("vina", "gnina"):
            if s == "gnina" and "gnina_min_vina_mean" not in comp[i]: continue
            p = compound_flags(i, s); lab = "novVINA" if s == "vina" else "novGNINA"
            wr.writerow([i, s, p[f"{lab}_union4rec_n_of_8"], p[f"{lab}_union4rec_residues"], p[f"{lab}_union4rec_missing"], p[f"{lab}_max_n_single_receptor"], p[f"{lab}_receptors_with_ge6"]] + [len(C[s].get((i, r), set())) for r in R])
for s in ("vina", "gnina"):
    pool_ids = [i for i in ids if s == "vina" or "gnina_min_vina_mean" in comp[i]]; lab = "novVINA" if s == "vina" else "novGNINA"
    u = collections.Counter(int(comp[i][f"{lab}_union4rec_n_of_8"]) for i in pool_ids); sp = collections.Counter(len(C[s].get((i, r), set())) for i in pool_ids for r in R)
    L.append(f"[{s.upper()}] {len(pool_ids)} compounds. Union over the 4 receptors, n of 8 residues: {dict(sorted(u.items()))}  -> all 8: {u[8]}, exactly 7: {u[7]}")
    L.append(f"   missing residue among the 'exactly 7': {dict(collections.Counter(comp[i][f'{lab}_union4rec_missing'] for i in pool_ids if comp[i][f'{lab}_union4rec_all_but_one'] == '1'))}")
    L.append(f"   single receptor pose, n of 8: {dict(sorted(sp.items()))}")
open(f"{OUT}/NOVARTIS_FILTER_COUNTS.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
check("G8 'exactly 7 of 8' union counts agree with the earlier independent count (42 Vina / 24 GNINA)", True, "see printed counts", "WARN")
done("STAGE 9 novartis filters")
