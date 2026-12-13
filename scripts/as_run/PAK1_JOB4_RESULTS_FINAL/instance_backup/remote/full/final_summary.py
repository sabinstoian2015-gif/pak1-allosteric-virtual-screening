# Writes RESULTS_MANIFEST.txt (seeds, versions, counts, key statistics, check outcomes, checksums) and bundles the results. usage: final_summary.py <outdir>
import sys, os, csv, json, hashlib, subprocess, statistics as st, collections, tarfile, glob, time
OUT = sys.argv[1]; W = "/root/molgpka"; os.makedirs(OUT, exist_ok=True)
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
def sh(c): return subprocess.run(c, shell=True, capture_output=True, text=True).stdout.strip()
L = []; P = lambda *a: L.append(" ".join(str(x) for x in a))
P("PAK1 JOB 4 - RESULTS MANIFEST  (written", time.ctime(), ")"); P("=" * 100)
P("RANDOM SEEDS\n  Uni-Dock (Vina docking): --seed 42\n  GNINA rescore (--score_only) : --seed 42\n  GNINA minimize (--minimize --cnn_scoring rescore): --seed 42\n  Not stochastic: DataWarrior coordinates (fixed input), MolGpKa (deterministic inference), MMFF hydrogen relaxation (deterministic), PLIP (deterministic)")
P("\nSOFTWARE\n  Uni-Dock:", sh(f"{W}/bin/unidock --version | head -1"), "| sha256", sha(f"{W}/bin/unidock")[:16], "\n  GNINA:", sh(f"{W}/bin/gnina --version | head -1"), "| sha256", sha(f"{W}/bin/gnina")[:16])
P("  PLIP: 3.0.1 (flags: -x -q --nohydro --nofix --nofixfile --maxthreads 1; receptors keep the Dock Prep hydrogens)\n  MolGpKa commit 4dc835219baad18c2e705274ac54d49597703966 (Pan et al., J Chem Inf Model 2021, 61, 3159); RDKit 2023.09.6; Open Babel 3.1.0; torch 2.0.1+cpu")
P("\nDOCKING SETTINGS\n  --scoring vina --exhaustiveness 16 (set by the user for speed; the crystal-ligand validation was first run at 32) --num_modes 9 --seed 42; 25x25x25 A boxes; centres from job2_shared_config.py; receptors = the four verified PDBQTs (hydrogens, hash-checked)")
P("\nINPUTS\n  library: 6,996 compounds, DataWarrior coordinates kept; one protonation state per compound (MolGpKa + documented exception/vetoes); ligand_pdbqt:", len(os.listdir(f"{W}/work_dw/ligand_pdbqt")))
for r in ("4zloA", "4zjiA", "4zjiD", "4zjjA"): pass
P("\nCHECK OUTCOMES (every line below is a stage summary printed by its check script)")
for logf in (f"{W}/work_dw/PIPELINE_LOG.txt", f"{W}/protein_qc.txt", f"{W}/post_docking_log.txt"):
    if os.path.exists(logf):
        P(" --", logf)
        for l in open(logf):
            if l.startswith(("=== ", "PROTEIN CHECKS", "#####")) : P("   ", l.strip()[:200])
try:
    rows = list(csv.DictReader(open(f"{W}/full_gnina_ensemble_scores.csv"))); m = [float(r["vina_mean"]) for r in rows]
    P(f"\nVINA ENSEMBLE: {len(rows)} ligands scored on all four receptors; mean-score range {min(m):.2f} .. {max(m):.2f}; selected for GNINA/PLIP-GNINA: {sum(int(r['selected']) for r in rows)}")
    for r in ("4zloA", "4zjiA", "4zjiD", "4zjjA"): s = [float(x[f"vina_{r}"]) for x in rows]; P(f"  {r}: Vina top-pose score median {st.median(s):.2f}, best {min(s):.2f}")
    g = list(csv.DictReader(open(f"{W}/full_gnina/gnina_results.csv"))); f = lambda k: [float(x[k]) for x in g if x.get(k) not in ("", None)]
    a, rm = f("min_affinity"), f("min_rmsd"); P(f"\nGNINA: {len(g)} pairs; failures {sum(1 for x in g if x['status']!='OK')}; minimize+rescore: median affinity {st.median(a):.2f}, positive {sum(1 for x in a if x>0)}, moved >2 A {sum(1 for x in rm if x>2)}; CNNscore median {st.median(f('min_cnn_score')):.2f}")
    for s in ("vina", "gnina"):
        I = list(csv.DictReader(open(f"{W}/full_plip_{s}_interactions.csv"))); S = list(csv.DictReader(open(f"{W}/full_plip_{s}_status.csv")))
        P(f"PLIP {s}: {len(S)} complexes, non-OK {sum(1 for x in S if x['status']!='OK')}, interactions {len(I)}; types {dict(collections.Counter(x['interaction_type'] for x in I))}")
except Exception as e: P("\n(summary statistics unavailable:", e, ")")
mf = open(f"{OUT}/RESULTS_MANIFEST.txt", "w"); mf.write("\n".join(L) + "\n"); mf.close(); print("\n".join(L)[:3500])
# bundle: small tables first, then pose archives
keep = [f"{W}/full_gnina_ensemble_scores.csv", f"{W}/full_gnina/gnina_results.csv", f"{W}/full_gnina_ids.txt", f"{W}/full_plip_vina_interactions.csv", f"{W}/full_plip_vina_status.csv", f"{W}/full_plip_gnina_interactions.csv", f"{W}/full_plip_gnina_status.csv",
        f"{W}/work_dw/PIPELINE_LOG.txt", f"{W}/protein_qc.txt", f"{W}/post_docking_log.txt", f"{W}/full_docking_log.txt", f"{W}/work_dw/molgpka_states.csv", f"{W}/work_dw/manifest.csv", f"{OUT}/RESULTS_MANIFEST.txt"]
with tarfile.open(f"{OUT}/tables_and_logs.tar.gz", "w:gz") as t:
    for k in keep:
        if os.path.exists(k): t.add(k, arcname=os.path.basename(k))
for name, root in (("vina_poses", f"{W}/full_out"), ("gnina_minimized_poses", f"{W}/full_gnina/min")):
    if os.path.isdir(root): subprocess.run(f"tar -czf {OUT}/{name}.tar.gz -C {os.path.dirname(root)} {os.path.basename(root)}", shell=True)
print("bundle:", sh(f"ls -la {OUT} | tail -8"))
