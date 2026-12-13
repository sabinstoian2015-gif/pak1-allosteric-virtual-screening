#!/usr/bin/env python3
"""Single-frame MM-GBSA / MM-PBSA on a NATIVE co-crystal complex (crystal pose, v2 protonation state).
usage: native_mmpbsa.py <receptor_tag> <receptor_dockprep.pdb> <ligand.sdf> <net_charge> <outdir>
Every stage prints PASS/FAIL gates and the script exits non-zero at the first FAIL. Nothing is dropped silently."""
import sys, os, re, subprocess, shutil, json
import numpy as np, parmed as pmd
tag, rec_pdb, lig_sdf, nc, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
os.makedirs(out, exist_ok=True); os.chdir(out)
ENV = dict(os.environ, AMBERHOME="/venv/amber", PATH="/venv/amber/bin:" + os.environ["PATH"], OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
LOG = open("gates.log", "w")
def say(s):
    print(s, flush=True); LOG.write(s + "\n"); LOG.flush()
def gate(name, cond, detail=""):
    say(("PASS " if cond else "FAIL ") + f"[{tag}] {name}" + (f"  [{detail}]" if detail != "" else ""))
    if not cond: say(f"*** STOP: gate failed for {tag} ***"); sys.exit(1)
def run(cmd, logf, **kw):
    r = subprocess.run(cmd, shell=True, env=ENV, capture_output=True, text=True, **kw)
    open(logf, "w").write(r.stdout + "\n" + r.stderr); return r

# ---------- 1 ligand: AM1-BCC single point (charges only), GAFF2 ----------
shutil.copy(lig_sdf, "lig.sdf")
r = run(f"antechamber -i lig.sdf -fi sdf -o lig.mol2 -fo mol2 -c bcc -nc {nc} -at gaff2 -rn LIG -s 2 -pf y "
        f"-ek \"qm_theory='AM1', grms_tol=0.0005, scfconv=1.d-10, ndiis_attempts=700, maxcyc=0,\"", "antechamber.log")
gate("antechamber finished and wrote lig.mol2", r.returncode == 0 and os.path.exists("lig.mol2"), f"rc {r.returncode}")
r = run("parmchk2 -i lig.mol2 -f mol2 -o lig.frcmod -s gaff2", "parmchk2.log")
frc = open("lig.frcmod").read()
gate("parmchk2: no parameters flagged 'ATTN, need revision'", r.returncode == 0 and "ATTN" not in frc, f"{frc.count('ATTN')} flagged")
at = []; sec = None
for l in open("lig.mol2"):
    if l.startswith("@<TRIPOS>"): sec = l.strip(); continue
    if sec == "@<TRIPOS>ATOM" and l.strip():
        p = l.split(); at.append((p[1], float(p[2]), float(p[3]), float(p[4]), p[5], float(p[8])))
sd = open("lig.sdf").read().splitlines(); n = int(sd[3][:3])
Y = np.array([[float(sd[4 + i][0:10]), float(sd[4 + i][10:20]), float(sd[4 + i][20:30])] for i in range(n)])
X = np.array([a[1:4] for a in at]); q = sum(a[5] for a in at)
gate("ligand atom count equals SDF", len(at) == n, f"{len(at)} vs {n}")
gate("ligand coordinates unchanged by antechamber (max dev < 0.002 A)", np.abs(X - Y).max() < 0.002, f"{np.abs(X - Y).max():.4f}")
gate("AM1-BCC charges sum to the v2 net charge (+-0.02)", abs(q - nc) < 0.02, f"{q:.4f} vs {nc}")
gate("all partial charges finite and |q| < 1.5", all(np.isfinite(a[5]) and abs(a[5]) < 1.5 for a in at))

# ---------- 2 receptor: Dock Prep PDB, HIS -> HIE (checked per residue) ----------
lines = [l for l in open(rec_pdb) if l.startswith(("ATOM", "TER"))]
res = {}
for l in lines:
    if l.startswith("ATOM"): res.setdefault((l[21], int(l[22:26]), l[17:20]), set()).add(l[12:16].strip())
his = {k: v for k, v in res.items() if k[2] == "HIS"}
gate("every histidine has exactly HE2 (epsilon tautomer, as docked)", all(("HE2" in v and "HD1" not in v) for v in his.values()), f"{len(his)} HIS")
std = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"}
gate("only the 20 standard residue names", {k[2] for k in res} <= std, str(sorted({k[2] for k in res} - std)))
nat_pdb = sum(1 for l in lines if l.startswith("ATOM"))
with open("rec.pdb", "w") as f:
    for l in lines: f.write(l.replace(" HIS ", " HIE ") if l.startswith("ATOM") and l[17:20] == "HIS" else l)
    f.write("END\n")
gate("receptor PDB rewritten with same atom count", sum(1 for l in open("rec.pdb") if l.startswith("ATOM")) == nat_pdb, nat_pdb)

# ---------- 3 tleap ----------
open("tleap.in", "w").write("""source leaprc.protein.ff14SB
source leaprc.gaff2
set default PBRadii mbondi2
loadamberparams lig.frcmod
LIG = loadmol2 lig.mol2
REC = loadpdb rec.pdb
check REC
check LIG
CPLX = combine {REC LIG}
check CPLX
charge REC
charge LIG
charge CPLX
saveamberparm REC rec.prmtop rec.rst7
saveamberparm LIG lig.prmtop lig.rst7
saveamberparm CPLX cplx.prmtop cplx.rst7
quit
""")
r = run("tleap -f tleap.in", "tleap.log"); tl = open("tleap.log").read()
bad = [l for l in tl.splitlines() if re.search(r"(?i)unknown residue|fatal|error|could not|missing heavy|not found|FAILURE", l) and "Exiting LEaP: Errors = 0" not in l]
gate("tleap: no unknown residue / missing atom / error messages", not bad, "; ".join(bad[:3]))
cc = re.findall(r"Close contact of ([\d.]+) angstroms between nonbonded atoms (\S+) and (\S+)\n-+\s+\.R<(\w+) (\d+)>\.A<(\S+) \d+> and \.R<(\w+) (\d+)>\.A<(\S+) \d+>", tl)
cc = {tuple(sorted([(c[3], c[4], c[5]), (c[6], c[7], c[8])])) + (float(c[0]),) for c in cc}
bad_cc = [c for c in cc if not (c[0][2].startswith("H") and c[1][2].startswith("H") and "LIG" not in (c[0][0], c[1][0]) and c[2] >= 1.2)]
say(f"INFO [{tag}] tleap close contacts (receptor H-H only are tolerated until minimised): {sorted(cc)}")
gate("tleap: no close contact involves the ligand or a heavy atom (only receptor H-H allowed, >= 1.2 A)", not bad_cc, str(bad_cc[:2]))
n_cc_start = len(cc)
gate("tleap: 'Errors = 0'", "Errors = 0" in tl)
rec, lig, cplx = pmd.load_file("rec.prmtop", "rec.rst7"), pmd.load_file("lig.prmtop", "lig.rst7"), pmd.load_file("cplx.prmtop", "cplx.rst7")
gate("receptor topology has exactly the PDB atoms (no atoms added/dropped by leap)", len(rec.atoms) == nat_pdb, f"{len(rec.atoms)} vs {nat_pdb}")
gate("ligand topology atom count equals mol2", len(lig.atoms) == len(at), len(lig.atoms))
gate("complex atoms = receptor + ligand", len(cplx.atoms) == len(rec.atoms) + len(lig.atoms), len(cplx.atoms))
qr, ql, qc = sum(a.charge for a in rec.atoms), sum(a.charge for a in lig.atoms), sum(a.charge for a in cplx.atoms)
gate("receptor charge is an integer (+-0.01)", abs(qr - round(qr)) < 0.01, f"{qr:.4f}")
gate("ligand charge equals v2 net charge (+-0.02)", abs(ql - nc) < 0.02, f"{ql:.4f}")
gate("complex charge = receptor + ligand", abs(qc - qr - ql) < 1e-3, f"{qc:.4f}")
lig_idx = [a.idx for a in cplx.atoms if a.residue.name == "LIG"]
gate("ligand residue found in complex with right size", len(lig_idx) == len(lig.atoms), len(lig_idx))
xyz0 = np.array(cplx.coordinates)
dist = np.linalg.norm(xyz0[lig_idx][:, None] - np.delete(xyz0, lig_idx, 0)[None], axis=-1)
gate("closest ligand-protein atom distance sane (1.5 .. 3.5 A) in the starting complex", 1.5 < dist.min() < 3.5, f"{dist.min():.2f} A")

# ---------- 4 restrained minimisation (protein heavy atoms restrained; ligand + all H free) ----------
open("min.in", "w").write("""restrained minimisation, implicit solvent (OBC2)
&cntrl
 imin=1, maxcyc=2000, ncyc=500, drms=0.05, ntb=0, igb=5, saltcon=0.150, cut=999.0, ntpr=250, ntwr=1000,
 ntr=1, restraint_wt=10.0, restraintmask='!:LIG & !@H=',
/
""")
r = run("sander -O -i min.in -o min.out -p cplx.prmtop -c cplx.rst7 -ref cplx.rst7 -r min.rst7", "sander.log")
gate("sander minimisation finished", r.returncode == 0 and os.path.exists("min.rst7"), f"rc {r.returncode}")
mo = open("min.out").read()
en = [float(m.group(1)) for m in re.finditer(r"EAMBER \(non-restraint\)\s*=\s*(-?\d+\.\d+)", mo)]
nrg = re.findall(r"NSTEP\s+ENERGY\s+RMS\s+GMAX.*\n\s*(\d+)\s+(-?[\d.E+]+)\s+([\d.E+-]+)\s+([\d.E+-]+)", mo)
steps = [(int(a), float(b), float(c)) for a, b, c, d in nrg]
gate("minimisation energies parsed", len(steps) >= 2, f"{len(steps)} records")
gate("total energy decreased and is finite", np.isfinite(steps[-1][1]) and steps[-1][1] < steps[0][1], f"{steps[0][1]:.1f} -> {steps[-1][1]:.1f}")
gate("final RMS gradient < 1.0 kcal/mol/A (reported, loose)", steps[-1][2] < 1.0, f"{steps[-1][2]:.3f}")
xyz1 = np.array(pmd.load_file("cplx.prmtop", "min.rst7").coordinates)
heavy = [i for i in lig_idx if cplx.atoms[i].atomic_number > 1]
rm = float(np.sqrt(((xyz1[heavy] - xyz0[heavy]) ** 2).sum(1).mean()))
pheavy = [a.idx for a in cplx.atoms if a.residue.name != "LIG" and a.atomic_number > 1]
rp = float(np.sqrt(((xyz1[pheavy] - xyz0[pheavy]) ** 2).sum(1).mean()))
say(f"INFO [{tag}] ligand heavy-atom RMSD after minimisation {rm:.3f} A; protein heavy-atom RMSD {rp:.3f} A")
gate("ligand stayed in the crystal pose (heavy-atom RMSD < 1.0 A)", rm < 1.0, f"{rm:.3f}")
gate("restrained protein barely moved (heavy-atom RMSD < 0.3 A)", rp < 0.3, f"{rp:.3f}")
open("cpptraj.in", "w").write("parm cplx.prmtop\ntrajin min.rst7\ntrajout min.nc netcdf\nrun\nquit\n")
from scipy.spatial import cKDTree
def close_pairs(parm, xyz, cutoff=1.5):
    ex = set()
    for b in parm.bonds: ex.add(frozenset((b.atom1.idx, b.atom2.idx)))
    for a in parm.angles: ex.add(frozenset((a.atom1.idx, a.atom3.idx)))
    for d in parm.dihedrals:
        if not d.improper: ex.add(frozenset((d.atom1.idx, d.atom4.idx)))
    return [(i, j, float(np.linalg.norm(xyz[i] - xyz[j]))) for i, j in cKDTree(xyz).query_pairs(cutoff) if frozenset((i, j)) not in ex]
cp0 = close_pairs(cplx, xyz0); cp1 = close_pairs(cplx, xyz1)
say(f"INFO [{tag}] non-bonded atom pairs < 1.5 A: start {len(cp0)}, after minimisation {len(cp1)}")
gate("after minimisation no non-bonded atom pair is closer than 1.5 A (1-4 pairs excluded)", len(cp1) == 0, [(cplx.atoms[i].name, cplx.atoms[j].name, round(d, 2)) for i, j, d in cp1[:3]])
r = run("cpptraj -i cpptraj.in", "cpptraj.log")
gate("cpptraj wrote a one-frame trajectory", r.returncode == 0 and os.path.exists("min.nc") and os.path.getsize("min.nc") > 1000, f"rc {r.returncode}")

# ---------- 5 MM-GBSA / MM-PBSA, single frame ----------
def write_in(name, kind, d):
    if kind == "gb":
        s = f"&general\n startframe=1, endframe=1, interval=1, verbose=2, keep_files=0,\n/\n&gb\n igb=5, saltcon=0.150,\n/\n"
    else:
        s = f"&general\n startframe=1, endframe=1, interval=1, verbose=2, keep_files=0,\n/\n&pb\n istrng=150, indi={d}, exdi=80.0, fillratio=4.0, radiopt=0,\n/\n"
    open(name, "w").write(s)
def parse(path):
    d = {}; blk = None
    for l in open(path):
        if l.startswith("Complex:"): blk = "COMPLEX"
        elif l.startswith("Receptor:"): blk = "RECEPTOR"
        elif l.startswith("Ligand:"): blk = "LIGAND"
        elif l.startswith("Differences"): blk = "DELTA"
        m = re.match(r"^([A-Za-z0-9 /\-]+?)\s{2,}(-?\d+\.\d+)(?:\s+-?\d+\.\d+)*\s*$", l.strip())
        if m and blk: d[(blk, m.group(1).strip())] = float(m.group(2))
    return d
res_all = {}
jobs = [("gb", 1.0), ("gb", 1.0, "repeat"), ("pb", 1.0), ("pb", 2.0), ("pb", 4.0), ("pb", 2.0, "repeat")]   # GB dielectric cannot be varied in MMPBSA.py (tested: epsin ignored); PB indi works
for j in jobs:
    kind, d = j[0], j[1]; nm = ("gb" if kind == "gb" else f"pb_indi{int(d)}") + ("_repeat" if len(j) > 2 else ""); write_in(nm + ".in", kind, d)
    r = run(f"MMPBSA.py -O -i {nm}.in -o {nm}.dat -eo {nm}.csv -cp cplx.prmtop -rp rec.prmtop -lp lig.prmtop -y min.nc", nm + ".log")
    gate(f"{nm}: MMPBSA.py finished and wrote results", r.returncode == 0 and os.path.exists(nm + ".dat"), (r.stderr or r.stdout)[-160:].replace("\n", " ") if r.returncode else "")
    p = parse(nm + ".dat"); res_all[nm] = p
    dt = p.get(("DELTA", "DELTA TOTAL")); gate(f"{nm}: DELTA TOTAL parsed and finite", dt is not None and np.isfinite(dt), dt)
    if kind == "gb":
        gas, sol = p[("DELTA", "DELTA G gas")], p[("DELTA", "DELTA G solv")]
    else:
        gas, sol = p[("DELTA", "DELTA G gas")], p[("DELTA", "DELTA G solv")]
    gate(f"{nm}: DELTA TOTAL = gas + solvation (+-0.01)", abs(dt - gas - sol) < 0.01, f"{dt:.2f} = {gas:.2f} + {sol:.2f}")
    gate(f"{nm}: internal terms cancel in the single-trajectory setup (bond, angle, dihedral deltas < 0.01)",
         all(abs(p.get(("DELTA", k), 0)) < 0.01 for k in ("BOND", "ANGLE", "DIHED")), {k: p.get(("DELTA", k)) for k in ("BOND", "ANGLE", "DIHED")})
T = lambda k: res_all[k][("DELTA", "DELTA TOTAL")]
gate("repeat of the same MM-GBSA run is identical", abs(T("gb") - T("gb_repeat")) < 1e-6, f"{T('gb'):.4f} vs {T('gb_repeat'):.4f}")
gate("repeat of the same MM-PBSA run is identical", abs(T("pb_indi2") - T("pb_indi2_repeat")) < 1e-6, f"{T('pb_indi2'):.4f} vs {T('pb_indi2_repeat'):.4f}")
p1, p2, p4 = T("pb_indi1"), T("pb_indi2"), T("pb_indi4")
gate("PB result responds to the internal dielectric (values differ)", abs(p1 - p2) > 0.1 and abs(p2 - p4) > 0.1, f"indi1 {p1:.2f} indi2 {p2:.2f} indi4 {p4:.2f}")
json.dump({"tag": tag, "net_charge": nc, "lig_rmsd_min": rm, "prot_rmsd_min": rp, "min_dist_start": float(dist.min()),
           "results": {k: {f"{a}|{b}": v for (a, b), v in p.items() if a == "DELTA" or b.startswith("DELTA")} for k, p in res_all.items()}}, open("summary.json", "w"), indent=1)
say(f"DONE [{tag}] all gates passed")
