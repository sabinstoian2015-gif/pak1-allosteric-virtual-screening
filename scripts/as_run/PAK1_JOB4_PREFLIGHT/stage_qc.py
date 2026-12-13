#!/usr/bin/env python3
"""PAK1 stage-by-stage sanity checks. Every step has its own check; a FAIL blocks the next step.
Read-only. Stages: R1 receptor PDB (after Dock Prep) | R2 receptor PDBQT | R3 box | R4 ligand-clash | R5 pocket protonation report
                   L1 ligand SDF | D1 docking outputs | G1 GNINA outputs
Usage examples at bottom (__main__)."""
import collections, math, os, sys
import numpy as np

RES = []
def chk(stage, name, ok, detail, sev="FAIL"):
    RES.append((stage, name, "PASS" if ok else sev, detail))

def read_pdb(path):
    atoms = []
    for l in open(path):
        if l.startswith(("ATOM", "HETATM")):
            el = (l[76:78].strip() or l[12:16].strip()[0]).upper()
            atoms.append(dict(rec=l[:6].strip(), name=l[12:16].strip(), res=l[17:20], chain=l[21], num=int(l[22:26]), alt=l[16],
                              xyz=np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]), el=el, line=l))
    return atoms

# standard-state H counts, internal residue (incl. backbone N-H), Dock Prep default protonation
EXPECTED_H = dict(GLY=3, ALA=5, SER=5, THR=7, CYS=5, VAL=9, LEU=11, ILE=11, MET=9, PRO=7, PHE=9, TYR=9, TRP=10,
                  ASP=4, GLU=6, ASN=6, GLN=8, LYS=13, ARG=13, HIS=7)   # neutral His (HID/HIE) has 7 H; HIP 8
CHARGE = dict(LYS=1, ARG=1, ASP=-1, GLU=-1)

def stage_R1(tag, pdb, ref_model_pdb):
    A = read_pdb(pdb); S = f"R1 {tag}"
    chk(S, "only ATOM records (no ligand/glycerol/water/ion)", all(a["rec"] == "ATOM" for a in A), f"{collections.Counter(a['res'] for a in A if a['rec']!='ATOM')}")
    chk(S, "no alternate locations", all(a["alt"] == " " for a in A), "")
    heavy = [a for a in A if a["el"] != "H"]; H = [a for a in A if a["el"] == "H"]
    R = read_pdb(ref_model_pdb); Rh = {(a["chain"], a["num"], a["name"]): a["xyz"] for a in R if a["rec"] == "ATOM" and a["el"] != "H"}
    N = {(a["chain"], a["num"], a["name"]): a["xyz"] for a in heavy}
    common = set(Rh) & set(N); mx = max((np.linalg.norm(Rh[k] - N[k]) for k in common), default=99)
    chk(S, "heavy atoms identical to SWISS-MODEL input", len(Rh) == len(N) == len(common) and mx < 0.002, f"{len(N)} vs {len(Rh)} atoms, max shift {mx:.4f} A")
    chk(S, "elements consistent with atom names", all(a["name"][0] == a["el"][0] for a in heavy), "")
    chk(S, "only C/N/O/S/H elements", set(a["el"] for a in A) <= set("CNOSH"), f"{set(a['el'] for a in A)}")
    res = collections.OrderedDict()
    for a in A: res.setdefault((a["chain"], a["num"], a["res"]), []).append(a)
    first = list(res)[0]
    # hydrogens per residue
    bad = []
    for k, v in res.items():
        nh = sum(1 for a in v if a["el"] == "H"); exp = EXPECTED_H.get(k[2])
        if exp is None: bad.append((k[1], k[2], "unknown residue")); continue
        if k == first: exp += 2
        if k[2] == "HIS" and any(a["name"] == "HD1" for a in v) and any(a["name"] == "HE2" for a in v): exp += 1
        if nh != exp: bad.append((k[1], k[2], f"{nh} H, expected {exp}"))
    chk(S, "every residue has the expected hydrogen count", len(bad) == 0, f"{len(bad)} deviations: {bad[:6]}", "WARN")
    # bond lengths of H to parent
    hv = np.array([a["xyz"] for a in heavy]); hv_el = [a["el"] for a in heavy]; badb = 0
    for h in H:
        d = np.linalg.norm(hv - h["xyz"], axis=1); j = int(np.argmin(d))
        lo, hi = (1.25, 1.45) if hv_el[j] == "S" else (0.9, 1.15)   # S-H bonds are ~1.34 A
        if not (lo <= d[j] <= hi): badb += 1
    chk(S, "X-H bond lengths (0.90-1.15 A; S-H 1.25-1.45 A)", badb == 0, f"{badb} of {len(H)} outside range")
    q = sum(CHARGE.get(k[2], 0) for k in res) + 1 - 1   # termini cancel (N-term +1, C-term -1)
    chk(S, "net charge of titratable residues reported", True, f"Lys+Arg-Asp-Glu net {q:+d}; His tautomers as built", "WARN")
    return A, res

def stage_R2(tag, pdb_H, pdbqt):
    S = f"R2 {tag}"; A = read_pdb(pdb_H)
    H = [a for a in A if a["el"] == "H"]; heavy = [a for a in A if a["el"] != "H"]
    hv = np.array([a["xyz"] for a in heavy]); polar = 0
    for h in H:
        j = int(np.argmin(np.linalg.norm(hv - h["xyz"], axis=1)))
        if heavy[j]["el"] in "NOS": polar += 1
    Q = [l for l in open(pdbqt) if l.startswith(("ATOM", "HETATM"))]
    types = collections.Counter(l[77:80].strip() or l.split()[-1] for l in Q)
    chk(S, "PDBQT atoms = heavy + polar hydrogens", len(Q) == len(heavy) + polar, f"{len(Q)} vs {len(heavy)}+{polar}")
    chk(S, "HD count equals polar-H count in the PDB", types.get("HD", 0) == polar, f"HD {types.get('HD',0)} vs polar H {polar}")
    chk(S, "no non-polar hydrogens left (type H)", types.get("H", 0) == 0, "")
    qxyz = {(l[21], int(l[22:26]), l[12:16].strip()): np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]) for l in Q}
    pxyz = {(a["chain"], a["num"], a["name"]): a["xyz"] for a in heavy}
    mx = max(np.linalg.norm(qxyz[k] - pxyz[k]) for k in pxyz if k in qxyz)
    chk(S, "PDBQT coordinates equal PDB (max shift)", mx < 0.01 and all(k in qxyz for k in pxyz), f"{mx:.4f} A")
    bbN = collections.Counter(l[77:80].strip() for l in Q if l[12:16].strip() == "N" and l[17:20] != "PRO")
    chk(S, "non-Pro backbone N typed N (donor), none typed NA", bbN.get("NA", 0) == 0, f"{dict(bbN)}")
    lys = collections.Counter(l[77:80].strip() for l in Q if l[17:20] == "LYS" and l[12:16].strip() == "NZ")
    chk(S, "Lys NZ typed N (donor)", lys.get("NA", 0) == 0, f"{dict(lys)}")
    chk(S, "charges present and finite", all(abs(float(l[70:76])) < 2 for l in Q), "")
    return types

def stage_R3(tag, pdb, ref_pdb, ref_res, center, box=25.0):
    S = f"R3 {tag}"
    L = np.array([a["xyz"] for a in read_pdb(ref_pdb) if a["rec"] == "HETATM" and a["res"] == ref_res and a["el"] != "H"])
    c = L.mean(0); dc = np.linalg.norm(c - np.array(center))
    chk(S, f"box centre = centroid of crystal {ref_res} heavy atoms", dc < 0.05, f"difference {dc:.3f} A (centre {center})")
    P = read_pdb(pdb); half = box / 2; cen = np.array(center)
    res = collections.defaultdict(list)
    for a in P:
        if a["el"] != "H": res[(a["num"], a["res"])].append(a["xyz"])
    pocket = [k for k, v in res.items() if min(np.linalg.norm(x - l) for x in v for l in L) < 6.0]
    out = [k for k in pocket if any((abs(x - cen) > half).any() for x in res[k])]
    outd = max((np.abs(x - cen).max() - half for k in out for x in res[k]), default=0)
    chk(S, "all residues within 6 A of ligand fully inside the box", len(out) == 0, f"{len(pocket)} pocket residues; {len(out)} partly outside (max {max(outd,0):.1f} A): {out[:5]}", "WARN")
    return L

def stage_R4(tag, pdb, L):
    S = f"R4 {tag}"; P = read_pdb(pdb); worst_hh = (9, None); worst_hv = (9, None)
    for a in P:
        d = np.linalg.norm(L - a["xyz"], axis=1).min()
        if a["el"] == "H":
            if d < worst_hv[0]: worst_hv = (d, f"{a['res']}{a['num']}{a['name']}")
        else:
            if d < worst_hh[0]: worst_hh = (d, f"{a['res']}{a['num']}{a['name']}")
    chk(S, "no protein heavy atom <2.5 A from the crystal ligand", worst_hh[0] >= 2.5, f"closest {worst_hh[0]:.2f} A ({worst_hh[1]})")
    chk(S, "no protein hydrogen <2.0 A from the crystal ligand", worst_hv[0] >= 2.0, f"closest {worst_hv[0]:.2f} A ({worst_hv[1]})")

def stage_R5(tag, pdb, L, off):
    S = f"R5 {tag}"; P = read_pdb(pdb); res = collections.defaultdict(list)
    for a in P: res[(a["num"], a["res"])].append(a)
    near = [k for k, v in res.items() if k[1] == "HIS" and min(np.linalg.norm(a["xyz"] - l) for a in v for l in L) < 6.0]
    info = []
    for k in near:
        names = {a["name"] for a in res[k]}
        info.append(f"His{k[0]+off}:" + ("HIP" if {"HD1", "HE2"} <= names else "HID" if "HD1" in names else "HIE"))
    chk(S, "histidines within 6 A of the ligand (tautomer, review by eye)", True, ", ".join(info) or "none", "WARN")

if __name__ == "__main__":
    B = "<PROJECT_ROOT>/"; O = B + "PAK1_Job2_EnsembleJob/original_inputs/"; DP = B + "dockprep/"; Q = DP + "pdbqt_H/"
    cfg = {"4zloA": (O+"4zloAmodel.pdb", "4PV", (42.569, 4.944, -16.727), 248), "4zjiA": (O+"4zjiAmodel.pdb", "4OQ", (-31.938, 47.232, 14.324), 246),
           "4zjiD": (O+"4zjiD.pdb", "4OQ", (21.239, 9.624, 39.401), 246), "4zjjA": (O+"4zjjAmodel.pdb", "4OR", (12.890, 45.403, 43.635), 246)}
    for t, (ref, lig, cen, off) in cfg.items():
        A, _ = stage_R1(t, DP + f"{t}dockprep.pdb", ref)
        stage_R2(t, DP + f"{t}dockprep.pdb", Q + f"{t}_receptor_H.pdbqt")
        L = stage_R3(t, DP + f"{t}dockprep.pdb", ref, lig, cen)
        stage_R4(t, DP + f"{t}dockprep.pdb", L); stage_R5(t, DP + f"{t}dockprep.pdb", L, off)
    out = []
    for s, n, r, d in RES: out.append(f"{r:5s} [{s}] {n}\n        {d}")
    nf = sum(1 for x in RES if x[2] == "FAIL"); nw = sum(1 for x in RES if x[2] == "WARN")
    out.append(f"\nSUMMARY: {len(RES)} checks, {nf} FAIL, {nw} WARN -> " + ("CLEARED" if nf == 0 else "BLOCKED"))
    txt = "\n".join(out); print(txt); open(Q + "STAGE_QC_receptors.txt", "w").write(txt + "\n")
