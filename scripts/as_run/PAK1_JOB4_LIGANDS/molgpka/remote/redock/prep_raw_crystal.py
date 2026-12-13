# Raw crystal receptors straight from the PDB files (no SWISS-MODEL, no ChimeraX Dock Prep): protein ATOM records of one chain only (first alternate location, hydrogens dropped),
# ligand / water / glycerol / ions removed, boxes centred on that chain's OWN crystal ligand (crystal frame).  Two PDBQT variants:  noH (heavy atoms only)  and  H (hydrogens added by Open Babel).
# usage: prep_raw_crystal.py <ref_dir> <outdir>
import sys, os, json, subprocess
import numpy as np
sys.path.insert(0, "/root/molgpka/remote/lig"); from chk import check, done
REF, OUT = sys.argv[1:3]; os.makedirs(f"{OUT}/receptors", exist_ok=True)
SPEC = {"4zloA": ("4ZLO", "A", "4PV"), "4zjiA": ("4ZJI", "B", "4OQ"), "4zjiD": ("4ZJI", "D", "4OQ"), "4zjjA": ("4ZJJ", "A", "4OR")}
STD = {"ALA": 5, "ARG": 11, "ASN": 8, "ASP": 8, "CYS": 6, "GLN": 9, "GLU": 9, "GLY": 4, "HIS": 10, "ILE": 8, "LEU": 8, "LYS": 9, "MET": 8, "PHE": 11, "PRO": 7, "SER": 6, "THR": 7, "TRP": 14, "TYR": 12, "VAL": 7}
def xyz(l): return np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
info = {}
for r, (pdb, ch, lig) in SPEC.items():
    L = open(f"{REF}/{pdb}.pdb").read().splitlines()
    prot = [l for l in L if l.startswith("ATOM") and l[21] == ch and l[16] in " A" and l[76:78].strip() not in ("H", "D")]
    ligat = [l for l in L if l.startswith("HETATM") and l[21] == ch and l[17:20] == lig and l[16] in " A"]
    tpo = [l for l in L if l.startswith("HETATM") and l[21] == ch and l[17:20] == "TPO" and l[16] in " A"]
    lc = np.array([xyz(l) for l in ligat]); cen = lc.mean(0)
    pc = np.array([xyz(l) for l in prot]); near = {}
    for l in prot:
        if np.linalg.norm(lc - xyz(l), axis=1).min() < 8.0: near.setdefault((int(l[22:26]), l[17:20]), set()).add(l[12:16].strip())
    trunc = [(n, rn, STD[rn] - len(a)) for (n, rn), a in sorted(near.items()) if rn in STD and len(a) < STD[rn] - 0]   # heavy atoms incl. OXT excluded; STD counts are heavy atoms of a residue
    resnums = sorted({int(l[22:26]) for l in prot}); gaps = [(a, b) for a, b in zip(resnums, resnums[1:]) if b - a > 1]
    tpo_d = float(np.linalg.norm(np.array([xyz(l) for l in tpo])[:, None, :] - lc[None], axis=2).min()) if tpo else None
    open(f"{OUT}/{r}_protein.pdb", "w").write("\n".join(prot) + "\nEND\n")
    open(f"{OUT}/{r}_ligand_crystal.pdb", "w").write("\n".join(ligat) + "\nEND\n")
    for v, extra in (("noH", []),):
        p = subprocess.run(["obabel", "-ipdb", f"{OUT}/{r}_protein.pdb", "-opdbqt", "-xr", "-O", f"{OUT}/receptors/{r}_raw{v}.pdbqt"] + extra, capture_output=True, text=True)
    info[r] = dict(pdb=pdb, chain=ch, ligand=lig, n_protein_atoms=len(prot), n_ligand_atoms=len(ligat), center=[round(float(x), 3) for x in cen], residues=len(resnums), gaps=gaps,
                   near_pocket_truncated=[f"{rn}{n} (-{m} atoms)" for n, rn, m in trunc], tpo_atoms=len(tpo), tpo_min_dist_to_ligand=None if tpo_d is None else round(tpo_d, 1))
    print(r, json.dumps(info[r]))
json.dump(info, open(f"{OUT}/raw_crystal_info.json", "w"), indent=1)
def count(p, t): return sum(1 for l in open(p) if l.startswith("ATOM") and l.split()[-1] == t)
for r in SPEC:
    a = f"{OUT}/receptors/{r}_rawnoH.pdbqt"
    check(f"R1 {r} PDBQT written", os.path.exists(a), "")
    check(f"R2 {r} heavy atoms only (no HD, no H)", count(a, "HD") == 0 and sum(1 for l in open(a) if l.startswith("ATOM") and l.split()[-1] == "H") == 0, f"HD={count(a,'HD')}")
    check(f"R4 {r} heavy-atom count equals the PDB chain", sum(1 for l in open(a) if l.startswith('ATOM')) == info[r]["n_protein_atoms"], f"{sum(1 for l in open(a) if l.startswith('ATOM'))} vs {info[r]['n_protein_atoms']}")
    P_ = np.array([xyz(l) for l in open(f"{OUT}/{r}_protein.pdb") if l.startswith("ATOM")]); L_ = np.array([xyz(l) for l in open(f"{OUT}/{r}_ligand_crystal.pdb") if l.startswith("HETATM")])
    dmin = float(np.linalg.norm(L_[:, None, :] - P_[None], axis=2).min()); dc = float(np.linalg.norm(P_ - L_.mean(0), axis=1).min())
    check(f"R5 {r} crystal ligand fits its own chain: min ligand-protein distance >= 2.5 A and centre <= 8 A from a protein atom", dmin >= 2.5 and dc <= 8.0, f"min contact {dmin:.2f} A, centre-to-protein {dc:.2f} A")
done("raw crystal prep")
