# PLIP 3.0.1 on docked poses. SAME protocol for both pose sets: receptor = the verified Dock Prep PDB (hydrogens kept, --nohydro), ligand = pose with hydrogens as HETATM LIG/Z/900,
# bonds perceived by Open Babel (no CONECT) - identical treatment so Vina and GNINA poses are comparable.
#   usage: plip_run.py <vina|gnina_min> <vina_outroot> <gnina_root> <ids.txt> <out_prefix> [limit]
import sys, os, csv, subprocess, tempfile, shutil, re, time
import multiprocessing as mp
import xml.etree.ElementTree as ET
SET, VROOT, GROOT, IDL, OUTP = sys.argv[1:6]; LIM = int(sys.argv[6]) if len(sys.argv) > 6 else None
PLIP = "/root/molgpka/redock24/plip/venv_plip_r24/bin/plip"; RP = "/root/molgpka/redock24/plip/receptors_pdb"
PDB = {"4zloA": "4zloAdockprep.pdb", "4zjiA": "4zjiAdockprep.pdb", "4zjiD": "4zjiDdockprepglnchangedtoala.pdb", "4zjjA": "4zjjAdockprep.pdb"}
OFF = {"4zloA": 248, "4zjiA": 246, "4zjiD": 246, "4zjjA": 246}
EL = {"A": "C", "NA": "N", "OA": "O", "SA": "S", "HD": "H"}
RECLINES = {r: [l.rstrip("\n") for l in open(f"{RP}/{f}") if l.startswith("ATOM")] for r, f in PDB.items()}
def ligand_atoms(r, i):
    atoms = []
    if SET == "vina":
        for l in open(f"{VROOT}/{r}/{i}_out.pdbqt"):
            if l.startswith("ENDMDL"): break
            if l.startswith(("ATOM", "HETATM")): atoms.append((EL.get(l[77:79].strip(), l[77:79].strip()), float(l[30:38]), float(l[38:46]), float(l[46:54])))
    else:
        from rdkit import Chem
        m = Chem.MolFromMolFile(f"{GROOT}/min/{r}/{i}.sdf", removeHs=False, sanitize=False)
        if m is None: return []
        c = m.GetConformer()
        for a in m.GetAtoms(): p = c.GetAtomPosition(a.GetIdx()); atoms.append((a.GetSymbol(), p.x, p.y, p.z))
    return atoms
def build(r, i, path):
    at = ligand_atoms(r, i)
    if not at: return 0
    cnt = {}; out = RECLINES[r] + ["TER"]
    for k, (e, x, y, z) in enumerate(at):
        cnt[e] = cnt.get(e, 0) + 1; name = f"{e}{cnt[e]}"[:4]; name = name.rjust(4) if len(e) == 1 else name.ljust(4)
        out.append(f"HETATM{k+1+9000:5d} {name} LIG Z 900    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {e:>2s}")
    out.append("END"); open(path, "w").write("\n".join(out) + "\n"); return len(at)
def work(t):
    r, i = t; d = tempfile.mkdtemp(prefix="plip_", dir="/dev/shm"); rows = []; st = dict(ligand_id=i, receptor=r, pose_source=SET, n_atoms=0, n_sites=0, n_interactions=0, status="OK")
    try:
        st["n_atoms"] = build(r, i, f"{d}/c.pdb")
        if st["n_atoms"] == 0: st["status"] = "NO_POSE"; return rows, st
        p = subprocess.run([PLIP, "-f", f"{d}/c.pdb", "-x", "-o", d, "-q", "--nohydro", "--nofix", "--nofixfile", "--maxthreads", "1"], capture_output=True, text=True, timeout=240)
        import glob
        xl = glob.glob(f"{d}/*report.xml"); xml = xl[0] if xl else ""
        if not xml: st["status"] = "NO_REPORT"; st["n_sites"] = 0; return rows, st
        root = ET.parse(xml).getroot(); sites = root.findall("bindingsite"); st["n_sites"] = len(sites)
        for bs in sites:
            ident = bs.find("identifiers"); lig = ident.findtext("hetid") if ident is not None else ""
            if lig != "LIG": continue
            ints = bs.find("interactions")
            if ints is None: continue
            for grp in ints:
                for e in grp:
                    d_ = {c.tag: (c.text or "") for c in e}
                    dist = d_.get("dist") or d_.get("dist_h-a") or d_.get("dist_d-a") or ""
                    rn = d_.get("resnr", ""); rows.append(dict(ligand_id=i, receptor=r, pose_source=SET, interaction_type=e.tag, resname=d_.get("restype", ""), resnr_model=rn,
                        resnr_real=(int(rn) + OFF[r]) if rn.isdigit() else "", chain=d_.get("reschain", ""), distance=dist, protisdon=d_.get("protisdon", ""), ligcoo=d_.get("ligcoo", "")))
        st["n_interactions"] = len(rows)
    except Exception as ex: st["status"] = "ERROR " + str(ex)[:80]
    finally: shutil.rmtree(d, ignore_errors=True)
    return rows, st
if __name__ == "__main__":
    ids = [l.strip() for l in open(IDL) if l.strip()][:LIM]; tasks = [(r, i) for i in ids for r in PDB]; t0 = time.time()
    with mp.get_context("fork").Pool(40) as pool: res = list(pool.imap(work, tasks, chunksize=8))
    cols = ["ligand_id", "receptor", "pose_source", "interaction_type", "resname", "resnr_model", "resnr_real", "chain", "distance", "protisdon", "ligcoo"]
    w = csv.DictWriter(open(f"{OUTP}_interactions.csv", "w", newline=""), fieldnames=cols); w.writeheader(); [w.writerows(x[0]) for x in res]
    w2 = csv.DictWriter(open(f"{OUTP}_status.csv", "w", newline=""), fieldnames=["ligand_id", "receptor", "pose_source", "n_atoms", "n_sites", "n_interactions", "status"]); w2.writeheader(); [w2.writerow(x[1]) for x in res]
    print(f"plip {SET}: {len(res)} complexes in {time.time()-t0:.0f} s ({len(res)/(time.time()-t0):.1f}/s); non-OK {sum(1 for x in res if x[1]['status']!='OK')}; interactions {sum(len(x[0]) for x in res)}")
