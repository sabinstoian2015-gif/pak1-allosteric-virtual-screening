# Did DataWarrior's coordinates change any stereocentre that the ChemDiv vendor file DEFINES?
import csv
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize
RDLogger.DisableLog("rdApp.*")
par = {r["ligand_id"]: r["parent_neutral_smiles"] for r in csv.DictReader(open("/root/molgpka/work/parents_full.csv"))}
V = {}
for f in ("1777otp001.sdf", "1471OTP01.sdf"):
    for m in Chem.SDMolSupplier(f"/root/molgpka/work/{f}", sanitize=True, removeHs=True):
        if m is not None: V.setdefault(m.GetProp("IDNUMBER"), m)
def prep(m): return rdMolStandardize.Uncharger().uncharge(max(Chem.GetMolFrags(m, asMols=True), key=lambda x: x.GetNumHeavyAtoms()))
def undef(m): return [c for c in Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False) if c[1] == "?"]
n = flat_diff = full_def = iso_diff = part_def = part_conflict = none_def = 0; ex = []
for i, s in par.items():
    if i not in V: continue
    n += 1; v = prep(V[i]); p = Chem.MolFromSmiles(s)
    if Chem.MolToSmiles(v, isomericSmiles=False) != Chem.MolToSmiles(p, isomericSmiles=False): flat_diff += 1; continue
    try: nu = len(undef(v)); nc = len(Chem.FindMolChiralCenters(v, includeUnassigned=True, useLegacyImplementation=False))
    except Exception: continue
    if nc == 0: continue
    if nu == 0:                                    # vendor defines every centre -> the DataWarrior-derived parent must be identical
        full_def += 1
        if Chem.MolToSmiles(v) != Chem.MolToSmiles(p): iso_diff += 1; ex.append(i)
    elif nu == nc: none_def += 1                    # vendor defines none -> DataWarrior chose an isomer
    else:                                          # some centres defined: the defined ones must agree
        part_def += 1
print(f"compounds compared {n} | different 2D structure (graph) vs vendor: {flat_diff}")
print(f"vendor defines ALL stereocentres: {full_def} compounds -> parent differs in stereo: {iso_diff} {ex[:6]}")
print(f"vendor defines SOME but not all: {part_def} | vendor defines NONE (DataWarrior picked an isomer): {none_def}")
