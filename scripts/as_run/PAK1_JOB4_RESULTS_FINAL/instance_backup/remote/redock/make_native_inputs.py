# Condition B (the earlier validation protocol): crystal ligand coordinates straight to PDBQT (Open Babel, Gasteiger), no re-protonation.
import os
from openbabel import pybel
ref = [("NVS1_4PV", "/root/molgpka/ref/4zloAmodel.pdb", "4PV"), ("NVS11_4OQ", "/root/molgpka/ref/4zjiAmodel.pdb", "4OQ"), ("NVS11_4OQ_D", "/root/molgpka/ref/4zjiD.pdb", "4OQ"), ("NVS2_4OR", "/root/molgpka/ref/4zjjAmodel.pdb", "4OR")]
os.makedirs("/root/molgpka/redock/native", exist_ok=True)
for lid, f, res in ref:
    lines = [l for l in open(f) if l.startswith("HETATM") and l[17:20] == res]
    p = f"/root/molgpka/redock/native/{lid}.pdb"; open(p, "w").write("".join(lines) + "END\n")
    mol = next(pybel.readfile("pdb", p)); mol.write("pdbqt", p.replace(".pdb", ".pdbqt"), overwrite=True)
    print(lid, "crystal atoms", len(lines))
