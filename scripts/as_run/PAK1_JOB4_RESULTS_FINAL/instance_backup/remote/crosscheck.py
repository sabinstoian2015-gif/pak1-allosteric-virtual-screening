import sys, collections
import pandas as pd
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
mg = pd.read_csv("/root/molgpka/work/molgpka_states.csv")
rules = pd.read_csv("/root/molgpka/work/ligand_states.csv")[["ligand_id","final_smiles","net_charge","rule_flags"]].rename(columns={"final_smiles":"rules_smiles","net_charge":"rules_charge"})
old = pd.read_csv("/root/molgpka/work/OLD_charge_corrections.csv")[["ligand_id","chosen_smiles","corrected_formal_charge"]].rename(columns={"chosen_smiles":"old_dimorphite_smiles","corrected_formal_charge":"old_charge"})
d = mg.merge(rules, on="ligand_id", how="left").merge(old, on="ligand_id", how="left")
ok = d[d.status == "OK"]
bad = Chem.MolFromSmarts("[N+;!$(N=*);!$(N-[O-])]-[$([C,S,P]=[O,S]),$(a),$(C=[C,N])]")
wrongN = [i for i, s in zip(ok.ligand_id, ok.final_smiles) if Chem.MolFromSmiles(s).HasSubstructMatch(bad)]
print("compounds:", len(d), "| OK:", len(ok), "| failed:", (d.status != "OK").sum(), "| unique IDs:", d.ligand_id.nunique(), "| round-trip mismatches:", (~d.roundtrip_ok.astype(bool)).sum())
print("MolGpKa net charge distribution:", ok.net_charge.value_counts().sort_index().to_dict())
print("ligands with >=1 ionized site:", (ok.n_ionized > 0).sum(), "| with a BORDERLINE site (|pKa-7.4|<=1):", (ok.n_borderline > 0).sum())
print("N+ on amide/sulfonyl/aryl/enamine N in FINAL structures:", len(wrongN), wrongN[:10])
m = ok.dropna(subset=["rules_charge"])
print(f"vs my rule engine: same charge {(m.net_charge == m.rules_charge).sum()}/{len(m)}; MolGpKa more positive {(m.net_charge > m.rules_charge).sum()}, more negative {(m.net_charge < m.rules_charge).sum()}")
o = ok.dropna(subset=["old_charge"])
print(f"vs OLD Dimorphite state: same charge {(o.net_charge == o.old_charge).sum()}/{len(o)}; old more positive {(o.old_charge > o.net_charge).sum()}, old more negative {(o.old_charge < o.net_charge).sum()}")
dis = m[m.net_charge != m.rules_charge]
dis.to_csv("/root/molgpka/work/disagreements_molgpka_vs_rules.csv", index=False)
print("disagreements written:", len(dis))
for i in ["C205-0014+LIB_0952", "0325-0388+LIB_0037", "!LIB_0001"]:
    r = ok[ok.ligand_id == i]
    if len(r): print(i, "charge", int(r.iloc[0].net_charge), "sites", r.iloc[0].sites_json)
