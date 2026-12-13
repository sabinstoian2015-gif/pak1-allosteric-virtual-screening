# Independent second opinion: Dimorphite-DL 2.x (pH 7.4, precision 1.0 = all states within +-1 pH unit) vs the pipeline's MolGpKa state.
# AGREE = the pipeline's state is one of the states Dimorphite considers plausible. Comparison on heavy-atom/charge/H level, stereo ignored.
import csv, json, sys, collections, importlib.metadata as md
import dimorphite_dl as dd
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
def canon(s):
    m = Chem.MolFromSmiles(s)
    if m is None: return None
    return Chem.MolToSmiles(Chem.RemoveHs(m, Chem.RemoveHsParameters()), isomericSmiles=False)
rows = list(csv.DictReader(open(sys.argv[1]))); out = []; stats = collections.Counter()
for r in rows:
    par = r["parent_smiles"]; mine = canon(r["final_smiles"])
    try: states = dd.protonate_smiles(par, ph_min=7.4, ph_max=7.4, precision=1.0); first = dd.protonate_smiles(par, ph_min=7.4, ph_max=7.4, precision=0.0)
    except Exception as e: states, first = [], []
    cs = [c for c in (canon(s) for s in states) if c]; q = lambda s: Chem.GetFormalCharge(Chem.MolFromSmiles(s))
    qs = sorted({q(s) for s in states}) if states else []
    agree = mine in cs; stats["agree" if agree else "differ"] += 1
    if not states: stats["dimorphite_no_output"] += 1
    mq = int(r["net_charge"]); ch_ok = (mq in qs)
    stats["charge_among_dimorphite_charges" if ch_ok else "charge_NOT_among_dimorphite_charges"] += 1
    if not agree: stats["differ_but_charge_ok" if ch_ok else "differ_and_charge_differs"] += 1
    out.append([r["ligand_id"], mq, "|".join(map(str, qs)), len(cs), int(agree), int(ch_ok), r["final_smiles"], ";".join(states)[:400]])
with open(sys.argv[2], "w", newline="") as f:
    w = csv.writer(f); w.writerow(["ligand_id", "molgpka_charge", "dimorphite_possible_charges", "n_dimorphite_states", "state_agrees", "charge_agrees", "molgpka_smiles", "dimorphite_states"]); w.writerows(out)
print("Dimorphite-DL", md.version("dimorphite-dl"), "| compounds", len(rows)); [print(f"  {k}: {v} ({v/len(rows):.1%})") for k, v in sorted(stats.items())]
for i in sys.argv[3:]:
    x = [o for o in out if o[0] == i]
    if x: print(f"  {i}: MolGpKa charge {x[0][1]} | Dimorphite possible charges {x[0][2]} | states agree {bool(x[0][4])}\n     MolGpKa: {x[0][6]}\n     Dimorphite: {x[0][7][:300]}")
