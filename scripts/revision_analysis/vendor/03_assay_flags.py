#!/usr/bin/env python3
"""Assay-interference flags for every compound, computed on the neutral parent structure.

The planned read-out is ADP-Glo, a luminescence assay. Anything that inhibits the luciferase, reacts
covalently, chelates metal, aggregates or cycles redox can look like a kinase inhibitor. Each compound gets
a weighted alert sum and a verdict: HIGH_RISK (excluded from tier 1), CAUTION (alert sum >= 1) or CLEAN.
The NIH catalogue matches are recorded but not scored.

usage
  python 03_assay_flags.py parents.csv flags.csv      parents.csv needs ligand_id, parent_neutral_smiles
  python 03_assay_flags.py --selftest
"""
import collections
import csv
import sys
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
RDLogger.DisableLog("rdApp.*")
S = lambda s: Chem.MolFromSmarts(s)
# name -> (SMARTS list, category, weight)  weight: 3 = strong liability, 2 = moderate, 1 = weak/context
CUSTOM = {
 # --- Michael acceptors / covalent electrophiles
 "michael_enone_or_acrylamide": (["[CX3;!a]=[CX3;!a]-[CX3]=[OX1]"], "michael_acceptor", 3),
 "michael_vinyl_sulfone":       (["[CX3;!a]=[CX3;!a]-[SX4](=O)=O"], "michael_acceptor", 3),
 "michael_nitroalkene":         (["[CX3;!a]=[CX3;!a]-[N+](=O)[O-]"], "michael_acceptor", 3),
 "michael_acrylonitrile":       (["[CX3;!a]=[CX3;!a]-C#N"], "michael_acceptor", 2),
 "michael_ynone":               (["C#C-[CX3]=O"], "michael_acceptor", 3),
 "michael_maleimide":           (["O=C1C=CC(=O)N1"], "michael_acceptor", 3),
 "michael_chalcone":            (["c-[CX3](=O)-[CX3]=[CX3]-c"], "michael_acceptor", 3),
 "alpha_halo_carbonyl":         (["[CX4]([Cl,Br,I])[CX3]=O"], "reactive", 3),
 "aldehyde":                    (["[CX3H1](=O)[#6]"], "reactive", 2),
 "isothiocyanate_isocyanate":   (["N=C=[S,O]"], "reactive", 3),
 "sulfonyl_or_acyl_halide":     (["[SX4](=O)(=O)[F,Cl,Br]", "[CX3](=O)[Cl,Br,I]"], "reactive", 3),
 "epoxide_aziridine":           (["C1OC1", "C1NC1"], "reactive", 2),
 "alkyl_halide":                (["[CX4;!$(C(F)(F))][Cl,Br,I]"], "reactive", 1),
 "thiol_disulfide":             (["[SX2H1]", "[SX2][SX2]"], "thiol_reactive", 3),
 "azo":                         (["[#6]N=N[#6]"], "dye_like", 3),
 # --- coumarins / chromones (user request) + luciferase-inhibitor chemotypes
 "coumarin":                    (["O=c1ccc2ccccc2o1", "O=C1C=Cc2ccccc2O1", "O=C1CCc2ccccc2O1"], "coumarin", 2),
 "isocoumarin":                 (["O=c1occc2ccccc12"], "coumarin", 2),
 "chromone_flavone_isoflavone": (["O=c1cc[o]c2ccccc12", "O=c1c(-[c])coc2ccccc12"], "coumarin", 2),
 "luciferase_benzothiazole":    (["c1ccc2scnc2c1"], "luciferase_chemotype", 3),
 "luciferase_benzoxazole":      (["c1ccc2ocnc2c1"], "luciferase_chemotype", 3),
 "luciferase_2arylbenzimidazole":(["a-c1nc2ccccc2[nH]1"], "luciferase_chemotype", 2),
 "luciferase_diaryl_oxadiazole":(["a-c1noc(-a)n1", "a-c1nnc(-a)o1"], "luciferase_chemotype", 3),
 "luciferase_stilbene":         (["c[CH]=[CH]c"], "luciferase_chemotype", 3),
 "luciferase_quinoline_arylamide":(["O=C(Nc1ccc2ncccc2c1)c"], "luciferase_chemotype", 1),
 # --- redox cycling / chelation
 "quinone":                     (["[#6]1(=O)[#6]=,:[#6][#6](=O)[#6]=,:[#6]1", "[#6]1(=O)[#6](=O)[#6]=,:[#6][#6]=,:[#6]1"], "redox_cycler", 3),
 "catechol_hydroquinone_aminophenol": (["[OH]c:c[OH]", "[OH]c1ccc([OH,NH2])cc1"], "redox_cycler", 3),
 "phenothiazine":               (["c1ccc2Sc3ccccc3Nc2c1"], "redox_cycler", 1),
 "hydroxamic_acid":             (["C(=O)N[OH]"], "chelator", 2),
 "hydroxyquinoline_8":          (["[OH]c1cccc2cccnc12"], "chelator", 3),
 "bipyridyl_phenanthroline":    (["n1ccccc1-c1ccccn1", "c1cnc2c(c1)ccc1cccnc12"], "chelator", 2),
 "beta_diketone_or_enol":       (["[CX3](=O)[CH2,CH][CX3]=O", "[OH]C=CC=O"], "chelator", 1),
 "thiosemicarbazone":           (["C=NNC(=S)"], "chelator", 3),
 "polyphenol_3plus":            (["[OH]c.[OH]c.[OH]c"], "redox_cycler", 2),
 "nitroaromatic":               (["c[N+](=O)[O-]"], "dye_like", 1),
 "anthraquinone_acridine_xanthene":(["O=C1c2ccccc2C(=O)c2ccccc12", "c1ccc2nc3ccccc3cc2c1", "c1ccc2oc3ccccc3cc2c1"], "dye_like", 3),
}
CUSTOM = {k: ([S(x) for x in v[0]], v[1], v[2]) for k, v in CUSTOM.items()}
for k, v in CUSTOM.items():
    assert all(p is not None for p in v[0]), f"bad SMARTS in {k}"
def catalog(*names):
    p = FilterCatalogParams()
    for n in names: p.AddCatalog(getattr(FilterCatalogParams.FilterCatalogs, n))
    return FilterCatalog(p)
PAINS, BRENK, NIH = catalog("PAINS_A", "PAINS_B", "PAINS_C"), catalog("BRENK"), catalog("NIH")
def largest_fused_aromatic_rings(m):
    ri = m.GetRingInfo(); rings = [set(r) for r in ri.AtomRings() if all(m.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
    best = 0; seen = set()
    for i in range(len(rings)):
        if i in seen: continue
        comp = {i}; stack = [i]
        while stack:
            a = stack.pop()
            for j in range(len(rings)):
                if j not in comp and len(rings[a] & rings[j]) >= 2: comp.add(j); stack.append(j)
        seen |= comp; best = max(best, len(comp))
    return best
def flags(m):
    out = {}; hits = collections.defaultdict(list)
    for name, (pats, cat, w) in CUSTOM.items():
        if any(m.HasSubstructMatch(p) for p in pats): hits[cat].append((name, w))
    pains = sorted({e.GetDescription() for e in PAINS.GetMatches(m)}); brenk = sorted({e.GetDescription() for e in BRENK.GetMatches(m)}); nih = sorted({e.GetDescription() for e in NIH.GetMatches(m)})
    out.update(pains=";".join(pains), brenk=";".join(brenk), nih=";".join(nih))
    for cat in ("michael_acceptor", "reactive", "thiol_reactive", "coumarin", "luciferase_chemotype", "redox_cycler", "chelator", "dye_like"): out[cat] = ";".join(n for n, w in hits[cat])
    logp = Crippen.MolLogP(m); nar = rdMolDescriptors.CalcNumAromaticRings(m); fused = largest_fused_aromatic_rings(m)
    out["aggregator_risk"] = int(logp > 5 and nar >= 3); out["large_fused_aromatic_ge4"] = int(fused >= 4)
    odd = sorted({a.GetSymbol() for a in m.GetAtoms()} - set(["C", "N", "O", "S", "F", "Cl", "Br", "I", "P", "H"])); out["unusual_elements"] = ";".join(odd)
    score = sum(w for cat in hits for n, w in hits[cat]) + 3 * bool(pains) + 1 * bool(brenk) + 2 * out["aggregator_risk"] + 2 * out["large_fused_aromatic_ge4"] + 3 * bool(odd)
    out["adpglo_risk_score"] = score
    cats = [c for c in ("michael_acceptor", "reactive", "thiol_reactive", "coumarin", "luciferase_chemotype", "redox_cycler", "chelator", "dye_like") if out[c]]
    if pains: cats.append("PAINS")
    if brenk: cats.append("Brenk")
    if out["aggregator_risk"]: cats.append("aggregator_risk")
    out["flag_categories"] = ";".join(cats); out["logP"] = round(logp, 2)
    high = score >= 6 or bool(pains) or any(out[c] for c in ("luciferase_chemotype", "michael_acceptor", "redox_cycler", "thiol_reactive", "dye_like"))
    out["adpglo_verdict"] = "HIGH_RISK" if high else ("CAUTION" if score >= 1 else "CLEAN")
    return out
SELFTEST = [  # (name, smiles, flag that MUST be raised)  and negatives that must stay clean for that flag
 ("coumarin", "O=c1ccc2ccccc2o1", "coumarin"), ("warfarin (4-hydroxycoumarin)", "CC(=O)CC(c1ccccc1)C1=C(O)c2ccccc2OC1=O", "coumarin"), ("chromone", "O=c1ccoc2ccccc12", "coumarin"),
 ("acrylamide", "C=CC(=O)NC", "michael_acceptor"), ("chalcone", "O=C(C=Cc1ccccc1)c1ccccc1", "michael_acceptor"), ("maleimide", "O=C1C=CC(=O)N1C", "michael_acceptor"), ("vinyl sulfone", "C=CS(=O)(=O)C", "michael_acceptor"), ("nitroalkene", "C=C[N+](=O)[O-]", "michael_acceptor"),
 ("2-phenylbenzothiazole", "c1ccc(-c2nc3ccccc3s2)cc1", "luciferase_chemotype"), ("PTC124 (diaryl oxadiazole)", "OC(=O)c1cccc(c1)-c1nc(no1)-c1ccccc1F", "luciferase_chemotype"), ("resveratrol", "Oc1ccc(C=Cc2cc(O)cc(O)c2)cc1", "luciferase_chemotype"),
 ("benzoquinone", "O=C1C=CC(=O)C=C1", "redox_cycler"), ("catechol", "Oc1ccccc1O", "redox_cycler"), ("8-hydroxyquinoline", "Oc1cccc2cccnc12", "chelator"), ("hydroxamic acid", "CC(=O)NO", "chelator"),
 ("thiol", "CCS", "thiol_reactive"), ("azobenzene", "c1ccccc1N=Nc1ccccc1", "dye_like"), ("aldehyde", "CC=O", "reactive"), ("alpha-chloroketone", "CC(=O)CCl", "reactive")]
NEGATIVE = [("benzene", "c1ccccc1"), ("ethanol", "CCO"), ("acetanilide", "CC(=O)Nc1ccccc1"), ("N-methylpiperidine", "CN1CCCCC1"), ("phenyl sulfonamide", "NS(=O)(=O)c1ccccc1"), ("benzoic acid", "OC(=O)c1ccccc1")]
def selftest():
    bad = 0
    for n, s, f in SELFTEST:
        r = flags(Chem.MolFromSmiles(s)); ok = bool(r[f]); bad += not ok; print(("OK   " if ok else "MISS ") + f"{n:32s} expected flag '{f}': {r[f] or 'NOT RAISED'}")
    for n, s in NEGATIVE:
        r = flags(Chem.MolFromSmiles(s)); ok = r["adpglo_verdict"] == "CLEAN"; bad += not ok; print(("OK   " if ok else "FALSE") + f"{n:32s} must be CLEAN: {r['adpglo_verdict']} {r['flag_categories']}")
    print("SELFTEST", "PASS" if bad == 0 else f"FAIL ({bad})"); return bad
if __name__ == "__main__":
    if sys.argv[1] == "--selftest": sys.exit(1 if selftest() else 0)
    rows = list(csv.DictReader(open(sys.argv[1]))); out = []
    for r in rows:
        m = Chem.MolFromSmiles(r["parent_neutral_smiles"]); f = flags(m); f["ligand_id"] = r["ligand_id"]; out.append(f)
    cols = ["ligand_id", "adpglo_verdict", "adpglo_risk_score", "flag_categories", "pains", "brenk", "nih", "michael_acceptor", "reactive", "thiol_reactive", "coumarin", "luciferase_chemotype", "redox_cycler", "chelator", "dye_like", "aggregator_risk", "large_fused_aromatic_ge4", "unusual_elements", "logP"]
    w = csv.DictWriter(open(sys.argv[2], "w", newline=""), fieldnames=cols, extrasaction="ignore"); w.writeheader(); w.writerows(out)
    v = collections.Counter(x["adpglo_verdict"] for x in out); print(f"{len(out)} compounds flagged: {dict(v)}")
    for c in ("pains", "brenk", "michael_acceptor", "coumarin", "luciferase_chemotype", "redox_cycler", "chelator", "thiol_reactive", "reactive", "dye_like"): print(f"  {c}: {sum(1 for x in out if x[c])}")
    print(f"  aggregator_risk: {sum(x['aggregator_risk'] for x in out)} | large fused aromatic (>=4 rings): {sum(x['large_fused_aromatic_ge4'] for x in out)} | unusual elements: {sum(1 for x in out if x['unusual_elements'])}")
