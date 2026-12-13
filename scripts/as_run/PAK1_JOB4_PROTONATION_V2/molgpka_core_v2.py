"""Thin wrapper around the published MolGpKa code (Pan et al., J. Chem. Inf. Model. 2021, 61, 3159).
pKa values come ONLY from MolGpKa's pretrained models. Our code adds one transparent rule and bookkeeping:
   base site  -> protonated   if predicted pKa >  pH      acid site -> deprotonated if predicted pKa < pH
   (pH = 7.4; sites within +-1.0 pH unit are reported as BORDERLINE; each site is judged independently)"""
import sys, os
MG = "/root/molgpka/MolGpKa/src"
sys.path.insert(0, MG); os.chdir(MG)                 # MolGpKa locates utils/ and models/ relative to this folder
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
from rdkit.Chem.MolStandardize import rdMolStandardize
from predict_pka import predict_for_protonate
from protonate import modify_mol, get_pKa_data
PH, BORDER = 7.4, 1.0
# DOCUMENTED EXCEPTION (found by our own smoke tests: MolGpKa leaves benzamidine, metformin, pentamidine and 4-aminopyridine neutral):
# amidines/guanidines (pKa ~11-13) and 4-aminopyridines (pKa ~9) are protonated at pH 7.4 by textbook chemistry.
# One protonation per amidine/guanidine carbon; further sites within 4 bonds of an already protonated site are skipped (biguanides protonate once).
AMIDINE = Chem.MolFromSmarts("[NX3;!$(N-C=O);!$(N-S(=O)=O);!$(N-a)]-[CX3;!a;!$(C-[#8,#16])](=[NX2;!$(N-C=O);!$(N-S(=O)=O);!$(N-a);!$(N-[#7,#8])])")
AMINOPYR4 = Chem.MolFromSmarts("[nX2;r6;!$(n-[#8])]1:c:c:c(-[NX3;!$(N-C=O);!$(N-S(=O)=O);!$(N(-a)-a)]):c:c1")
# DOCUMENTED VETOES on impossible MolGpKa outputs (found by the stage-2 checks on the full library):
#  (1) no carbon acids (MolGpKa gave a C-H next to a carbonyl pKa < 7.4 in 2 compounds; real pKa ~15-20)
#  (2) no protonation of N bonded to an aromatic atom, C=O/C=S, S=O or a vinyl C (anilines, amides, thioamides, sulfonamides, enamines; pKa < 5)
#      (MolGpKa gave 7.6-8.4 to thioamide N and to the aryl N of N-aryl-piperazines in 9 compounds)
#  (3) coupling: a basic site within 3 bonds of an already protonated, stronger site loses 3 pK units (piperazine: 9.7 then 5.6)
# --- v2 RULES (added 2026-10-14; each is documented and applied to the WHOLE library) ---
#  (4) aromatic ring N-H acids (lactam/thione, azole, indole) are ionised only if MolGpKa predicts pKa < ACID_NH_MAX (confidently acidic);
#      pyrrole/indole-type N-H (a 5-ring with a single heteroatom, real pKa >= 15) is never ionised.
#  (5) an N-aryl amidine imine N (dibenzodiazepine-type) competes with an aliphatic amine within IMINE_WINDOW pK units: the proton goes to the aliphatic amine
#      (Karpov 2015: the charged amine of compound 11 makes the salt bridge to Glu315).
ACID_NH_MAX, IMINE_WINDOW = 6.4, 1.0
IMINE = Chem.MolFromSmarts("[NX2;$(N(-a)=[CX3]-[NX3])]")
VETO_B = Chem.MolFromSmarts("[NX3;!$(N-[#6]=[NX2]);$(N-a),$(N-[#6,#16]=[O,S]),$(N-S(=O)=O),$(N-[CX3]=[CX3])]")
def _apply_vetoes(mc, stable, ph):
    D = Chem.GetDistanceMatrix(mc); veto_atoms = {mt[0] for mt in mc.GetSubstructMatches(VETO_B)}
    out, vet, chosen = [], [], []
    for i, p, k in stable:
        if k == "A":
            at = mc.GetAtomWithIdx(i)
            if at.GetSymbol() == "C": vet.append(("carbon acid", i, round(p, 2)))
            elif at.GetSymbol() == "N" and at.GetIsAromatic():
                ri = mc.GetRingInfo()
                pyrrole = any(len(r) == 5 and sum(1 for x in r if mc.GetAtomWithIdx(x).GetSymbol() != "C") == 1 for r in ri.AtomRings() if i in r)
                if pyrrole: vet.append(("v2 pyrrole/indole-type N-H is not acidic", i, round(p, 2)))
                elif p >= ACID_NH_MAX: vet.append(("v2 aromatic N-H acid not confidently acidic (pKa >= %.1f)" % ACID_NH_MAX, i, round(p, 2)))
                else: out.append((i, p, k))
            else: out.append((i, p, k))
    for i, p, k in sorted([s for s in stable if s[2] == "B"], key=lambda s: -s[1]):
        if i in veto_atoms: vet.append(("non-basic N (aryl/acyl/thioacyl/sulfonyl/enamine)", i, round(p, 2))); continue
        if p - (3.0 if any(D[i][j] <= 3 for j, _, _ in chosen) else 0.0) > ph: chosen.append((i, p, k)); out.append((i, p, k))
        else: vet.append(("coupling: stronger basic site within 3 bonds already protonated", i, round(p, 2)))
    imine = {mt[0] for mt in mc.GetSubstructMatches(IMINE)}
    for i, p, k in list(chosen):
        if i not in imine: continue
        cand = [(float(a.GetPropsAsDict()["pKa"]), a.GetIdx()) for a in mc.GetAtoms()
                if a.GetPropsAsDict().get("ionization") == "B" and a.GetSymbol() == "N" and not a.GetIsAromatic() and a.GetIdx() not in imine
                and a.GetIdx() not in veto_atoms and a.GetIdx() not in {c[0] for c in chosen} and float(a.GetPropsAsDict()["pKa"]) >= p - IMINE_WINDOW]
        if cand:
            pj, j = max(cand)
            out = [o for o in out if o[0] != i] + [(j, pj, "B")]; chosen = [c for c in chosen if c[0] != i] + [(j, pj, "B")]
            vet.append(("moved: N-aryl amidine imine N -> aliphatic amine N%d (pKa %.2f) within %.1f pK" % (j, pj, IMINE_WINDOW), i, round(p, 2)))
    return out, vet
def _exceptions(m):
    """m: RWMol without explicit H atoms. returns list of (kind, atom idx) to protonate."""
    out, seen_c = [], set()
    for mt in m.GetSubstructMatches(AMIDINE):
        if mt[1] in seen_c: continue
        seen_c.add(mt[1]); out.append(("amidine/guanidine", mt[2]))
    for mt in m.GetSubstructMatches(AMINOPYR4): out.append(("4-aminopyridine-type", mt[0]))
    keep, D = [], Chem.GetDistanceMatrix(m)
    for k, i in out:
        if m.GetAtomWithIdx(i).GetFormalCharge() > 0: continue            # MolGpKa already protonated it
        if any(D[i][j] <= 4 for _, j in keep): continue
        keep.append((k, i))
    return keep

def _canon_neutral(m):
    return Chem.MolToSmiles(rdMolStandardize.Uncharger().uncharge(Chem.RemoveHs(m)))

def one_state(smi, ph=PH, border=BORDER):
    omol = Chem.MolFromSmiles(smi)
    if omol is None: raise ValueError("unparsable SMILES")
    parent_canon = _canon_neutral(omol)
    base, acid, molh = predict_for_protonate(omol)       # MolGpKa: uncharge, add Hs, predict every ionizable site
    mc = modify_mol(molh, acid, base)                    # H-free molecule; ionizable atoms carry 'ionization' and 'pKa'
    stable, _ = get_pKa_data(mc, ph, 0.0)                # sites strictly on the ionized side of pH
    stable, vetoes = _apply_vetoes(mc, stable, ph)       # documented vetoes + coupling (see above)
    _, near = get_pKa_data(mc, ph, border)               # sites within +-border of pH
    sites = []
    for at in mc.GetAtoms():
        p = at.GetPropsAsDict()
        if p.get("ionization") in ("A", "B"):
            sites.append((at.GetIdx(), at.GetSymbol(), p["ionization"], round(float(p["pKa"]), 2)))
    new = Chem.RWMol(mc)
    for idx, pka, kind in stable:
        a = new.GetAtomWithIdx(idx); h = a.GetTotalNumHs()
        if kind == "B": a.SetFormalCharge(a.GetFormalCharge() + 1); a.SetNumExplicitHs(h + 1)
        else:           a.SetFormalCharge(a.GetFormalCharge() - 1); a.SetNumExplicitHs(max(0, h - 1))
        a.SetNoImplicit(True)
    m0 = new.GetMol(); m0.UpdatePropertyCache(strict=False)
    m0 = Chem.RemoveHs(m0, sanitize=False); Chem.SanitizeMol(m0)   # drops explicit H atoms (C=N-H imine geometry); H counts are kept; ring info needed for SMARTS
    new = Chem.RWMol(m0); exc = _exceptions(new); overrides = []
    for kind, i in exc:
        a = new.GetAtomWithIdx(i); a.SetFormalCharge(a.GetFormalCharge() + 1); a.SetNumExplicitHs(a.GetTotalNumHs() + 1); a.SetNoImplicit(True)
        overrides.append((kind, i))
    m = new.GetMol(); Chem.SanitizeMol(m)
    final = Chem.MolToSmiles(m)
    return dict(final_smiles=final, net_charge=Chem.GetFormalCharge(m), sites=sites,
                n_ionized=len(stable) + len(overrides), n_borderline=len(near), overrides=overrides, vetoes=vetoes,
                roundtrip_ok=(_canon_neutral(m) == parent_canon))   # neutralizing the result must give back the parent exactly
