#!/usr/bin/env python3
"""One protonation state per compound at pH 7.4 from transparent functional-group rules (estimated pKa).
Input: neutral parent molecule. Output: charged molecule + list of rules fired + borderline flags.
pKa values are textbook/approximate aqueous values; every decision is logged so it can be audited."""
from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize
PH = 7.4
BORDER = 1.0          # |pKa - pH| < 1.0  -> flagged borderline

def S(s): 
    m = Chem.MolFromSmarts(s); assert m is not None, s; return m

# ---- acids: (name, SMARTS with the acidic atom as FIRST atom, pKa)
ACIDS = [
 ("carboxylic acid", "[OX2H1][CX3]=O", 4.5),
 ("sulfonic acid", "[OX2H1]S(=O)(=O)", -1.0),
 ("phosphonic/phosphoric acid (1st)", "[OX2H1]P(=O)", 2.0),
 ("acyl-sulfonamide", "[NX3H1](C=O)S(=O)(=O)", 4.5),
 ("sulfonylurea", "[NX3H1](C(=O)N)S(=O)(=O)", 5.5),
 ("tetrazole NH", "[nH1;r5]1nnn[c]1", 4.9),
 ("tetrazole NH (tautomer)", "[nH1;r5]1[c]nnn1", 4.9),
]
# acids that stay neutral but are flagged (pKa within ~1.5 of 7.4 or uncertain)
ACID_WATCH = [
 ("N-heteroaryl sulfonamide NH (pKa ~6-8)", "[NX3H1]([a;$(a:n),$(a:[n,s,o])])S(=O)(=O)"),
 ("nitro-phenol (pKa ~4-8)", "[OX2H1]c1ccc([N+](=O)[O-])cc1"),
 ("ortho nitro-phenol", "[OX2H1]c:c[N+](=O)[O-]"),
 ("hydroxamic acid (pKa ~9)", "[OX2H1]N[CX3]=O"),
 ("1,3-dicarbonyl / enol (pKa 8-10)", "[OX2H1]C=CC=O"),
 ("thiophenol (pKa ~6.6)", "[SX2H1]c"),
 ("acyl-oxadiazolone / thiazolidinedione (pKa 6-7)", "[NX3H1]1C(=O)[O,S]C(=O)*1"),
]
# ---- bases
# strong amidine/guanidine (non-acylated, non-aromatic C)
AMIDINE = S("[NX3;!$(N-C=O);!$(N-S(=O)=O);!$(N-a)]-[CX3;!a;!$(C-[#8,#16])](=[NX2;!$(N-C=O);!$(N-S(=O)=O);!$(N-a);!$(N-[#7,#8])])")
AMINE = S("[NX3;H0,H1,H2;+0;!a;!$(N-a);!$(N-[C,S,P]=[O,S,N]);!$(N-[#7,#8,#16]);!$(N-C#N);!$(N-[CX3]=[CX3]);!$(N-[CX3]=[NX2]);!$(N-C-[CX3]#N)]")
AMINOPYRIDINE4 = S("[nX2;r6;!$(n-[#8])]1:c:c:c(-[NX3;!$(N-C=O);!$(N-S(=O)=O);!$(N(-a)-a)]):c:c1")   # 4-(alkyl)amino-pyridine; N-aryl amino (anilino) excluded
WEAK_AROM = [("2-aminopyridine/aminoazine (pKa ~5-7)", "[nX2;r6]:c-[NX3;H2,H1;!$(N-C=O);!$(N-S(=O)=O)]"),
             ("imidazole/benzimidazole (pKa 5.5-7.5)", "[nX2;r5]1:c:[nX3;r5]:c:c1"),
             ("2-aminothiazole/oxazole (pKa ~5)", "[nX2;r5]:c(-[NX3;H2,H1]):[s,o]")]

def amine_pka(mol, idx):
    a = mol.GetAtomWithIdx(idx); h = a.GetTotalNumHs()
    base = {2: 10.4, 1: 10.6, 0: 9.8}.get(h, 9.8)
    why = [f"base {base} ({['tertiary','secondary','primary'][h] if h<3 else '?'})"]
    pka = base
    seen_beta = set()
    for n1 in a.GetNeighbors():                       # alpha carbons
        if n1.GetAtomicNum() != 6: continue
        # benzylic / allylic-type EWG on alpha carbon
        for n2 in n1.GetNeighbors():
            if n2.GetIdx() == idx: continue
            sym = n2.GetAtomicNum()
            if n2.GetIsAromatic() and n2.GetAtomicNum() == 6:
                pka -= 1.0; why.append("benzylic -1.0")
            elif n2.GetAtomicNum() == 6:
                # carbonyl / nitrile / CF at beta carbon
                for b in n2.GetBonds():
                    o = b.GetOtherAtom(n2)
                    if o.GetIdx() in (n1.GetIdx(), idx): continue
                    if b.GetBondTypeAsDouble() == 2 and o.GetAtomicNum() in (8, 16) and n2.GetAtomicNum()==6:
                        if ("carbonyl", n2.GetIdx()) not in seen_beta:
                            pka -= 2.0; why.append("alpha-carbonyl -2.0"); seen_beta.add(("carbonyl", n2.GetIdx()))
                    elif b.GetBondTypeAsDouble() == 3 and o.GetAtomicNum() == 7:
                        pka -= 4.5; why.append("alpha-nitrile -4.5")
                    elif o.GetAtomicNum() == 9:
                        pka -= 1.7; why.append("beta-F -1.7")
                    elif o.GetAtomicNum() in (8,) and b.GetBondTypeAsDouble()==1:
                        pka -= 1.2; why.append("beta-O -1.2")
                    elif o.GetAtomicNum() == 7 and o.GetIdx()!=idx:
                        # beta nitrogen: acyl/sulfonyl/aryl N lowers more than amine N
                        acyl = any(nb.GetAtomicNum() in (6,16) and any(bb.GetBondTypeAsDouble()==2 and bb.GetOtherAtom(nb).GetAtomicNum() in (8,16) for bb in nb.GetBonds()) for nb in o.GetNeighbors() if nb.GetIdx()!=n2.GetIdx())
                        aryl = any(nb.GetIsAromatic() for nb in o.GetNeighbors())
                        if acyl: pka -= 1.3; why.append("beta-N(acyl/sulfonyl) -1.3 per path")
                        elif aryl: pka -= 0.75; why.append("beta-N(aryl) -0.75 per path")
                        else: pka -= 0.4; why.append("beta-N(amine) -0.4 per path")
            elif n2.GetAtomicNum() == 8: pka -= 1.2; why.append("beta-O -1.2")
            elif n2.GetAtomicNum() == 7 and n2.GetIdx()!=idx:
                acyl = any(any(bb.GetBondTypeAsDouble()==2 and bb.GetOtherAtom(nb).GetAtomicNum() in (8,16) for bb in nb.GetBonds()) for nb in n2.GetNeighbors() if nb.GetIdx()!=n1.GetIdx() and nb.GetAtomicNum() in (6,16))
                if acyl: pka -= 2.0; why.append("alpha-N(acyl) aminal -2.0")
    return pka, why

def neutral_parent(mol):
    frags = Chem.GetMolFrags(mol, asMols=True)
    mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    return rdMolStandardize.Uncharger().uncharge(mol)

def assign(parent):
    """returns (charged mol, fired [(group, atom, pKa, decision)], flags[list], net charge)"""
    m = Chem.RWMol(parent); fired = []; flags = []
    pending = []   # (atom idx, kind, pKa, name)
    # acids
    used = set()
    for name, sma, pka in ACIDS:
        for match in parent.GetSubstructMatches(S(sma)):
            ai = match[0]
            if ai in used: continue
            used.add(ai); pending.append((ai, "acid", pka, name))
    for name, sma in ACID_WATCH:
        if parent.HasSubstructMatch(S(sma)): flags.append("watch: " + name)
    # bases
    bases = []
    amid = set()
    seen_c = set()
    for match in parent.GetSubstructMatches(AMIDINE):
        c = match[1]; n_imine = match[2]; amid.update(match)
        if c in seen_c: continue          # one protonation per amidine/guanidine carbon
        seen_c.add(c)
        bases.append((n_imine, "amidine/guanidine", 11.5, "amidine/guanidine (imine N)"))
    amid_n = set(amid)
    for (idx,) in parent.GetSubstructMatches(AMINE):
        if idx in amid_n: continue
        p, why = amine_pka(parent, idx); bases.append((idx, "amine", p, "aliphatic amine: " + "; ".join(why)))
    for match in parent.GetSubstructMatches(AMINOPYRIDINE4):
        bases.append((match[0], "aminopyridine4", 9.0, "4-aminopyridine-type ring N"))
    for name, sma in WEAK_AROM:
        if parent.HasSubstructMatch(S(sma)): flags.append("watch: " + name)
    # decide bases: strongest first, later sites within 3 bonds of an already-protonated site lose 3 pK units
    bases.sort(key=lambda x: -x[2]); chosen = []
    dm = Chem.GetDistanceMatrix(parent)
    for idx, kind, pka, name in bases:
        adj = pka
        for c in chosen:
            if dm[idx][c] <= 3: adj -= 3.0
        if adj >= PH:
            chosen.append(idx); pending.append((idx, "base", adj, name + (f" (pKa lowered by nearby + charge to {adj:.1f})" if adj != pka else "")))
            if abs(adj - PH) < BORDER: flags.append(f"BORDERLINE base pKa~{adj:.1f}: {name[:40]}")
        else:
            if abs(adj - PH) < BORDER + 1.0: flags.append(f"neutral base pKa~{adj:.1f} (not protonated): {name[:50]}")
    for ai, kind, pka, name in pending:
        a = m.GetAtomWithIdx(ai)
        if kind == "acid":
            a.SetFormalCharge(-1); a.SetNumExplicitHs(max(0, a.GetTotalNumHs() - 1)); a.SetNoImplicit(True)
            fired.append((name, ai, pka, "deprotonated"))
        else:
            a.SetFormalCharge(a.GetFormalCharge() + 1); a.SetNumExplicitHs(a.GetTotalNumHs() + 1); a.SetNoImplicit(True)
            fired.append((name, ai, round(pka, 1), "protonated"))
            if kind == "base" and abs(pka - PH) < BORDER and not any("BORDERLINE" in f and name[:40] in f for f in flags):
                flags.append(f"BORDERLINE base pKa~{pka:.1f}: {name[:40]}")
    out = m.GetMol(); Chem.SanitizeMol(out)
    return out, fired, flags, Chem.GetFormalCharge(out)
