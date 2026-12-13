"""Minimal SMILES graph parser + charge-sanity classifier (no RDKit available in this sandbox).

Scope is deliberately narrow: it only needs element, aromatic flag, formal charge, explicit-H count and
bond orders so that charged atoms can be classified by their neighbours. It is NOT a general toolkit.
Heavy-atom indices follow SMILES order with explicit [H] atoms skipped (this matches RDKit's numbering
after sanitisation, which is what the MolGpKa 'sites' indices refer to).
"""
import re

BRACKET = re.compile(
    r"\[(?P<iso>\d+)?(?P<sym>[A-Z][a-z]?|[a-z]{1,2}|\*)(?P<chir>@{1,2}(?:TH\d|AL\d|SP\d|TB\d+|OH\d+)?)?"
    r"(?P<h>H\d*)?(?P<chg>\+\d+|-\d+|\++|-+)?(?::\d+)?\]")
ORGANIC = re.compile(r"Cl|Br|[BCNOPSFI]|[bcnops]|\*")
BOND = {'-': 1, '=': 2, '#': 3, '$': 4, ':': 1.5}


class Mol:
    def __init__(self):
        self.el = []        # element symbol (capitalised)
        self.arom = []
        self.chg = []
        self.hexp = []      # explicit H count for bracket atoms, None for organic-subset atoms
        self.adj = []       # list of dict {nbr: order}
        self.hidden_h = []  # explicit [H] atoms attached (count) -> folded into hexp

    def add_atom(self, el, arom, chg, hexp):
        self.el.append(el); self.arom.append(arom); self.chg.append(chg); self.hexp.append(hexp); self.adj.append({})
        return len(self.el) - 1

    def bond(self, i, j, order):
        self.adj[i][j] = order; self.adj[j][i] = order

    def n(self):
        return len(self.el)

    # ---- helpers
    def nbrs(self, i):
        return list(self.adj[i].keys())

    def has_double(self, i, to=None):
        """atom i has a double bond to an atom whose element is in `to` (or any if None)"""
        for j, o in self.adj[i].items():
            if o == 2 and (to is None or self.el[j] in to):
                return True
        return False

    def degree(self, i):
        return len(self.adj[i])


def parse(smi):
    m = Mol()
    i = 0
    prev = None
    stack = []
    pending = None
    rings = {}
    carry_h = 0      # explicit [H] atoms seen before any heavy atom (e.g. '[H]/N=C...') -> next atom
    while i < len(smi):
        c = smi[i]
        if c == '(':
            stack.append(prev); i += 1; continue
        if c == ')':
            prev = stack.pop(); i += 1; continue
        if c == '.':
            prev = None; pending = None; i += 1; continue
        if c in BOND:
            pending = BOND[c]; i += 1; continue
        if c in '/\\':
            i += 1; continue
        if c.isdigit() or c == '%':
            if c == '%':
                n = int(smi[i + 1:i + 3]); i += 3
            else:
                n = int(c); i += 1
            if n in rings:
                j, bo = rings.pop(n)
                order = pending or bo or (1.5 if (m.arom[prev] and m.arom[j]) else 1)
                m.bond(prev, j, order if order != 1.5 else 1.5)
                pending = None
            else:
                rings[n] = (prev, pending); pending = None
            continue
        # atom
        if c == '[':
            mt = BRACKET.match(smi, i)
            if not mt:
                raise ValueError(f"bad bracket atom at {i} in {smi}")
            sym = mt.group('sym'); arom = sym[0].islower()
            el = sym.capitalize() if arom else sym
            hs = mt.group('h')
            hcount = 0 if hs is None else (1 if hs == 'H' else int(hs[1:]))
            chg = mt.group('chg')
            if chg is None:
                q = 0
            elif chg[0] in '+-' and len(chg) > 1 and chg[1:].isdigit():
                q = int(chg)
            else:
                q = len(chg) if chg[0] == '+' else -len(chg)
            i = mt.end()
            if el == 'H' and q == 0:
                # explicit hydrogen atom: fold into the heavy neighbour's explicit-H count
                if prev is not None:
                    m.hexp[prev] = (m.hexp[prev] or 0) + 1
                else:
                    carry_h += 1
                pending = None
                continue   # keep prev unchanged
            idx = m.add_atom(el, arom, q, hcount)
            if carry_h:
                m.hexp[idx] += carry_h; carry_h = 0
        else:
            mt = ORGANIC.match(smi, i)
            if not mt:
                raise ValueError(f"bad atom at {i} in {smi!r}")
            sym = mt.group(0); arom = sym[0].islower() and sym != '*'
            el = sym.capitalize() if arom else sym
            i = mt.end()
            idx = m.add_atom(el, arom, 0, None)
            if carry_h:
                m.hexp[idx] = carry_h; carry_h = 0
        if prev is not None:
            order = pending or (1.5 if (m.arom[prev] and m.arom[idx]) else 1)
            m.bond(prev, idx, order)
        pending = None
        prev = idx
    return m


# ------------------------------------------------------------------ classification
def _acyl_like(m, c):
    """carbon/sulfur/phosphorus `c` carries a double bond to O or S (carbonyl, thiocarbonyl, sulfonyl...)"""
    return m.el[c] in ('C', 'S', 'P') and m.has_double(c, ('O', 'S'))


def classify_cations(m):
    """yield (atom_idx, class) for every positively charged atom that is not part of nitro/N-oxide/azide"""
    out = []
    for a in range(m.n()):
        if m.chg[a] <= 0 or m.el[a] != 'N':
            continue
        nb = m.nbrs(a)
        if any(m.chg[j] < 0 for j in nb):
            out.append((a, 'internal salt (nitro/N-oxide/azide)')); continue
        if m.arom[a]:
            out.append((a, 'aromatic N-H+ (pyridinium/imidazolium type)')); continue
        dbl = [j for j, o in m.adj[a].items() if o == 2]
        if dbl:
            out.append((a, 'iminium/amidinium (=N+)')); continue
        # N+ with only single bonds: pick the most damning class among its neighbours
        found = set()
        for j in nb:
            if m.el[j] in ('C', 'S', 'P') and _acyl_like(m, j):
                found.add('N+ on amide/thioamide/urea/carbamate/sulfonamide N')
            if m.el[j] in ('N', 'O'):
                found.add('N+ on N/O (hydrazine/hydroxylamine)')
            if m.el[j] == 'C' and m.has_double(j, ('N',)):
                found.add('N+ single-bonded to C=N (amidine amino N)')
            if m.el[j] == 'C' and m.has_double(j, ('C',)) and not m.arom[j]:
                found.add('N+ on enamine N')
            if m.el[j] == 'C' and any(o == 3 for o in m.adj[j].values()):
                found.add('N+ on cyanamide / nitrile-adjacent')
            if m.arom[j]:
                found.add('N+ attached to aromatic ring (anilinium type)')
        order = ['N+ on amide/thioamide/urea/carbamate/sulfonamide N', 'N+ on N/O (hydrazine/hydroxylamine)',
                 'N+ single-bonded to C=N (amidine amino N)', 'N+ on enamine N', 'N+ on cyanamide / nitrile-adjacent',
                 'N+ attached to aromatic ring (anilinium type)']
        out.append((a, next((k for k in order if k in found), 'aliphatic ammonium')))
    return out


def classify_anions(m):
    out = []
    for a in range(m.n()):
        if m.chg[a] >= 0:
            continue
        nb = m.nbrs(a)
        e = m.el[a]
        if any(m.chg[j] > 0 for j in nb) and e == 'O':
            out.append((a, 'internal salt (nitro/N-oxide)')); continue
        if e == 'O':
            j = nb[0] if nb else None
            if j is None:
                out.append((a, 'O- (isolated)')); continue
            if m.el[j] == 'C' and m.has_double(j, ('O',)) and not m.arom[j]:
                out.append((a, 'carboxylate')); continue
            if m.el[j] in ('S', 'P'):
                out.append((a, 'sulfonate/phosphonate')); continue
            if m.arom[j]:
                out.append((a, 'phenolate / hydroxy-heteroaryl O-')); continue
            if m.el[j] == 'C' and m.has_double(j, ('C',)):
                out.append((a, 'enolate (O- on C=C)')); continue
            if m.el[j] == 'N':
                out.append((a, 'hydroxamate/N-O-')); continue
            out.append((a, 'O- other')); continue
        if e == 'N':
            if m.arom[a]:
                out.append((a, 'azolate n- (tetrazole/triazole/imidazole/pyrazole etc.)')); continue
            sulf = any(m.el[j] == 'S' and m.has_double(j, ('O',)) for j in nb)
            acyl = any(m.el[j] == 'C' and m.has_double(j, ('O', 'S')) for j in nb)
            if sulf and acyl:
                out.append((a, 'N- acylsulfonamide')); continue
            if sulf:
                out.append((a, 'N- sulfonamide')); continue
            nacyl = sum(1 for j in nb if m.el[j] == 'C' and m.has_double(j, ('O', 'S')))
            if nacyl >= 2:
                out.append((a, 'N- imide')); continue
            if nacyl == 1:
                out.append((a, 'N- amide/hydrazide (no 2nd EWG)')); continue
            if any(m.arom[j] for j in nb):
                out.append((a, 'N- on aryl/heteroaryl (non-sulfonyl)')); continue
            out.append((a, 'N- other')); continue
        if e == 'S':
            out.append((a, 'thiolate S-')); continue
        if e == 'C':
            out.append((a, 'CARBANION')); continue
        out.append((a, f'{e}- other'))
    return out


def neutral_acids(m):
    """acidic groups left in the neutral form (should be ionised at pH 7.4 if pKa < ~6)"""
    out = []
    for a in range(m.n()):
        if m.chg[a] != 0:
            continue
        e = m.el[a]; nb = m.nbrs(a)
        if e == 'O' and len(nb) == 1 and m.adj[a][nb[0]] == 1 and (m.hexp[a] in (None, 0, 1)):
            j = nb[0]
            if m.el[j] == 'C' and not m.arom[j] and m.has_double(j, ('O',)):
                out.append((a, 'neutral COOH'))
            elif m.el[j] in ('S', 'P') and m.has_double(j, ('O',)):
                out.append((a, 'neutral sulfonic/phosphonic acid'))
        if e == 'N' and not m.arom[a] and len(nb) == 2 and (m.hexp[a] in (None, 1)) and m.chg[a] == 0:
            sulf = [j for j in nb if m.el[j] == 'S' and m.has_double(j, ('O',))]
            acyl = [j for j in nb if m.el[j] == 'C' and m.has_double(j, ('O',))]
            if sulf and acyl:
                out.append((a, 'neutral acylsulfonamide / sulfonylurea NH'))
    # tetrazole NH: 5-ring with 4 aromatic N and 1 aromatic C
    seen = set()
    for a in range(m.n()):
        if m.el[a] == 'N' and m.arom[a] and (m.hexp[a] or 0) >= 1 and m.chg[a] == 0:
            ring = _five_ring(m, a)
            if ring and sum(1 for x in ring if m.el[x] == 'N') == 4 and tuple(sorted(ring)) not in seen:
                seen.add(tuple(sorted(ring)))
                out.append((a, 'neutral tetrazole NH'))
    return out


def _five_ring(m, a):
    # find a 5-cycle through atom a using only aromatic atoms
    def dfs(path):
        cur = path[-1]
        if len(path) == 5:
            return path if a in m.adj[cur] else None
        for j in m.adj[cur]:
            if j not in path and m.arom[j]:
                r = dfs(path + [j])
                if r:
                    return r
        return None
    return dfs([a])


def plain_amines_neutral(m):
    """neutral sp3 amines whose substituents are all sp3 carbon (no aryl/acyl/hetero): classic strong bases"""
    out = []
    for a in range(m.n()):
        if m.el[a] != 'N' or m.chg[a] != 0 or m.arom[a] or m.degree(a) == 0:
            continue
        if any(o != 1 for o in m.adj[a].values()):
            continue
        ok = True
        for j in m.nbrs(a):
            if m.el[j] != 'C' or m.arom[j]:
                ok = False; break
            if any(o != 1 for o in m.adj[j].values()):   # alpha carbon sp2/sp (C=O, C=C, C#N, C=N)
                ok = False; break
        if ok:
            out.append(a)
    return out


def strong_amidines_neutral(m):
    """neutral non-aromatic amidine/guanidine whose N substituents are only H/alkyl (pKa ~11-13)"""
    out = []
    for c in range(m.n()):
        if m.el[c] != 'C' or m.arom[c]:
            continue
        imines = [j for j, o in m.adj[c].items() if o == 2 and m.el[j] == 'N' and m.chg[j] == 0]
        amines = [j for j, o in m.adj[c].items() if o == 1 and m.el[j] == 'N' and m.chg[j] == 0]
        if len(imines) != 1 or len(amines) < 1:
            continue
        good = True
        for n_ in imines + amines:
            for j, o in m.adj[n_].items():
                if j == c:
                    continue
                if m.arom[j] or m.el[j] in ('N', 'O', 'S') or (m.el[j] == 'C' and any(oo != 1 for oo in m.adj[j].values())):
                    good = False
        if good:
            out.append(c)
    return out
