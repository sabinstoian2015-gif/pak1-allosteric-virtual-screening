"""RDKit-free helpers used by build_best_score_ranking.py (numpy only).

  * kekulize / implicit hydrogens for the SMILES graphs of minismiles.py
  * heavy-atom graph of a docked pdbqt pose (distance based) and an exact graph isomorphism SMILES <-> pose
  * V2000 molblock writer

Nothing here is a general cheminformatics toolkit: it covers what the 6,996 library SMILES need and fails loudly
(returns None / raises) when a molecule is outside that, so the caller can count and report the failures.
"""
import numpy as np

# ---------------------------------------------------------------- valence model
NORMAL_VALENCE = {'B': (3,), 'C': (4,), 'N': (3, 5), 'O': (2,), 'P': (3, 5), 'S': (2, 4, 6), 'F': (1,), 'Cl': (1,), 'Br': (1,), 'I': (1,),
                  'Si': (4,), 'Se': (2, 4, 6)}
GROUP15_17 = {'N', 'O', 'P', 'S', 'F', 'Cl', 'Br', 'I', 'Se'}
AW = {'H': 1.008, 'B': 10.811, 'C': 12.011, 'N': 14.007, 'O': 15.999, 'F': 18.998, 'Si': 28.086, 'P': 30.974, 'S': 32.065, 'Cl': 35.453,
      'Se': 78.96, 'Br': 79.904, 'I': 126.904}


def target_valence(el, chg):
    """bonding capacity (sum of bond orders + H) of an atom in the lowest normal state, shifted by the formal charge"""
    v = NORMAL_VALENCE[el][0]
    if el in GROUP15_17:
        return v + chg
    if el == 'B':
        return v - chg
    return v - abs(chg)


def kekulize(m):
    """Return (orders, nH) or None.
    orders: dict {(i, j): 1|2|3} with i < j (aromatic bonds resolved to single/double); nH: list of hydrogen counts per atom."""
    n = m.n()
    order = {}
    for i in range(n):
        for j, o in m.adj[i].items():
            if i < j:
                order[(i, j)] = o
    needy = [False] * n
    for i in range(n):
        if not m.arom[i]:
            continue
        sigma = len(m.adj[i])
        extra = sum(int(o) - 1 for o in m.adj[i].values() if o in (2, 3))
        t = target_valence(m.el[i], m.chg[i])
        h = m.hexp[i]
        val = sigma + extra + (h or 0)
        needy[i] = val < t
    # perfect matching of the needy atoms over aromatic (1.5) bonds
    nb = {i: [j for j, o in m.adj[i].items() if o == 1.5 and needy[j]] for i in range(n) if needy[i]}
    # the needy subgraph is small but not bipartite (odd rings): exact backtracking, most constrained atom first
    atoms = sorted(nb, key=lambda x: len(nb[x]))
    partner = {}

    def solve():
        free = [a for a in atoms if a not in partner]
        if not free:
            return True
        a = min(free, key=lambda x: sum(1 for y in nb[x] if y not in partner))
        for b in nb[a]:
            if b in partner:
                continue
            partner[a] = b; partner[b] = a
            if solve():
                return True
            del partner[a]; del partner[b]
        return False
    if not solve():
        return None
    for (i, j), o in list(order.items()):
        if o == 1.5:
            order[(i, j)] = 2 if partner.get(i) == j else 1
    # hydrogens
    nH = []
    for i in range(n):
        bsum = sum(order[(min(i, j), max(i, j))] for j in m.adj[i])
        if m.hexp[i] is not None:
            nH.append(m.hexp[i])
        else:
            el = m.el[i]
            if el not in NORMAL_VALENCE:
                nH.append(0); continue
            nH.append(next((v - bsum for v in NORMAL_VALENCE[el] if v >= bsum), 0))
    return order, nH


def formula_mass(m, nH):
    return sum(AW[m.el[i]] + nH[i] * AW['H'] for i in range(m.n()))


# ---------------------------------------------------------------- pdbqt pose
COV = {'C': 0.76, 'N': 0.71, 'O': 0.66, 'F': 0.57, 'S': 1.05, 'Cl': 1.02, 'Br': 1.20, 'I': 1.39, 'P': 1.07, 'B': 0.84, 'Si': 1.11}
EL = {'C': 'C', 'A': 'C', 'N': 'N', 'NA': 'N', 'NS': 'N', 'OA': 'O', 'OS': 'O', 'O': 'O', 'SA': 'S', 'S': 'S', 'F': 'F', 'Cl': 'Cl', 'CL': 'Cl',
      'Br': 'Br', 'BR': 'Br', 'I': 'I', 'P': 'P', 'B': 'B', 'Si': 'Si', 'SI': 'Si'}


def read_pose(path):
    """top model of a Uni-Dock pdbqt: (score, elements, xyz) of the heavy atoms"""
    score, el, xyz = None, [], []
    for l in open(path):
        if l.startswith('REMARK VINA RESULT') and score is None:
            score = float(l.split()[3])
        if l.startswith('ENDMDL'):
            break
        if l.startswith(('ATOM', 'HETATM')):
            t = l[77:79].strip() if len(l) > 77 else l.split()[-1]
            if t in ('HD', 'H', 'HS'):
                continue
            el.append(EL.get(t, t)); xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return score, el, np.array(xyz)


def pose_adjacency(el, X, tol=0.45):
    n = len(el)
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    adj = [set() for _ in range(n)]
    for i in range(n):
        ri = COV.get(el[i], 0.8)
        for j in range(i + 1, n):
            if D[i, j] < ri + COV.get(el[j], 0.8) + tol:
                adj[i].add(j); adj[j].add(i)
    return adj


# ---------------------------------------------------------------- graph isomorphism (element-labelled)
def _wl(adj, el, rounds, table):
    n = len(adj)
    col = [table.setdefault((el[i], len(adj[i])), len(table)) for i in range(n)]
    for _ in range(rounds):
        col = [table.setdefault((col[i], tuple(sorted(col[j] for j in adj[i]))), len(table)) for i in range(n)]
    return col


def find_isomorphism(adjA, elA, adjB, elB, rounds=5):
    """mapping list (A atom -> B atom) or None. adj: list of iterables of neighbour indices."""
    n = len(adjA)
    if n != len(adjB):
        return None
    adjA = [set(a) for a in adjA]; adjB = [set(a) for a in adjB]
    if sum(len(a) for a in adjA) != sum(len(a) for a in adjB):
        return None
    table = {}
    cA = _wl(adjA, elA, rounds, table); cB = _wl(adjB, elB, rounds, table)
    if sorted(cA) != sorted(cB):
        return None
    freq = {}
    for c in cA:
        freq[c] = freq.get(c, 0) + 1
    # visiting order: start at the rarest colour, then always an atom adjacent to the already ordered ones
    todo = set(range(n)); order = []
    while todo:
        start = min(todo, key=lambda a: (freq[cA[a]], a))
        frontier = [start]; todo.discard(start)
        while frontier:
            a = frontier.pop(0); order.append(a)
            for b in sorted(adjA[a], key=lambda x: (freq[cA[x]], x)):
                if b in todo:
                    todo.discard(b); frontier.append(b)
    mapping = [-1] * n; used = [False] * n
    bycol = {}
    for b in range(n):
        bycol.setdefault(cB[b], []).append(b)

    def rec(k):
        if k == n:
            return True
        a = order[k]
        mn = [mapping[x] for x in adjA[a] if mapping[x] >= 0]
        cands = (adjB[mn[0]] if mn else bycol[cA[a]])
        for b in sorted(cands):
            if used[b] or cB[b] != cA[a]:
                continue
            if any(mapping[x] not in adjB[b] for x in adjA[a] if mapping[x] >= 0):
                continue
            if sum(1 for y in adjB[b] if used[y]) != len(mn):
                continue
            mapping[a] = b; used[b] = True
            if rec(k + 1):
                return True
            mapping[a] = -1; used[b] = False
        return False
    import sys
    sys.setrecursionlimit(max(1000, 4 * n + 100))
    return mapping if rec(0) else None


# ---------------------------------------------------------------- V2000
def molblock(name, comment, el, X, bonds, charges, tag='PAK1 best-score pose'):
    """el: element list, X: Nx3, bonds: [(i, j, order)] 0-based, charges: {i: q}"""
    L = [name, '  ' + tag, comment, f'{len(el):3d}{len(bonds):3d}  0  0  0  0  0  0  0  0999 V2000']
    for s, (x, y, z) in zip(el, X):
        L.append(f'{x:10.4f}{y:10.4f}{z:10.4f} {s:<3}' + ' 0' + '  0' * 11)
    for i, j, o in bonds:
        L.append(f'{i + 1:3d}{j + 1:3d}{o:3d}  0')
    ch = sorted((i, q) for i, q in charges.items() if q)
    for k in range(0, len(ch), 8):
        part = ch[k:k + 8]
        L.append(f'M  CHG{len(part):3d}' + ''.join(f' {i + 1:3d} {q:3d}' for i, q in part))
    L.append('M  END')
    return '\n'.join(L)
