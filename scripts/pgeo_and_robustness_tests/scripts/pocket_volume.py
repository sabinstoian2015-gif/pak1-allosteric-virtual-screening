"""Pocket size across the 4-receptor ensemble (2026-11-02).  Read-only: nothing is docked or re-ranked, no existing file is changed.

Question: the manuscript says "the pocket size varies noticeably across the ensemble" (Results, top-15 paragraph) and "the pocket size
and form differing based on ligand size" (Discussion).  This measures it.

Inputs (all read-only)
  receptors   PAK1_TOP15_V3_poses_and_receptors/figure_ready/<rec>_receptor_4zloAframe_realnumbering.pdb   (the docked Dock Prep receptors,
              ligand/waters/ions already removed, 4zjiD = Gln413Ala model, all rigidly moved into the 4zloA frame)
  crystal ligands  PAK1_JOB4_RESULTS_FINAL/instance_backup2/redock/cross/{4PV_A,4OQ_B,4OQ_D,4OR_A}.pdb  (native frames) moved to the
              4zloA frame with job4alternate ranking consensus V3 mmgbsa/receptor_to_4zloA_transform.json  (x @ R.T + t)
Method (grid, 0.5 A; heavy atoms only; Bondi radii C 1.70 N 1.55 O 1.52 S 1.80)
  * free = grid point farther than (vdW radius + probe p) from every protein heavy atom
  * buried = fraction of 60 ray directions (12 A long) that hit protein >= f   (separates the pocket from bulk solvent)
  * own cavity  = free + buried points within Rcav of the receptor's own crystal ligand AND connected (26-neighbour) to it
  * union region = free + buried points within Runion of ANY of the four superposed crystal ligands (same region for every receptor)
  * cross-fit   = vdW-overlap volume between each crystal ligand (heavy atoms) and each receptor's heavy atoms
Absolute volumes depend on p, f, R (no standard exists); only differences between receptors under identical settings mean anything,
so a sensitivity grid is written out.  Main setting fixed before looking at results: p 0.5, f 0.80, Rcav 8, Runion 5.
"""
import json, itertools, sys
import numpy as np
from scipy.spatial import cKDTree
from scipy import ndimage as ndi

B = "<PROJECT_ROOT>/"
OUT = B + "PAK1_PGEO_TEST/results_stats/"
T = json.load(open(B + "job4alternate ranking consensus V3 mmgbsa/receptor_to_4zloA_transform.json"))
FR = B + "PAK1_TOP15_V3_poses_and_receptors/figure_ready/"
RD = B + "PAK1_TOP15_V3_poses_and_receptors/receptors/"
LD = B + "PAK1_JOB4_RESULTS_FINAL/instance_backup2/redock/cross/"
DP = B + "dockprep/"
RECS = ["4zloA", "4zjiA", "4zjiD", "4zjjA"]
OWN = {"4zloA": "4PV_A", "4zjiA": "4OQ_B", "4zjiD": "4OQ_D", "4zjjA": "4OR_A"}
H, LMAX, NDIR = 0.5, 12.0, 60
RAD = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80}
MAIN = dict(p=0.5, f=0.80, Rcav=8.0, Runion=5.0)
P_GRID, F_GRID, RCAV_GRID, RUN_GRID = (0.0, 0.5, 1.0), (0.70, 0.80, 0.90), (6.0, 8.0, 10.0), (4.0, 5.0, 6.0)
log_lines = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); log_lines.append(s)

def tf(x, rec):
    return x @ np.array(T[rec]["rotation"]).T + np.array(T[rec]["translation"])
def read_heavy(path, rec_types):
    xyz, el, info = [], [], []
    for l in open(path):
        if l.startswith(rec_types):
            e = l[76:78].strip() or l[12:16].strip()[0]
            if e in ("H", "D"): continue
            xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54]))); el.append(e); info.append((l[17:20].strip(), int(l[22:26]), l[12:16].strip()))
    return np.array(xyz), np.array(el), info
def fib_dirs(n):
    i = np.arange(n) + 0.5
    ph = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)], 1)
DIRS = fib_dirs(NDIR)

class Grid:
    def __init__(self, ref_xyz, margin):
        self.lo = ref_xyz.min(0) - margin
        self.shape = tuple((np.ceil((ref_xyz.max(0) + margin - self.lo) / H).astype(int) + 1).tolist())
        ax = [self.lo[k] + np.arange(self.shape[k]) * H for k in range(3)]
        self.pts = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3).astype(np.float32)
    def clearance(self, xyz, el):
        """min over atoms of (distance - vdW radius): <0 inside the protein, >=p outside with probe p"""
        c = np.full(len(self.pts), 99.0, np.float32)
        for e in np.unique(el):
            d, _ = cKDTree(xyz[el == e]).query(self.pts, distance_upper_bound=8.0)
            d = np.where(np.isinf(d), 99.0, d) - RAD.get(e, 1.70)
            c = np.minimum(c, d.astype(np.float32))
        return c.reshape(self.shape)
    def dist_to(self, xyz):
        d, _ = cKDTree(xyz).query(self.pts)
        return d.astype(np.float32).reshape(self.shape)
    def burial(self, occ, cand):
        """fraction of NDIR rays (LMAX long) that hit an occupied cell, evaluated at the candidate cells only"""
        ij = np.argwhere(cand); pos0 = self.lo + ij * H
        steps = (np.arange(1, int(LMAX / H) + 1) * H)[None, :, None]
        hits = np.zeros(len(ij), np.int32); top = np.array(self.shape) - 1
        for d in DIRS:
            idx = np.clip(np.rint((pos0[:, None, :] + steps * d[None, None, :] - self.lo) / H).astype(np.int32), 0, top)
            hits += occ[idx[..., 0], idx[..., 1], idx[..., 2]].any(axis=1)
        out = np.full(self.shape, np.nan, np.float32); out[ij[:, 0], ij[:, 1], ij[:, 2]] = hits / NDIR
        return out

STRUCT = np.ones((3, 3, 3), int)
def connected_to(mask, seed_mask):
    lab, n = ndi.label(mask, structure=STRUCT)
    keep = np.unique(lab[seed_mask & mask]); keep = keep[keep > 0]
    return np.isin(lab, keep) & (lab > 0)
def vol(mask): return float(mask.sum()) * H ** 3

# ------------------------------------------------------------------ self-test: empty sphere inside a dense carbon shell
def selftest():
    rng = np.random.default_rng(1); Rs = 9.0
    v = rng.normal(size=(6000, 3)); v /= np.linalg.norm(v, axis=1, keepdims=True)
    shell = v * Rs; el = np.array(["C"] * len(shell))
    g = Grid(np.zeros((1, 3)), 8.0 + LMAX); clr = g.clearance(shell, el)
    out = []
    for p in (0.0, 0.5):
        occ = clr < p; free = ~occ; d0 = g.dist_to(np.zeros((1, 3)))
        cand = free & (d0 <= 8.0); bur = g.burial(occ, cand)
        m = connected_to(cand & (bur >= 0.8), d0 <= 1.0)
        exact = 4 / 3 * np.pi * (Rs - 1.70 - p) ** 3
        out.append((p, vol(m), exact))
    return out

# ------------------------------------------------------------------ load structures
say("=== frame / file checks")
rec_xyz, rec_el, rec_info = {}, {}, {}
for r in RECS:
    rec_xyz[r], rec_el[r], rec_info[r] = read_heavy(FR + f"{r}_receptor_4zloAframe_realnumbering.pdb", ("ATOM",))
# figure_ready = dock prep moved with the JSON transform?  (atoms in the same order)
nat = {"4zloA": "4zloAdockprep.pdb", "4zjiA": "4zjiAdockprep.pdb", "4zjiD": "4zjiDdockprepglnchangedtoala.pdb", "4zjjA": "4zjjAdockprep.pdb"}
for r in RECS:
    x, e, _ = read_heavy(RD + nat[r], ("ATOM",))
    ok = len(x) == len(rec_xyz[r])
    dev = float(np.abs(tf(x, r) - rec_xyz[r]).max()) if ok else float("nan")
    say(f"{r}: heavy atoms {len(x)} (figure_ready {len(rec_xyz[r])}); max |transform(native dockprep) - figure_ready| = {dev:.3f} A")
lig = {}
for r in RECS:
    x, e, _ = read_heavy(LD + OWN[r] + ".pdb", ("HETATM", "ATOM"))
    lig[r] = (tf(x, r), e)
cen = {r: lig[r][0].mean(0) for r in RECS}
say("crystal ligands (heavy atoms): " + ", ".join(f"{OWN[r]} {len(lig[r][0])}" for r in RECS))
say("centroid distance between superposed crystal ligands (A): " + ", ".join(f"{OWN[a]}-{OWN[b]} {np.linalg.norm(cen[a]-cen[b]):.2f}" for a, b in itertools.combinations(RECS, 2)))
for r in RECS:
    d = cKDTree(rec_xyz[r]).query(lig[r][0])[0]
    say(f"own ligand {OWN[r]} in {r}: min distance to protein heavy atom {d.min():.2f} A; atoms within 4.5 A: {(d <= 4.5).sum()}/{len(d)}")

all_lig = np.vstack([lig[r][0] for r in RECS])
margin = max(RCAV_GRID) + LMAX
G = Grid(all_lig, margin)
say(f"grid {G.shape}, spacing {H} A, {len(G.pts)} points")
lig_union_d = G.dist_to(all_lig)
own_d = {r: G.dist_to(lig[r][0]) for r in RECS}

st = selftest()
say("self-test (empty sphere in a dense C shell): " + "; ".join(f"p {p}: grid {v:.0f} A3 vs exact {ex:.0f} A3 ({100*(v/ex-1):+.1f}%)" for p, v, ex in st))

# ------------------------------------------------------------------ per-receptor fields and volumes
rows = []; masks_main = {}
def measure(r, xyz, el, tag=None):
    clr = G.clearance(xyz, el); res = {}
    for p in P_GRID:
        occ = clr < p; free = ~occ
        cand = free & ((own_d[r] <= max(RCAV_GRID)) | (lig_union_d <= max(RUN_GRID)))
        bur = G.burial(occ, cand)
        for f in F_GRID:
            bm = np.nan_to_num(bur, nan=0.0) >= f
            for Rc in RCAV_GRID:
                cav = connected_to(free & bm & (own_d[r] <= Rc), own_d[r] <= 1.5)
                for Ru in RUN_GRID:
                    un = free & bm & (lig_union_d <= Ru)
                    res[(p, f, Rc, Ru)] = (vol(cav), vol(un))
                    if (p, f, Rc, Ru) == (MAIN["p"], MAIN["f"], MAIN["Rcav"], MAIN["Runion"]) and tag is None:
                        masks_main[r] = cav
    return clr, res
clr_by = {}; res_by = {}
for r in RECS:
    clr_by[r], res_by[r] = measure(r, rec_xyz[r], rec_el[r])
    say(f"{r}: done")
for r in RECS:
    for k, (vc, vu) in res_by[r].items():
        rows.append((r,) + k + (round(vc, 1), round(vu, 1)))
with open(OUT + "pocket_volume_sensitivity.csv", "w") as fh:
    fh.write("receptor,probe_A,burial_min,Rcav_A,Runion_A,own_cavity_A3,union_region_A3\n")
    for row in rows: fh.write(",".join(str(x) for x in row) + "\n")

k = (MAIN["p"], MAIN["f"], MAIN["Rcav"], MAIN["Runion"])
say("\n=== MAIN SETTING (probe %.1f A, burial >= %.2f, Rcav %.0f A, Runion %.0f A)" % k)
say("receptor  own crystal ligand (heavy atoms)  own cavity A3  union-region A3")
cv = np.array([res_by[r][k][0] for r in RECS]); un = np.array([res_by[r][k][1] for r in RECS])
for i, r in enumerate(RECS):
    say(f"{r:6s}  {OWN[r]:6s} ({len(lig[r][0])})              {cv[i]:8.0f}      {un[i]:8.0f}")
def spread(v): return 100 * (v.max() - v.min()) / v.mean(), 100 * v.std(ddof=1) / v.mean()
say("own cavity: range %.0f-%.0f A3, (max-min)/mean %.1f%%, CV %.1f%%" % ((cv.min(), cv.max()) + spread(cv)))
say("union region: range %.0f-%.0f A3, (max-min)/mean %.1f%%, CV %.1f%%" % ((un.min(), un.max()) + spread(un)))

# robustness over the whole grid
sp_c, sp_u, order_c = [], [], []
for key in res_by["4zloA"]:
    a = np.array([res_by[r][key][0] for r in RECS]); b = np.array([res_by[r][key][1] for r in RECS])
    if key[3] == MAIN["Runion"] and a.mean() > 0: sp_c.append(spread(a)[0]); order_c.append(tuple(np.argsort(a)))   # own cavity does not depend on Runion
    if key[2] == MAIN["Rcav"] and b.mean() > 0: sp_u.append(spread(b)[0])                                          # union region does not depend on Rcav
say("\nsensitivity grid (%d settings): own-cavity (max-min)/mean %.1f-%.1f%% (median %.1f%%); union-region %.1f-%.1f%% (median %.1f%%)" %
    (len(sp_c), min(sp_c), max(sp_c), np.median(sp_c), min(sp_u), max(sp_u), np.median(sp_u)))
from collections import Counter
oc = Counter(order_c)
say("rank order of own-cavity volume (smallest -> largest) across the grid: " + "; ".join(f"{' < '.join(RECS[i] for i in o)}: {n}x" for o, n in oc.most_common(4)))
for p in P_GRID:
    kk = (p, MAIN["f"], MAIN["Rcav"], MAIN["Runion"]); a = np.array([res_by[r][kk][0] for r in RECS])
    say(f"  probe {p:.1f}: own cavity " + ", ".join(f"{r} {v:.0f}" for r, v in zip(RECS, a)) + f"  -> spread {spread(a)[0]:.1f}%")
for f in F_GRID:
    kk = (MAIN["p"], f, MAIN["Rcav"], MAIN["Runion"]); a = np.array([res_by[r][kk][0] for r in RECS])
    say(f"  burial {f:.2f}: own cavity " + ", ".join(f"{r} {v:.0f}" for r, v in zip(RECS, a)) + f"  -> spread {spread(a)[0]:.1f}%")
for Rc in RCAV_GRID:
    kk = (MAIN["p"], MAIN["f"], Rc, MAIN["Runion"]); a = np.array([res_by[r][kk][0] for r in RECS])
    say(f"  Rcav {Rc:.0f}: own cavity " + ", ".join(f"{r} {v:.0f}" for r, v in zip(RECS, a)) + f"  -> spread {spread(a)[0]:.1f}%")

# shape: overlap of the own cavities (Jaccard), centroid shift
say("\ncavity shape overlap (Jaccard of the own-cavity grids, main setting):")
say("          " + "  ".join(f"{r:6s}" for r in RECS))
for a in RECS:
    say(f"{a:6s}    " + "  ".join(f"{(masks_main[a] & masks_main[b]).sum() / max(1, (masks_main[a] | masks_main[b]).sum()):6.2f}" for b in RECS))

# cross-fit: vdW overlap volume (A3) between each crystal ligand and each receptor
say("\nsteric overlap volume (A3) of each superposed crystal ligand with each receptor (heavy atoms, Bondi radii); min heavy-atom distance in brackets")
say("ligand \\ receptor   " + "  ".join(f"{r:>16s}" for r in RECS))
lig_cells = {}
for r in RECS:
    xyz, e = lig[r]
    d, idx = cKDTree(xyz).query(G.pts)
    rad = np.array([RAD.get(x, 1.70) for x in e])[idx]
    lig_cells[r] = (d < rad).reshape(G.shape)
ov = {}
for r in RECS:
    line = f"{OWN[r]:6s} ({r})        "
    for q_ in RECS:
        o = vol(lig_cells[r] & (clr_by[q_] < 0)); dmin = cKDTree(rec_xyz[q_]).query(lig[r][0])[0].min()
        ov[(r, q_)] = (o, dmin); line += f"  {o:6.1f} ({dmin:4.2f} A)"
    say(line)
with open(OUT + "pocket_volume_crossfit.csv", "w") as fh:
    fh.write("ligand,own_receptor,receptor,overlap_A3,min_heavy_atom_distance_A\n")
    for (l, q_), (o, dmin) in ov.items(): fh.write(f"{OWN[l]},{l},{q_},{o:.2f},{dmin:.2f}\n")

# Gln413Ala artefact in 4zjiD: same measurement with the untruncated Dock Prep model
x, e, info = read_heavy(DP + "4zjiDdockprep.pdb", ("ATOM",))
xc = tf(x, "4zjiD")
_, rg = measure("4zjiD", xc, e, tag="gln")
say("\n4zjiD with the untruncated Gln413 (Dock Prep model before the Gln413Ala change), main setting: own cavity %.0f A3 (truncated model: %.0f A3), union region %.0f A3 (%.0f)" %
    (rg[k][0], res_by["4zjiD"][k][0], rg[k][1], res_by["4zjiD"][k][1]))
open(OUT + "pocket_volume_log.txt", "w").write("\n".join(log_lines) + "\n")
print("written")
