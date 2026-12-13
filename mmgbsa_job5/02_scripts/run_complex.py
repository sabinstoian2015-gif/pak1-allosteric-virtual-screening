#!/usr/bin/env python
"""One complex: build (tleap) -> placement/clash gates -> relax (pmemd.cuda, 2 stages) -> geometry gates ->
single-point MM-GBSA (MMPBSA.py) -> energy gates. Writes <cdir>/result.json; every gate is recorded.
usage: run_complex.py <ligand_id> <receptor> <workdir> [--gb-only] [--tag TAG] [--stage2-wt W] [--igb N]
Exit code 0 only if every hard gate passed.
"""
import sys, os, re, json, math, time, glob, shutil, subprocess, fcntl, argparse
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('lid'); ap.add_argument('rec'); ap.add_argument('work')
ap.add_argument('--tag', default='main')            # output sub-folder name (main / repeat / sensitivity runs)
ap.add_argument('--stage2-wt', type=float, default=5.0)
ap.add_argument('--igb', type=int, default=2)
ap.add_argument('--gpu-slots', type=int, default=6)
ap.add_argument('--pb', action='store_true')        # additionally run PB (indi=1) on the same relaxed structure
args = ap.parse_args()
LID, REC, W = args.lid, args.rec, args.work
LD = f'{W}/ligands/{LID}'
CD = f'{W}/complexes/{args.tag}/{LID}/{REC}'
os.makedirs(CD, exist_ok=True)
AT = '/root/amber/ambertools26'; PM = '/root/amber/pmemd26'
ENV = dict(os.environ)
res = {'ligand_id': LID, 'receptor': REC, 'tag': args.tag, 'gates': [], 'warnings': [], 'ok': True}

def gate(name, ok, detail='', hard=True):
    res['gates'].append({'gate': name, 'pass': bool(ok), 'detail': str(detail), 'hard': hard})
    if not ok:
        if hard: res['ok'] = False
        else: res['warnings'].append(f'{name}: {detail}')
    return ok

def sh(cmd, log=None, cwd=CD, check=False):
    r = subprocess.run(['bash', '-c', f'source {AT}/amber.sh; {cmd}'], cwd=cwd, capture_output=True, text=True)
    if log: open(f'{cwd}/{log}', 'w').write(r.stdout + '\n---STDERR---\n' + r.stderr)
    return r


def parse_energy_csv(f):
    """MMPBSA.py -eo file -> {'complex': {term: value}, 'receptor': ..., 'ligand': ..., 'delta': ...} (single frame)."""
    out, cur = {}, None; hdr = None
    for l in open(f).read().split('\n'):
        l = l.strip()
        if not l or l in ('GENERALIZED BORN:', 'POISSON BOLTZMANN:'): continue
        if l.endswith('Energy Terms'):
            cur = l.split()[0].lower(); hdr = None; continue
        if cur and hdr is None and l.startswith('Frame'):
            hdr = [h.strip() for h in l.split(',')]; continue
        if cur and hdr:
            v = l.split(','); out[cur] = {h: float(x) for h, x in zip(hdr[1:], v[1:])}
    return out

def energy_gates(E, tag, solv_terms):
    ok = all(k in E for k in ('complex', 'receptor', 'ligand', 'delta'))
    gate(f'G20{tag} energy file has complex/receptor/ligand/delta blocks', ok, list(E))
    if not ok: return
    C, R, Lg, D = E['complex'], E['receptor'], E['ligand'], E['delta']
    allv = [x for b in E.values() for x in b.values()]
    gate(f'G21{tag} all energies finite', all(math.isfinite(x) for x in allv), '')
    names = [k for k in C if k in R and k in Lg]
    dn = {k.replace('DELTA ', ''): v for k, v in D.items()}
    worst = 0.0
    for k in names:
        key = k if k in dn else ('G gas' if 'G gas' in k and 'G gas' in dn else k)
        dk = {'G gas': 'G gas', 'G solv': 'G solv', 'TOTAL': 'TOTAL'}.get(k, k)
        if dk in dn: worst = max(worst, abs(dn[dk] - (C[k] - R[k] - Lg[k])))
    gate(f'G22{tag} each delta term = complex - receptor - ligand (max |diff| < 0.01)', worst < 0.01, f'{worst:.2e}')
    bonded = max(abs(dn.get(k, 0.0)) for k in ('BOND', 'ANGLE', 'DIHED', 'UB', 'IMP', 'CMAP', '1-4 VDW'))
    gate(f'G23{tag} bonded terms cancel in single-trajectory delta (max |dBOND,dANGLE,dDIHED,d1-4VDW| < 0.01)', bonded < 0.01, f'{bonded:.2e}')
    gas = sum(dn.get(k, 0.0) for k in ('BOND', 'ANGLE', 'DIHED', 'UB', 'IMP', 'CMAP', 'VDWAALS', 'EEL', '1-4 VDW', '1-4 EEL'))
    solv = sum(dn.get(k, 0.0) for k in solv_terms)
    gate(f'G24{tag} delta G gas / solv / total are the sums of their components (< 0.01)',
         abs(gas - dn['G gas']) < 0.01 and abs(solv - dn['G solv']) < 0.01 and abs(dn['G gas'] + dn['G solv'] - dn['TOTAL']) < 0.01,
         f'gas {gas:.4f} vs {dn["G gas"]:.4f}; solv {solv:.4f} vs {dn["G solv"]:.4f}')
    gate(f'G25{tag} |delta TOTAL| < 500 kcal/mol (sanity)', abs(dn['TOTAL']) < 500, f'{dn["TOTAL"]:.2f}')
    res[f'energies{tag}'] = {f'{b}_{k}': v for b, d in E.items() for k, v in d.items()}

def finish():
    json.dump(res, open(f'{CD}/result.json', 'w'), indent=1)
    if res['ok'] and args.tag != 'pilot':      # drop regenerable intermediates (initial/stage-1 restarts, reference.frc, 1-frame nc); keep topology (gzipped), final restart, all outputs
        for f in ('com.rst7', 'min1.rst7', 'lig.rst7', 'relaxed.nc', 'reference.frc', 'leap.log'):
            try: os.remove(f'{CD}/{f}')
            except OSError: pass
        subprocess.run(['gzip', '-f', f'{CD}/com.prmtop'], cwd=CD)
    sys.exit(0 if res['ok'] else 1)

def read_pdb_xyz(f):
    out = []
    for l in open(f):
        if l.startswith('ATOM'):
            out.append((l[12:16].strip(), l[17:20], int(l[22:26]), float(l[30:38]), float(l[38:46]), float(l[46:54]), l[76:78].strip() or l[12:16].strip()[0]))
    return out

def read_rst7(f):
    L = open(f).read().split('\n')
    n = int(L[1].split()[0]); vals = []
    for l in L[2:]:
        vals += [float(l[i:i+12]) for i in range(0, len(l.rstrip()), 12) if l[i:i+12].strip()]
        if len(vals) >= 3*n: break
    return np.array(vals[:3*n]).reshape(n, 3)

def prmtop_flag(f, flag):
    txt = open(f).read(); m = re.search(r'%FLAG ' + flag + r'[ ]*\n%FORMAT\([^\n]*\)[ ]*\n(.*?)(?=%FLAG|\Z)', txt, re.S)
    return m.group(1).split() if m else []

# ---------------------------------------------------------------- 1. build
t0 = time.time()
mol2 = f'{LD}/{LID}_{REC}.mol2'; frc = f'{LD}/ac/{LID}.frcmod'
gate('G1 inputs exist', os.path.exists(mol2) and os.path.exists(frc) and os.path.exists(f'{W}/receptors/{REC}.pdb'), f'{mol2}')
if not res['ok']: finish()
open(f'{CD}/tleap.in', 'w').write(f'''source leaprc.protein.ff14SB
source leaprc.gaff2
set default PBRadii mbondi2
loadamberparams {frc}
LIG = loadmol2 {mol2}
REC = loadpdb {W}/receptors/{REC}.pdb
COM = combine {{REC LIG}}
check LIG
check COM
saveamberparm LIG lig.prmtop lig.rst7
saveamberparm COM com.prmtop com.rst7
quit
''')
r = sh('tleap -f tleap.in', 'tleap.log')
log = open(f'{CD}/tleap.log').read()
gate('G2 tleap produced topologies', os.path.exists(f'{CD}/com.prmtop') and os.path.exists(f'{CD}/lig.prmtop'), 'com.prmtop/lig.prmtop')
bad = [l for l in log.split('\n') if re.search(r'FATAL|Fatal|ERROR|Errors = [1-9]|Could not|unknown|Unknown|Added missing|missing parameter|Parameter file was not saved', l)]
gate('G3 tleap log has no errors/missing parameters/added atoms', not bad, bad[:3])
if not res['ok']: finish()
rp = f'{W}/receptors/{REC}.prmtop'
na = {k: int(prmtop_flag(f'{CD}/{k}.prmtop', 'POINTERS')[0]) for k in ('com', 'lig')}; na['rec'] = int(prmtop_flag(rp, 'POINTERS')[0])
gate('G4 atoms complex = receptor + ligand', na['com'] == na['rec'] + na['lig'], na)
qf = lambda f: sum(float(x) for x in prmtop_flag(f, 'CHARGE')) / 18.2223
qc, qr, ql = qf(f'{CD}/com.prmtop'), qf(rp), qf(f'{CD}/lig.prmtop')
gate('G5 charges: complex = receptor + ligand (and integers)', abs(qc - qr - ql) < 1e-3 and abs(ql - round(ql)) < 2e-3 and abs(qr - round(qr)) < 2e-3, f'com {qc:.4f} rec {qr:.4f} lig {ql:.4f}')
info = json.load(open(f'{LD}/info.json'))
gate('G6 ligand charge equals docked-state net charge', abs(ql - info['net_charge']) < 2e-3, f'{ql:.4f} vs {info["net_charge"]}')
res.update({'q_complex': qc, 'q_receptor': qr, 'q_ligand': ql, 'natoms_complex': na['com'], 'natoms_ligand': na['lig']})
# receptor atom order inside the complex topology must equal the receptor-only topology
def atom_names(f):
    t = re.search(r'%FLAG ATOM_NAME[ ]*\n%FORMAT\([^\n]*\)[ ]*\n(.*?)(?=%FLAG)', open(f).read(), re.S).group(1).replace('\n', '')
    return [t[i:i+4].strip() for i in range(0, len(t), 4)]
nm_c = atom_names(f'{CD}/com.prmtop'); nm_r = atom_names(rp)
gate('G7 first atoms of complex topology = receptor topology', nm_c[:na['rec']] == nm_r, '')

# ---------------------------------------------------------------- 2. placement / clash gates on the docked pose
X0 = read_rst7(f'{CD}/com.rst7'); nr = na['rec']
elem_masses = prmtop_flag(f'{CD}/com.prmtop', 'MASS')
heavy = np.array([float(m) > 1.5 for m in elem_masses])
Xr, Xl = X0[:nr][heavy[:nr]], X0[nr:][heavy[nr:]]
D = np.linalg.norm(Xl[:, None] - Xr[None], axis=-1)
dmin = float(D.min()); ncont = int((D.min(axis=0) < 4.5).sum())
# fraction of ligand heavy atoms with >=8 receptor heavy atoms within 4.5 A
buried = float(((D < 4.5).sum(axis=1) >= 8).mean())
res.update({'docked_min_heavy_dist': dmin, 'docked_receptor_atoms_within_4.5A': ncont, 'docked_buried_fraction': buried})
gate('G8 ligand is in contact with the receptor (>=10 receptor heavy atoms within 4.5 A; frame errors give ~0)', ncont >= 10, f'n={ncont}')
res['docked_mean_neighbors_per_ligand_atom'] = float((D < 4.5).sum(1).mean())   # continuous burial descriptor, recorded only
gate('G9 no severe heavy-atom overlap in docked pose (min distance >= 1.5 A)', dmin >= 1.5, f'{dmin:.2f}')
gate('G9b docked pose has no close contact < 2.2 A', dmin >= 2.2, f'{dmin:.2f}', hard=False)
if not res['ok']: finish()

# ---------------------------------------------------------------- 3. relaxation with pmemd.cuda (GPU slot via file lock)
igb = args.igb
common = f'imin=1, ntb=0, igb={igb}, saltcon=0.150, cut=999.0, ntxo=1, ntpr=100, ntwr=1000'
open(f'{CD}/min1.in', 'w').write(f'''stage 1: relax hydrogens, all heavy atoms restrained
&cntrl
 {common}, maxcyc=1500, ncyc=500, drms=0.02,
 ntr=1, restraint_wt=10.0, restraintmask='!@H=',
/
''')
open(f'{CD}/min2.in', 'w').write(f'''stage 2: protein backbone (N,CA,C,O) restrained, side chains and ligand free
&cntrl
 {common}, maxcyc=5000, ncyc=2000, drms=0.05,
 ntr=1, restraint_wt={args.stage2_wt}, restraintmask='(@N,CA,C,O)&!(:LIG)',
/
''')
slot = None
t1 = time.time()
while slot is None:
    for i in range(args.gpu_slots):
        fh = open(f'/tmp/gpuslot_{i}.lock', 'w')
        try:
            fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB); slot = (i, fh); break
        except OSError:
            fh.close()
    if slot is None: time.sleep(0.5)
try:
    for st, (inp, ref, o) in enumerate([('min1.in', 'com.rst7', 'min1'), ('min2.in', 'min1.rst7', 'min2')], 1):
        r = sh(f'{PM}/bin/pmemd.cuda -O -i {inp} -o {o}.out -p com.prmtop -c {ref} -ref {ref} -r {o}.rst7 -inf {o}.info', f'{o}.log')
        if r.returncode != 0 or not os.path.exists(f'{CD}/{o}.rst7'):
            gate(f'G10.{st} pmemd.cuda stage {st} ran', False, (r.stderr or '')[-300:] + open(f'{CD}/{o}.out').read()[-300:] if os.path.exists(f'{CD}/{o}.out') else r.stderr[-300:]); break
finally:
    fcntl.flock(slot[1], fcntl.LOCK_UN); slot[1].close()
res['t_gpu_wait_and_min_s'] = round(time.time() - t1, 1)
if not res['ok']: finish()

def energies(f):
    L = open(f).read().split('\n'); out = []
    for i, l in enumerate(L):
        if re.match(r'\s+NSTEP\s+ENERGY\s+RMS\s+GMAX', l):
            v = L[i+1].split()
            out.append((int(v[0]), float(v[1]), float(v[2]), float(v[3])))
    return out
for st, o in enumerate(['min1', 'min2'], 1):
    e = energies(f'{CD}/{o}.out')
    ok = len(e) > 0 and all(math.isfinite(x[1]) for x in e)
    gate(f'G11.{st} stage {st} energies finite', ok, f'{len(e)} records')
    if ok: gate(f'G11b.{st} stage {st} no energy collapse (all records > -30000 kcal/mol)', min(x[1] for x in e) > -30000.0, f'min {min(x[1] for x in e):.1f}')
    if ok:
        gate(f'G12.{st} stage {st} energy decreased', e[-1][1] < e[0][1], f'{e[0][1]:.1f} -> {e[-1][1]:.1f}')
        res[f'stage{st}_E_first'], res[f'stage{st}_E_last'], res[f'stage{st}_rms_last'] = e[0][1], e[-1][1], e[-1][2]
        gate(f'G13.{st} stage {st} gradient converged (RMS < 0.5 kcal/mol/A)' if st == 2 else f'G13.{st} stage {st} RMS < 5', e[-1][2] < (0.5 if st == 2 else 5.0), f'RMS {e[-1][2]:.3f}', hard=(st == 1))
if not res['ok']: finish()

# ---------------------------------------------------------------- 4. geometry gates on the relaxed structure
X1 = read_rst7(f'{CD}/min2.rst7')
gate('G14 no NaN/inf in relaxed coordinates', np.isfinite(X1).all(), '')
names = np.array(nm_c)
bb = np.array([n in ('N', 'CA', 'C', 'O') for n in names[:nr]])
def kabsch_rmsd(A, B):
    A0, B0 = A - A.mean(0), B - B.mean(0); H = A0.T @ B0; U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); Dm = np.diag([1, 1, d]); R = Vt.T @ Dm @ U.T
    return float(np.sqrt(((A0 @ R.T - B0) ** 2).sum(1).mean())), R, A.mean(0), B.mean(0)
bb_rmsd = float(np.sqrt(((X1[:nr][bb] - X0[:nr][bb]) ** 2).sum(1).mean()))
lh = heavy[nr:]
lig_rmsd = float(np.sqrt(((X1[nr:][lh] - X0[nr:][lh]) ** 2).sum(1).mean()))
lig_shift = float(np.linalg.norm(X1[nr:][lh].mean(0) - X0[nr:][lh].mean(0)))
res.update({'relax_backbone_rmsd': bb_rmsd, 'relax_ligand_heavy_rmsd': lig_rmsd, 'relax_ligand_centroid_shift': lig_shift})
gate('G15 backbone moved < 0.8 A RMSD (restrained)', bb_rmsd < 0.8, f'{bb_rmsd:.3f}')
gate('G16 ligand stayed in the pocket (heavy-atom RMSD < 2.5 A, centroid shift < 2.0 A)', lig_rmsd < 2.5 and lig_shift < 2.0, f'rmsd {lig_rmsd:.2f} shift {lig_shift:.2f}')
gate('G16b ligand heavy-atom RMSD < 1.5 A (warning only)', lig_rmsd < 1.5, f'{lig_rmsd:.2f}', hard=False)
Xl1 = X1[nr:][lh]; Xr1 = X1[:nr][heavy[:nr]]
dmin1 = float(np.linalg.norm(Xl1[:, None] - Xr1[None], axis=-1).min())
res['relaxed_min_heavy_dist'] = dmin1
gate('G17 no heavy-atom clash after relaxation (min distance >= 2.2 A)', dmin1 >= 2.2, f'{dmin1:.2f}')
if not res['ok']: finish()

# ---------------------------------------------------------------- 5. single-point MM-GBSA on the relaxed structure
sh('cpptraj -p com.prmtop -y min2.rst7 -x relaxed.nc', 'cpptraj.log')
gate('G18 relaxed structure converted to a 1-frame trajectory', os.path.exists(f'{CD}/relaxed.nc'), '')
open(f'{CD}/gb.in', 'w').write(f'''single-point MM-GBSA on the relaxed complex (single-trajectory approximation)
&general
 startframe=1, endframe=1, interval=1, verbose=2, keep_files=0, netcdf=1,
/
&gb
 igb={igb}, saltcon=0.150, surften=0.0072, surfoff=0.0,
/
''')
r = sh(f'MMPBSA.py -O -i gb.in -o GB_FINAL.dat -eo GB_energies.csv -cp com.prmtop -rp {rp} -lp lig.prmtop -y relaxed.nc', 'mmpbsa_gb.log')
gate('G19 MMPBSA.py (GB) finished', os.path.exists(f'{CD}/GB_FINAL.dat') and os.path.exists(f'{CD}/GB_energies.csv'), r.stderr[-300:])
rp_use, lp_use = rp, 'lig.prmtop'
res['topology_mode'] = 'ligand_and_receptor_built_separately_in_tleap'
if os.path.exists(f'{CD}/GB_energies.csv'):
    _E = parse_energy_csv(f'{CD}/GB_energies.csv')
    _b = max([abs(_E.get('delta', {}).get(k, 0.0)) for k in ('BOND', 'ANGLE', 'DIHED', 'UB', 'IMP', 'CMAP', '1-4 VDW')] + [0.0])
    if _b >= 0.01:   # tleap can write a slightly different torsion/improper list for the lone ligand: re-derive receptor and ligand topologies by stripping the complex (ante-MMPBSA.py, the Amber-documented route)
        res['bonded_residual_before_fallback'] = _b
        ra = sh('ante-MMPBSA.py -p com.prmtop -r rec_s.prmtop -l lig_s.prmtop -n :LIG', 'ante.log')
        if os.path.exists(f'{CD}/rec_s.prmtop') and os.path.exists(f'{CD}/lig_s.prmtop'):
            rp_use, lp_use = f'{CD}/rec_s.prmtop', 'lig_s.prmtop'
            res['topology_mode'] = 'stripped_from_complex_by_ante-MMPBSA.py'
            sh(f'MMPBSA.py -O -i gb.in -o GB_FINAL.dat -eo GB_energies.csv -cp com.prmtop -rp {rp_use} -lp {lp_use} -y relaxed.nc', 'mmpbsa_gb.log')
    energy_gates(parse_energy_csv(f'{CD}/GB_energies.csv'), '_GB', ('EGB', 'ESURF'))
if args.pb:
    open(f'{CD}/pb.in', 'w').write('''single-point MM-PBSA, interior dielectric 1 (indi=1.0)
&general
 startframe=1, endframe=1, interval=1, verbose=2, keep_files=0, netcdf=1,
/
&pb
 istrng=150, indi=1.0, exdi=80.0, inp=2, radiopt=0, fillratio=4.0, prbrad=1.4, cavity_surften=0.0378, cavity_offset=-0.5692,
/
''')
    r = sh(f'MMPBSA.py -O -i pb.in -o PB_FINAL.dat -eo PB_energies.csv -cp com.prmtop -rp {rp_use} -lp {lp_use} -y relaxed.nc', 'mmpbsa_pb.log')
    gate('G19b MMPBSA.py (PB) finished', os.path.exists(f'{CD}/PB_FINAL.dat'), r.stderr[-300:], hard=False)
    if os.path.exists(f'{CD}/PB_energies.csv'): energy_gates(parse_energy_csv(f'{CD}/PB_energies.csv'), '_PB', ('EPB', 'ENPOLAR', 'EDISPER'))
res['t_total_s'] = round(time.time() - t0, 1)
finish()
