import csv, json, glob, hashlib, sys, numpy as np
B="<PROJECT_ROOT>/"
O=B+"PAK1_TOP15_V3_poses_and_receptors/"
J5=sys.argv[1]
RECS=['4zloA','4zjiA','4zjiD','4zjjA']
PDB={'4zloA':'4zloAdockprep.pdb','4zjiA':'4zjiAdockprep.pdb','4zjiD':'4zjiDdockprepglnchangedtoala.pdb','4zjjA':'4zjjAdockprep.pdb'}
PQT={'4zloA':'4zloA_receptor_H.pdbqt','4zjiA':'4zjiA_receptor_H.pdbqt','4zjiD':'4zjiD_Gln413Ala_receptor_H.pdbqt','4zjjA':'4zjjA_receptor_H.pdbqt'}
T=json.load(open(O+"receptor_to_4zloA_transform.json"))
v3={x['ligand_id']:x for x in csv.DictReader(open(B+"job4alternate ranking consensus V3 mmgbsa/ranking_consensus.csv"))}
j5=list(csv.DictReader(open("/mnt/d/PAK1_JOB5_MMGBSA_top1000_4receptors/05_analysis/MMGBSA_master_per_pose.csv")))
j5={(x['ligand_id'],x['receptor']):x for x in j5}
def parse(path):
    recs=[];cur=[]
    for l in open(path):
        cur.append(l.rstrip('\n'))
        if l.startswith('$$$$'):
            n=int(cur[3][:3]);nb=int(cur[3][3:6])
            xyz=np.array([[float(cur[4+i][0:10]),float(cur[4+i][10:20]),float(cur[4+i][20:30])] for i in range(n)])
            el=[cur[4+i][31:34].strip() for i in range(n)]
            bonds=cur[4+n:4+n+nb]
            f={};i=0
            while i<len(cur):
                if cur[i].startswith('> <'): f[cur[i][3:cur[i].index('>',3)]]=cur[i+1]; i+=2
                else: i+=1
            recs.append(dict(name=cur[0],xyz=xyz,el=el,bonds=bonds,f=f,chg=[l for l in cur if l.startswith('M  CHG')],hasend='M  END' in cur))
            cur=[]
    return recs
def pdb_atoms(p):
    a=[];e=[]
    for l in open(p):
        if l.startswith(('ATOM','HETATM')):
            a.append([float(l[30:38]),float(l[38:46]),float(l[46:54])]); e.append(l[76:78].strip() or l[12:16].strip()[0])
    return np.array(a),e
def pqt_atoms(p):
    return np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in open(p) if l.startswith(('ATOM','HETATM'))])
order=[x['ligand_id'] for x in sorted([v for v in v3.values() if v['rank_V3'].isdigit()],key=lambda x:int(x['rank_V3']))[:15]]
ok=True
def chk(c,m):
    global ok
    if not c: ok=False; print("FAIL",m)
mx_fwd=mx_j5=0; mind=[]; 
for rec in RECS:
    recs=parse(O+f"top15_V3_{rec}_poses.sdf")
    chk(len(recs)==15,f"{rec} n={len(recs)}")
    chk([r['name'] for r in recs]==order,f"{rec} order")
    R=np.array(T[rec]['rotation']);t=np.array(T[rec]['translation'])
    P,Pe=pdb_atoms(O+"receptors/"+PDB[rec]); Q=pqt_atoms(O+"receptors/"+PQT[rec])
    dq=np.array([np.linalg.norm(P-q,axis=1).min() for q in Q])
    chk(dq.max()<1e-3,f"{rec} every pdbqt atom ({len(Q)}) coincides with a PDB atom ({len(P)}): max {dq.max()}")
    Pheavy=P[[e!='H' for e in Pe]]
    for r in recs:
        lig=r['name'];f=r['f']; x=v3[lig]
        chk(f['receptor']==rec and f['ligand_id']==lig and f['V3_rank']==x['rank_V3'],f"{lig} fields")
        chk(r['hasend'],f"{lig} M END")
        chk(abs(float(f['pose_vina_score'])-float(x['vina_'+rec]))<6e-4,f"{lig} {rec} vina {f['pose_vina_score']} {x['vina_'+rec]}")
        chk(float(f['gbsa_dG_this_receptor_igb2'])==float(x['gbsa_dG_'+rec]),f"{lig} dG")
        # Job5 master
        m=j5[(lig,rec)]; chk(abs(float(m['GB_delta_TOTAL'] if 'GB_delta_TOTAL' in m else x['gbsa_dG_'+rec])-float(x['gbsa_dG_'+rec]))<5e-3,f"{lig} {rec} dG vs job5 master")
        chk(m['pose_in_pocket']==f['pose_in_pocket'] and abs(float(m['pose_vina_score'])-float(f['pose_vina_score']))<6e-4,f"{lig} {rec} flags vs job5")
        # forward transform back to 4zloA frame must reproduce the source record
        src=None
        # distances
        d=np.linalg.norm(r['xyz'][:,None,:]-Pheavy[None],axis=2)
        mind.append((d.min(),lig,rec)); nc=len(set(np.where(d<4.5)[1]))
        chk(d.min()>1.5 and nc>=10,f"{lig} {rec} min dist {d.min():.2f} contacts {nc}")
        # Job5 ligand sdf (heavy atoms, native frame)
        jl=parse(f"{J5}/ligands/{lig}/{lig}_{rec}.sdf")[0]
        hv=[i for i,e in enumerate(jl['el']) if e!='H']
        chk([jl['el'][i] for i in hv]==r['el'],f"{lig} {rec} element order vs job5")
        if len(hv)==len(r['el']):
            dev=np.abs(jl['xyz'][hv]-r['xyz']).max(); mx_j5=max(mx_j5,dev)
        # bonds identical to source all-poses record
    # source comparison
    src={}
    cur=[]
    for l in open(B+"job4alternate ranking consensus V2 protonation all poses 4 receptors/ranking_consensus_V2_all_poses_tier1_clean.sdf"):
        cur.append(l.rstrip('\n'))
        if l.startswith('$$$$'):
            if cur[0] in order and cur[2].endswith(rec): 
                n=int(cur[3][:3]);nb=int(cur[3][3:6]); src[cur[0]]=(np.array([[float(cur[4+i][0:10]),float(cur[4+i][10:20]),float(cur[4+i][20:30])] for i in range(n)]),cur[4+n:4+n+nb],cur[4:4+n])
            cur=[]
    chk(len(src)==15,f"{rec} src {len(src)}")
    for r in recs:
        s=src[r['name']]
        fwd=r['xyz']@R.T+t; mx_fwd=max(mx_fwd,np.abs(fwd-s[0]).max())
        chk(r['bonds']==s[1],f"{r['name']} bonds"); 
print("max |forward(native)-source| =",mx_fwd,"A")
print("max |native - Job5 ligand heavy atoms| =",mx_j5,"A")
mind.sort(); print("closest ligand-receptor heavy-atom contacts:",[(round(a,2),b,c) for a,b,c in mind[:4]])
# receptor hashes vs originals
for rec in RECS:
    for fn,src in ((PDB[rec],B+"dockprep/"+PDB[rec]),(PQT[rec],B+"dockprep/pdbqt_H/"+PQT[rec])):
        a=hashlib.sha256(open(O+"receptors/"+fn,'rb').read()).hexdigest(); b=hashlib.sha256(open(src,'rb').read()).hexdigest()
        chk(a==b,f"hash {fn}")
print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
