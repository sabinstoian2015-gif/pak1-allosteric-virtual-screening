import csv,sys,re,json,hashlib
B="<PROJECT_ROOT>/"
V2=B+"job4alternate ranking consensus V2 protonation/"
AP=B+"job4alternate ranking consensus V2 protonation all poses 4 receptors/"
rank=list(csv.DictReader(open(V2+"ranking_consensus.csv",encoding="utf-8")))
topA=[r for r in rank if r['rank_consensus_clean'] and int(r['rank_consensus_clean'])<=1000]
assert len(topA)==1000 and sorted(int(r['rank_consensus_clean']) for r in topA)==list(range(1,1001))
v2=[r for r in rank if r['protonation_v2_update'].strip()]
assert len(v2)==24 and not set(r['ligand_id'] for r in v2)&set(r['ligand_id'] for r in topA)
coh={r['ligand_id']:'A_top1000_clean' for r in topA}; coh.update({r['ligand_id']:'B_V2_redocked_24' for r in v2})
ap=list(csv.DictReader(open(AP+"ranking_consensus_V2_all_poses.csv",encoding="utf-8")))
sel=[r for r in ap if r['ligand_id'] in coh]
assert len(sel)==4096, len(sel)
print(len(sel))
keys=set((r['ligand_id'],r['receptor']) for r in sel)
out=open("subset_poses.sdf","w",newline="\n"); n=0; seen=set()
for fn in ["ranking_consensus_V2_all_poses_tier1_clean.sdf","ranking_consensus_V2_all_poses_tier2_tier3.sdf"]:
    buf=[]
    for line in open(AP+fn,encoding="utf-8",newline=""):
        buf.append(line.replace("\r\n","\n"))
        if line.startswith("$$$$"):
            rec="".join(buf);buf=[]
            lid=re.search(r">\s+<ligand_id>\s*\n(.*)\n",rec).group(1).strip()
            rc=re.search(r">\s+<receptor>\s*\n(.*)\n",rec).group(1).strip()
            if (lid,rc) in keys:
                out.write(rec);n+=1;seen.add((lid,rc))
out.close();print(n,len(seen))
assert seen==keys
w=csv.writer(open("cohort_manifest.csv","w",newline=""))
w.writerow(["ligand_id","cohort","rank_consensus_clean","rank","tier","p_cons","net_charge_docked_state","smiles_docked_state"])
for r in rank:
    if r['ligand_id'] in coh: w.writerow([r['ligand_id'],coh[r['ligand_id']],r['rank_consensus_clean'],r['rank'],r['tier'],r['p_cons'],r['net_charge_docked_state'],r['smiles_docked_state']])
