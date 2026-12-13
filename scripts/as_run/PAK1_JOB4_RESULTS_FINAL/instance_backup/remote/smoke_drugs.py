# Second smoke test: marketed drugs with well-known pKa values (drug-like chemistry = what the library looks like).
import sys, csv
sys.path.insert(0, "/root/molgpka/remote")
from molgpka_core import one_state
D = [("propranolol","CC(C)NCC(O)COc1cccc2ccccc12",1),("amitriptyline","CN(C)CCC=C1c2ccccc2CCc2ccccc12",1),("diphenhydramine","CN(C)CCOC(c1ccccc1)c1ccccc1",1),
("fluoxetine","CNCCC(Oc1ccc(C(F)(F)F)cc1)c1ccccc1",1),("metoprolol","COCCc1ccc(OCC(O)CNC(C)C)cc1",1),("haloperidol","OC1(CCN(CCCC(=O)c2ccc(F)cc2)CC1)c1ccc(Cl)cc1",1),
("imipramine","CN(C)CCCN1c2ccccc2CCc2ccccc12",1),("chlorpheniramine","CN(C)CCC(c1ccc(Cl)cc1)c1ccccn1",1),("verapamil","COc1ccc(CCN(C)CCCC(C#N)(C(C)C)c2ccc(OC)c(OC)c2)cc1OC",1),
("donepezil","COc1cc2c(cc1OC)C(=O)C(CC1CCN(Cc3ccccc3)CC1)C2",1),("quinine","COc1ccc2nccc(C(O)C3CC4CCN3CC4C=C)c2c1",1),("metformin","CN(C)C(=N)NC(=N)N",1),
("pentamidine","N=C(N)c1ccc(OCCCCCOc2ccc(C(N)=N)cc2)cc1",2),("ibuprofen","CC(C)Cc1ccc(C(C)C(=O)O)cc1",-1),("diclofenac","OC(=O)Cc1ccccc1Nc1c(Cl)cccc1Cl",-1),
("naproxen","COc1ccc2cc(C(C)C(=O)O)ccc2c1",-1),("indomethacin","COc1ccc2c(c1)c(CC(=O)O)c(C)n2C(=O)c1ccc(Cl)cc1",-1),("captopril","CC(CS)C(=O)N1CCCC1C(=O)O",-1),
("warfarin","CC(=O)CC(c1ccccc1)C1=C(O)c2ccccc2OC1=O",-1),("paracetamol","CC(=O)Nc1ccc(O)cc1",0),("carbamazepine","NC(=O)N1c2ccccc2C=Cc2ccccc21",0),
("loratadine","CCOC(=O)N1CCC(=C2c3ccc(Cl)cc3CCc3cccnc32)CC1",0),("celecoxib","Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1",0),
("lidocaine (pKa 7.9, borderline)","CCN(CC)CC(=O)Nc1c(C)cccc1C",None),("sulfamethoxazole (pKa 5.7)","Cc1cc(NS(=O)(=O)c2ccc(N)cc2)no1",None),("chloroquine (10.2 & 8.1)","CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12",None)]
ok = bad = 0; rows = []
for n, s, e in D:
    r = one_state(s); good = e is None or r["net_charge"] == e; ok += good and e is not None; bad += (not good)
    print(f"{'OK   ' if good else 'WRONG'} {n:34s} charge {r['net_charge']:+d} (expected {e}) sites={[(x[1],x[2],x[3]) for x in r['sites']]}")
tot = sum(1 for d in D if d[2] is not None)
print(f"\nDRUG SET: {ok}/{tot} unambiguous compounds correct, {bad} wrong")
sys.exit(0 if ok / tot >= 0.9 else 1)
