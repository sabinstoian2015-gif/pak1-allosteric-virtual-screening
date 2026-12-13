import glob
C={"4zloA":(42.569,4.944,-16.727),"4zjiA":(-31.938,47.232,14.324),"4zjiD":(21.239,9.624,39.401),"4zjjA":(12.890,45.403,43.635)}
for f in sorted(glob.glob("/root/molgpka/redock/native/*.pdbqt")):
    xs=[(float(l[30:38]),float(l[38:46]),float(l[46:54])) for l in open(f) if l.startswith(("ATOM","HETATM"))]
    c=[sum(a[k] for a in xs)/len(xs) for k in range(3)]
    ext=[max(a[k] for a in xs)-min(a[k] for a in xs) for k in range(3)]
    print(f.split("/")[-1],"n=%d"%len(xs),"centroid %.2f %.2f %.2f"%tuple(c),"extent %.1f %.1f %.1f"%tuple(ext))
    for r,v in C.items(): print("    to %s centre: %.2f A"%(r,sum((c[k]-v[k])**2 for k in range(3))**.5))
