import hashlib, os, sys
folder = os.path.abspath(sys.argv[1])
def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()
rels = []
for root, dirs, files in os.walk(folder):
    dirs[:] = [d for d in dirs if d != '__pycache__']
    for f in files:
        rel = os.path.relpath(os.path.join(root, f), folder).replace(os.sep, '/')
        if rel in ('MANIFEST.sha256', 'FREEZE.txt'):
            continue
        rels.append(rel)
rels.sort()
with open(os.path.join(folder, 'MANIFEST.sha256'), 'w', encoding='utf-8', newline='\n') as fh:
    for r in rels:
        fh.write(f'{sha(os.path.join(folder, *r.split("/")))}  {r}\n')
print(len(rels), 'files listed')
