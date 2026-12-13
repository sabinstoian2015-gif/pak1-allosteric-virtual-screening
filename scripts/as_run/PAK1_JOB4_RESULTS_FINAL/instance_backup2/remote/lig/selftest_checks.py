# Proves the checks can actually FAIL: breaks pilot outputs on purpose and requires the matching check to exit non-zero.
# usage (after a pilot run):  python selftest_checks.py   (works on copies in /root/molgpka/work/selftest)
import csv, os, shutil, subprocess, sys, re
W = "/root/molgpka/work"; T = W + "/selftest"; L = "/root/molgpka/remote/lig"
shutil.rmtree(T, ignore_errors=True); os.makedirs(T)
def run(script, *args): return subprocess.run([sys.executable, f"{L}/{script}", *args], capture_output=True, text=True)
res = []
def expect(name, proc, want_fail=True):
    ok = (proc.returncode != 0) == want_fail; res.append(ok); print(("OK  " if ok else "BAD ") + name + ("" if ok else "\n" + proc.stdout[-600:]))
# baseline must be clean
expect("baseline stage-2 check passes", run("check2_protonation.py", f"{W}/parents.csv", f"{W}/molgpka_states.csv"), want_fail=False)
# (a) force an N+ onto an amide nitrogen in the stage-2 table
st = list(csv.DictReader(open(f"{W}/molgpka_states.csv"))); st[0]["final_smiles"] = "CC(=O)[NH+](C)C"; st[0]["roundtrip_ok"] = "True"
w = csv.DictWriter(open(f"{T}/s.csv", "w", newline=""), fieldnames=list(st[0])); w.writeheader(); w.writerows(st)
expect("check2 FAILS when an amide N is protonated", run("check2_protonation.py", f"{W}/parents.csv", f"{T}/s.csv"))
# (b) break a bond length in the 3D file
sdf = open(f"{W}/ligands_3d.sdf").read()
m = re.search(r"(\n\s+)(-?\d+\.\d+)(\s+-?\d+\.\d+\s+-?\d+\.\d+\s+C\s)", sdf)
open(f"{T}/bad3d.sdf", "w").write(sdf[:m.start(2)] + "55.0000" + sdf[m.end(2):])
expect("check3 FAILS when one atom is moved 55 A", run("check3_3d.py", f"{W}/molgpka_states.csv", f"{T}/bad3d.sdf"))
# (c) retype a protonated N as NA in a PDBQT, and remove an HD
man = list(csv.DictReader(open(f"{W}/manifest.csv"))); os.makedirs(f"{T}/q", exist_ok=True)
for r in man: shutil.copy(r["path"], f"{T}/q/")
for r in man:
    p = f"{T}/q/{os.path.basename(r['path'])}"; t = open(p).read().splitlines()
    for i, l in enumerate(t):
        if l.startswith("ATOM") and l[77:79].strip() == "HD": t[i] = l[:77] + "H " + l[79:]; break
    else: continue
    open(p, "w").write("\n".join(t) + "\n"); break
for r in man: r["path"] = f"{T}/q/{os.path.basename(r['path'])}"
w = csv.DictWriter(open(f"{T}/m.csv", "w", newline=""), fieldnames=list(man[0])); w.writeheader(); w.writerows(man)
expect("check4 FAILS when an HD hydrogen is retyped H", run("check4_pdbqt.py", f"{W}/ligands_3d.sdf", f"{T}/m.csv"))
print("SELF-TEST", "PASS: every check can detect its own failure" if all(res) else "FAIL: a check did not behave")
sys.exit(0 if all(res) else 1)
