"""Tiny shared check harness: every stage check prints PASS/WARN/FAIL lines and exits non-zero on any FAIL."""
import sys
R = []
def check(name, ok, detail="", sev="FAIL"):
    R.append((name, "PASS" if ok else sev, detail)); print(f"{'PASS' if ok else sev:5s} {name}" + (f"  [{detail}]" if detail else ""), flush=True)
def done(stage):
    nf = sum(1 for r in R if r[1] == "FAIL"); nw = sum(1 for r in R if r[1] == "WARN")
    print(f"=== {stage}: {len(R)} checks, {nf} FAIL, {nw} WARN -> {'CLEARED' if nf == 0 else 'BLOCKED - do not continue'}", flush=True)
    sys.exit(1 if nf else 0)
