"""Tiny check logger: every number that goes into a table is logged with its source and an independent recomputation."""
import json, os
PATH = '<HOME>/rev/work/chk'
class Log:
    def __init__(self, name):
        self.name, self.rows = name, []
    def add(self, table, item, value, recomputed, source, method, tol=1e-9):
        try:
            ok = abs(float(value) - float(recomputed)) <= tol
        except Exception:
            ok = str(value) == str(recomputed)
        self.rows.append(dict(table=table, item=item, value_in_table=value, independent_recomputation=recomputed,
                              status='PASS' if ok else 'FAIL', source=source, method=method))
        if not ok:
            print('!! CHECK FAILED', table, item, value, recomputed)
    def ref(self, table, item, value, shipped, source, method, tol=1e-9):
        """compare with a number that was reported earlier (shipped file or manuscript v13)"""
        self.add(table, item, value, shipped, source, method, tol)
    def find(self, topic, text):
        self.findings = getattr(self, 'findings', [])
        self.findings.append(dict(topic=topic, finding=text))
    def save(self):
        json.dump(self.rows, open(f'{PATH}/{self.name}.json', 'w'), indent=1, default=str)
        json.dump(getattr(self, 'findings', []), open(f'{PATH}/{self.name}_findings.json', 'w'), indent=1, default=str)
        print(f'[{self.name}] {len(self.rows)} checks, FAIL={sum(r["status"]=="FAIL" for r in self.rows)}')
