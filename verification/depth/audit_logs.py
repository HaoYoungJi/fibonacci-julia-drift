"""Inspect the selected replay, independently reading the hexadecimal rows."""
from fractions import Fraction as F
from pathlib import Path
import json, sys
if not __debug__:
    raise RuntimeError("Assertions must be enabled")
root=Path(sys.argv[1] if len(sys.argv)>1 else "logs")
rec=[json.loads(line) for line in (root/"phases.jsonl").read_text().splitlines()]
expected={p+str(i) for p,a,b in [('integrity',0,3),('local',0,4),
          ('ikernel',2,6),('geometry',0,5),('accounting',0,6)] for i in range(a,b)}
assert len(rec)==len(expected) and {r["job"] for r in rec}==expected
assert all(r["status"]==0 and (root/(r["job"]+".log")).is_file() for r in rec)
def readhex(line):
    m,e=line.split("p")
    i,_,f=m.partition(".")
    return F(int(i+f,16))*F(2)**(int(e)-4*len(f))
rows=[readhex(r) for r in (root/"rows.txt").read_text().splitlines()]
a=json.loads((root/"accounting5.log").read_text())
k=json.loads((root/"ikernel5.log").read_text())
assert len(rows)==k["rows"]==5905 and min(rows)==F(k["fresh_minimum"])
A=F(a["A3_upper"])
gamma=F(k["paper_gamma"])
assert A==F(23788665,536870912) and gamma==F(a["gamma_lower"])
assert A < gamma < min(rows) and A/gamma==F(a["theta_upper"])
print(len(rec),"selected jobs exited successfully.")
print(len(rows),"rows. Exact minimum",min(rows))
print("A3 upper",A,"paper gamma",gamma,"ratio",A/gamma,float(A/gamma))
