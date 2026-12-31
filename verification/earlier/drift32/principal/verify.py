"""Audit saved levels independently of the code computing the dynamics."""
from collections import Counter
from pathlib import Path

rows = [list(map(int,line.split()[2:])) for line in Path("traces9.txt").read_text().splitlines()]
assert len(rows)==16000
for row in rows:
    assert row[0]==9 and 2<=len(row)<=33
    assert all(1<n<24 for n in row[:-1])
    assert row[-1] in (1,24) or len(row)==33
    assert all(b>=a-1 for a,b in zip(row,row[1:]))
def totals(rows,cap,k):
    counts=Counter()
    perstep=[Counter() for _ in range(k)]
    for row in rows:
        for j,(a,b) in enumerate(zip(row[:k],row[1:])):
            n=min(cap,b)
            perstep[j][n-a]+=1
            if n in (1,cap):break
        counts[n]+=1
    disp=sum((x-9)*m for x,m in counts.items())
    steps=sum(sum(v.values()) for v in perstep)
    active=sum(m for x,m in counts.items() if 1<x<cap)
    active_disp=sum((x-9)*m for x,m in counts.items() if 1<x<cap)
    print(cap,k,steps,disp,disp/steps,counts[1],counts[cap],active,
          'end means',disp/len(rows), (disp+8*counts[1])/(len(rows)-counts[1]), active_disp/active)
    return perstep,disp,steps
for cap,k,name in [(16,16,'cap16'),(20,16,'cap20'),(24,16,'full9'),(24,32,'trace9')]:
    perstep,disp,steps=totals(rows,cap,k)
    log=Path(name+'.log').read_text().splitlines()
    assert [steps,disp]==list(map(int,log[0].split()[1:4:2]))
    for j,p in enumerate(perstep):
        hist=list(map(int, log[j+2].split(" hist ")[1].split()))
        assert [p[i-1] for i in range(len(hist))]==hist
print("All histograms agree.")
