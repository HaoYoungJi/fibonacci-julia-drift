"""Sensitivity to long jumps, initialization and batches. Standard library only."""
from collections import Counter
from pathlib import Path
from statistics import mean, stdev
from math import sqrt
root=Path(__file__).resolve().parent
for ell in (32,64,128,256,512):
    hist=Counter()
    samples=[]
    long_means=[]
    for batch in 'ab':
        lines=(root/f'{batch}{ell}.txt').read_text().splitlines()
        assert len(lines)==300
        for i,line in enumerate(lines):
            fields=line.split()
            quarters=[int(x) for x in fields[:4]]
            row=Counter()
            for entry in fields[4:]:
                r,c=map(int,entry.split(':'))
                assert r>=0 and c>0 and r not in row
                row[r]=c
            n=sum(row.values())
            assert n==(80000 if ell<256 else 160000)
            assert sum((r-2)*c for r,c in row.items())==sum(quarters)
            hist.update(row)
            samples.append(sum(quarters)/n)
            long_means.append(sum((r-2)*c for r,c in row.items() if r>=64)/n)
    total=sum(hist.values())
    drift=sum((r-2)*c for r,c in hist.items())/total
    assert abs(mean(samples)-drift)<1e-13
    print('degree',ell,'total',total,'max',max(hist),'mean',drift,'orbit SE',stdev(samples)/sqrt(len(samples)))
    for label,vals in [('batch A',samples[:300]),('batch B',samples[300:]),('large start',samples[::2]),('small start',samples[1::2])]:
        print(label,'mean',mean(vals),'min',min(vals),'max',max(vals))
    print('r >= 64 | total contribution',mean(long_means),'between-orbit SE',stdev(long_means)/sqrt(len(long_means)),'A',mean(long_means[:300]),'B',mean(long_means[300:]))
    gain=sum((r-2)*c for r,c in hist.items() if r>2)
    loss=2*hist[0]+hist[1]
    print('gain',gain,'loss',loss,'tail fraction of gain',mean(long_means)*total/gain,'tail factor for balance if the other contributions are fixed',1-drift/mean(long_means))
    for cutoff in sorted(set([16,32,64,128,256,512,ell])):
        events=sum(c for r,c in hist.items() if r>=cutoff)
        net=sum((r-2)*c for r,c in hist.items() if r>=cutoff)
        print('r >=',cutoff,'count',events,'net',net,'contribution',net/total,'remaining mean',(drift*total-net)/(total-events))
    for jump in (ell,10*ell,100*ell):
        print('hypothetical extra returns with r =',jump,'to offset observed deficit',(-sum((r-2)*c for r,c in hist.items())+jump-3)//(jump-2))
