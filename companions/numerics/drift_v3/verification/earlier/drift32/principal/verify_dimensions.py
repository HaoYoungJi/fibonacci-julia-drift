"""Recount both dimensions without running the numerical dynamics."""
from pathlib import Path
from collections import Counter
for f in ['real','plane','real48','plane48','start_real','start_plane']:
    first,second=Path(f+'.log').read_text().splitlines()[:2]
    h=first.split()
    total=int(h[1])*int(h[5])
    d,b,u,s=map(int,second.split()[1:6:2]+second.split()[-1:])
    assert d+b+u==total
    assert abs((s-d)/total-float(h[9])) < 1e-9
    print(f,total,'down,flat,up',d/total,b/total,u/total,'mean positive jump',s/u,'net',(s-d)/total)
for data,logged in [('traces9.txt','trace9.log'),('real_traces9.txt','real_finite.log')]:
    paths=[list(map(int,line.split()[2:])) for line in Path(data).read_text().splitlines()]
    assert len(paths)==16000
    for path in paths:
        assert path[0]==9 and 2<=len(path)<=33
        assert all(1<n<24 for n in path[:-1]) and 1<=path[-1]<=24
        assert path[-1] in (1,24) or len(path)==33
        assert all(b>=a-1 for a,b in zip(path,path[1:]))
    log=Path(logged).read_text().splitlines()
    n=sum(len(path)-1 for path in paths)
    s=sum(path[-1]-9 for path in paths)
    a=sum(path[-1]==1 for path in paths)
    b=sum(path[-1]==24 for path in paths)
    assert [n,s]==list(map(int,log[0].split()[1:4:2]))
    assert [a,b,len(paths)-a-b]==list(map(int,log[1].split()[-5::2]))
    for j in range(32):
        h=Counter(path[j+1]-path[j] for path in paths if len(path)>j+1)
        given=list(map(int,log[2+j].split(" hist ")[1].split()))
        assert sum(given)==sum(h.values())
        assert given==[h[k-1] for k in range(len(given))]
    print(data,n,s,s/n,'lower upper undecided',a,b,len(paths)-a-b)
