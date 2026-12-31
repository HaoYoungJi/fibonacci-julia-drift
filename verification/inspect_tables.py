"""Integer checks for the three cell lists in Appendix I."""
from pathlib import Path
from fractions import Fraction
if not __debug__:
    raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parent
for ell,m,expected,nt in [(32,24,9826,10060608),(64,40,39903,163438974),(128,108,296607,65614549)]:
    directory=root/('ab32/base' if ell==32 else 'high/'+str(ell))
    lines=(directory/f'candidate{m}.txt').read_text().splitlines()
    groups=set()
    unique=set()
    top=Fraction()
    omit=0
    for line in lines:
        i,j,l,p,w=map(int,line.split())
        assert j>=0 and l>=0 and p in (0,1) and w>0
        den=m<<l
        unique.add((i,j,l,p))
        if p:
            assert 12*(j+1)<=13*den
            top=max(top,Fraction(j+1,den))
            omit+=1
        if ell==128:
            a,b=12*i//den,12*j//den
            assert a*den<=12*i<12*(i+1)<=(a+1)*den
            assert b*den<=12*j<12*(j+1)<=(b+1)*den
            groups.add((a,b))
    assert len(unique)==len(lines)==expected
    terms=ell**2*expected-omit
    if ell==128:
        near=sum(1 for j in range(128) for k in range(128)
                 if (j<=4 and min(k%64,(-k)%64)<=3) or (j<=10 and min(k%64,(-k)%64)<=1))
        assert near==106 and len(groups)==2101
        terms=len(groups)*(ell**2-near)+near*expected-omit
    print(ell,'cells',expected,'max state-1 angle',top,'omissions',omit,'groups',len(groups),'terms',terms,flush=True)
    assert terms==nt
print("Cell table checks passed.")
