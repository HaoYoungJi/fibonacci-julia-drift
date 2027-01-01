from row import *
from multiprocessing import get_context
def group(ids):
    best=(-1,None)
    for a in ids:
        _,v,_=verify(a)
        best=max(best,(v,a))
    return len(ids),best
if __name__=='__main__':
    groups={}
    for v in data:
        i,j,l,p=v
        d=(M//FAR)<<l
        groups.setdefault((i//d,j//d),[]).append(v)
    print('degree',L,'prec',ctx.prec,'cells',len(data),'classes',sizes,len(groups),flush=True)
    best=(-1,None);n=0
    with get_context('fork').Pool(int(sys.argv[1])) as pool:
        for k,(nc,b) in enumerate(pool.imap_unordered(group,sorted(groups.values(),key=len,reverse=True)),1):
            n+=nc;best=max(best,b)
            if k%50==0:print(k,n,best,flush=True)
    assert n==len(data)
    print('FULL PASS',n,n*J*L-sum(p for i,j,l,p in data),best,flush=True)
