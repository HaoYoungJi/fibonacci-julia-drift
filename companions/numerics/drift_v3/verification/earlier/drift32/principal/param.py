import mpmath as mp
def fibonacci(n):
    out=[1,2]
    while len(out)<=n:out.append(out[-1]+out[-2])
    return out
def knead(n):
    a,b=[1],[1,-1]
    for _ in range(2,n+1):
        a,b=b,b+a[:-1]+[-a[-1]]
    return b
def get(n,bits,power=5):
    sg=knead(n)
    Q=1<<bits
    def compare(t):
        y=Q; orient=1
        for k,sign in enumerate(sg[1:],2):
            v=y
            for _ in range(power):v=(v*v)>>bits
            y=Q-((v*t)>>bits)
            if (y>0)!=(sign>0):
                return (1 if y>0 else -1)*orient,k
            orient*= -sign
        return 0,k
    lo=Q;hi=2*Q
    for i in range(bits):
        t=(lo+hi)//2
        sign,k=compare(t)
        if sign==0:break
        if sign==1:lo=t
        else:hi=t
    print('bits',i,k,sign)
    if sign: raise ValueError("parameter prefix not matched")
    return mp.mpf(t)/Q
if __name__=='__main__':
    from pathlib import Path
    mp.mp.dps=139
    print('degree 16 control',mp.nstr(-mp.root(get(19,350,4),15),22))
    t=get(29,450)
    print('degree 32 c',mp.nstr(-mp.root(t,31),44))
    assert str(t)==Path('t29').read_text().strip()
