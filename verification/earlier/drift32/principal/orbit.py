from param import mp,fibonacci,knead
import struct
mp.mp.dps=88
t=mp.mpf(open('t29').read())
S=fibonacci(24)
d=mp.mpf(0)
sg=knead(24)
rec=mp.inf
with open('orbit.bin','wb') as f:
    for k in range(S[-1]+1):
        if k:
            assert (sg[k-1]>0)==(d>0)
            assert (k in S)==(abs(d)<rec)
            if k in S:
                print(S.index(k),k,mp.nstr(d,14),mp.nstr(abs(d)/rec,14))
                rec=abs(d)
        f.write(struct.pack('dd',float(d),float((d-1)/d) if k else 0))
        d=1-t*d**32
