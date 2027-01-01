"""Outward rational enclosures for the paired integral. Python 3, integers only."""
from fractions import Fraction as Q

def enclose(a, b, N=50000, unit=10**40):
    if not (0 <= 2*a <= b and b>0 and N>=1):
        raise ValueError("Use 0 <= s=a/b <= 1/2")
    lo = hi = unit
    sum_lo = sum_hi = 0
    for j in range(N+1):
        A = 4*j+2
        B = A+2
        den1, den2 = A*(A*b-a), B*(B*b+a)
        num,den = b*(den2-den1),den1*den2
        sum_lo += lo*num//den
        sum_hi += (hi*num+den-1)//den
        num,den=(A+4)**2,(A+2)**2
        lo=lo*num//den
        hi=(hi*num+den-1)//den
    return (8*Q(333,106)*sum_lo/unit,
            8*Q(355,113)*sum_hi/unit + Q(8,N))

def run():
    for a,b,target in [(364,1000,'8.117'),(3696,10000,'8.15')]:
        lo,hi=enclose(a,b)
        if hi >= Q(target):raise ArithmeticError(hi)
        print('s =',Q(a,b),'   exact upper =',hi, ' < ',target)
    if not Q('4.2371')*Q('.364')>Q('1.54'):raise ArithmeticError
    if not Q('4.2371')*Q('.3696')>Q('1.566'):raise ArithmeticError
    print('Threshold conversion passed')
if __name__=='__main__':run()
