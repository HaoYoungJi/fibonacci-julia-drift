"""Verify the saved integer Sylvester matrix with no interval arithmetic.
This checks positive definiteness only. It does not regenerate the matrix.
"""
from pathlib import Path
from math import gcd

def test():
    f=Path(__file__).with_name("sylvester_matrix.txt")
    lines=f.read_text().splitlines()
    scale=int(lines[0])
    a=[list(map(int,l.split())) for l in lines[1:]]
    n=len(a)
    if n!=61 or scale!=10000*(1<<88):raise ValueError("Unexpected dimension or scale")
    if any(len(row)!=n for row in a):raise ValueError("Bad row")
    if a!=[list(r) for r in zip(*a)]:raise ValueError("Matrix is not symmetric")
    # From the last row up take a positive multiple of the Schur
    # complement. Divide out the gcd to keep integer sizes bounded.
    pivots=[]
    while a:
        p=a[-1][-1]
        if p<=0:raise ArithmeticError("Nonpositive pivot")
        pivots.append(p)
        b=[[p*x-row[-1]*u for x,u in zip(row[:-1],a[-1][:-1])] for row in a[:-1]]
        if not b:break
        common=0
        for row in b:
            for x in row:
                common=gcd(common,x)
        if common<=0:raise ArithmeticError("Degenerate complement")
        a=[[x//common for x in row] for row in b]
    if len(pivots)!=n:raise ValueError('Bad dimension')
    print('Exact positive definiteness checked in reverse order on all',n,'coordinates.')
if __name__=='__main__':test()
