from setup_grid import *
# Evaluate the first coefficient in the ORIGINAL coordinate.
ctx.cap=2
z=r*S([0,1])
y=P([B(1),x[2]+B(0,eps)],phi(z)/R)
X=(om*(y.log()-(A+Z)/2)).tan()/k
D=(X[1]/(1-X[0]**2))**2
assert lam<B('.89') and q>a
for m in range(1,30):
    r2=lam**2/(1-lam**2)
    c1=(1+lam)*lam**(2*m+1)
    c2=r2*lam**(4*m-2)
    # H(M1)<=H(Omega), so subtract the first term first
    Z1=c2+max(B(0),(c1-c2*lam).upper())*D
    if Z1<B('.009'):
        assert m<=16
        print("RETURN_TAIL",L,m,D.str(7),Z1.str(7));break
else:
    raise ArithmeticError('Insufficient lower bound on the excursion difference')
