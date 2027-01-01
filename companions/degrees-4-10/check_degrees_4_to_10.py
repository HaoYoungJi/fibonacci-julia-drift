"""Exact rational checks in Zero area for Fibonacci Julia sets of degrees 4, 6, 8 and 10.

Run with Python 3.9+ and assertions enabled. No input files or third-party
packages are needed. Add --check-tex to compare the printed tables in the
adjacent TeX file with these inputs. The assertions concern the elementary
estimates only. They do not verify the analytic proof or compute the drift.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
import re
from math import factorial as fac

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def row(s):
    return tuple(F(t) for t in s.split())


def log_bounds(y):
    """Scale by a power of two, then use the two bounds in the elementary verification section."""
    assert y > 0
    j = 0
    while y > 2:
        y /= F(2)
        j += 1
    while y < 1:
        y *= 2
        j -= 1

    def core(v):
        w = (v-1)/(v+1)
        p = 2*sum(w**(2*i+1)/(2*i+1) for i in range(8))
        return p, p + 2*w**17/(17*(1-w*w))

    a, b = core(y)
    u, v = core(F(2))
    return a+min(j*u, j*v), b+max(j*u, j*v)


def atan_small(y):
    p = y-y**3/3+y**5/5
    return p-y**7/7, p


def pi_bounds():
    # Machin's identity and alternating series, twelve terms each.
    def parts(v):
        p = sum((-1)**j*v**(2*j+1)/(2*j+1) for j in range(12))
        return p, p+v**25/25
    a, b = parts(F(1, 5))
    c, d = parts(F(1, 239))
    return 16*a-4*d, 16*b-4*c


def tangent(s):
    m = F(3, 5)
    assert abs(s) < m
    p = sum((-1)**j*s**(2*j+1)/fac(2*j+1) for j in range(5))
    q = sum((-1)**j*s**(2*j)/fac(2*j) for j in range(6))
    e, f = m**11/fac(11), m**12/fac(12)
    assert q-f > 0
    a = [(p+i)/(q+j) for i in (-e,e) for j in (-f,f)]
    return min(a), max(a)


def bounds(n, x):
    c = x/(1+x)*(F(n-1, 2*n)+x/(n*(1+x)))
    j = x*x/((1-x*x)*(1-c))*(F(n*n-1,12*n*n)
             + (x*x/(1-x*x)+x/(1+x))**2/(4*n*n))
    k = c+j*x*(2-x*x)/(1-x*x)**2
    return c, j, k


# Columns correspond to the exclusion table, excluding the degree.
EXCLUDE = {
    4: [".24 .26 .0917 .2877 .2294 .2303"],
    6: [".39 .41 .1563 .4898 .3541 .3559", ".41 .44 .1714 .5286 .3773 .4135"],
    8: [".485 .500 .2115 .6272 .4366 .4426", ".500 .550 .2558 .7041 .4876 .4999"],
    10: [".547 .548 .2547 .7079 .4893 .4897", ".548 .550 .2568 .7109 .4914 .4942",
         ".550 .555 .2622 .7186 .4970 .5032", ".555 .570 .2798 .7422 .5145 .5265",
         ".570 .620 .3595 .8228 .5850 .6016"],
}
# Each row has x_-, x_+, D, s_*, r_*, M cap, L, coarse upper bound, 1-delta.
PARAMETERS = {
    4: ".21 .24 .080 1.235 .601 2.53 2.854 .26 .27",
    6: ".35 .39 .122 1.126 .699 2.60 2.824 .44 .56",
    8: ".46 .485 .142 1.080 .750 2.67 2.890 .55 .82",
    10: ".53 .547 .151 1.056 .780 2.73 3.016 .62 .99",
}
# Rows j = 0, 1, 2 contain z, p_-, p_+, A, B, q_j, lower and upper angle bounds.
DISKS = {
    4: [".601 .3791 1.6920 -.348 .558 .460 -.303128 .465055",
         ".295 .6873 1.3296 .002 .395 .205 .002410 .341276",
         ".145 .8443 1.1598 .120 .309 .100 .108064 .271112"],
    6: [".699 .2743 1.8996 -.582 .640 .612 -.482067 .522275",
         ".437 .5307 1.5350 -.157 .486 .332 -.139546 .411671",
         ".273 .7004 1.3248 .004 .388 .200 .004450 .335240"],
    8: [".750 .2223 2.0410 -.699 .703 .702 -.560920 .563494",
         ".523 .4390 1.6830 -.244 .559 .414 -.215827 .465686",
         ".364 .5998 1.4577 -.065 .461 .275 -.057551 .392801"],
    10: [".780 .1931 2.1398 -.721 .750 .736 -.575303 .593540",
         ".577 .3836 1.7881 -.274 .617 .463 -.241750 .506283",
         ".427 .5325 1.5582 -.092 .523 .325 -.082366 .439405"],
}


def verify(n):
    l, X, D, s, r, cap, L, coarse, budget = row(PARAMETERS[n])
    N = n//2
    c = F(57,20)
    assert n in (4,6,8,10) and 1 < cap < c
    assert 0 < l < X < coarse < 1 and 0 < r < 1 < s and L > 0
    assert sum(coarse**(-j) for j in range(N)) < n*(1+coarse)
    assert 1-l**N-n*l**(N-1) > bounds(n, l)[0]
    edge = X
    for data in EXCLUDE[n]:
        i, j, k, z, top, bot = row(data)
        assert edge == i < j
        edge = j
        assert 0 < bounds(n,j)[2] < k and z > 0
        assert 0 < 1-j*(1-i**N)/n < 1
        assert (1-j*(1-i**N)/n)**n*(1+z) > 1
        assert z*(1+k*z)/(1+z) < top < bot < n*i**N
    assert edge == coarse
    C, J, _ = bounds(n,X)
    assert l/(1+l)*(F(n-1,2*n)-X*X/(n*(1-X*X))) > J/(1-X*X)
    V = l*l/(1-l*l)*F(n*n-1,12*n*n)
    assert C-V/(1+X) < D
    assert 0 < 2*D < 1-F(1,n)
    assert c*(1-X/n)**n > 1
    assert c*(1-l/(n+l/(1-X*X)))**n < s**n
    assert c*X**N*(1-X/(n+X/(1-X*X)))**n < r**n
    assert 3*X < n and X*s < 1 and (s-1)/(1-X*X*s) < 1

    def P(z):
        return 1-z/(1-D*(1-z))

    def negative(z, bound):
        e = X*(bound-1)/(n+X*X*(bound-1)/(1+X))
        assert bound > 1 and 0 < e < 1 and X*z < 1 and P(X*z) > (1-e)**n

    negative(s,cap)
    assert cap < c and P(r) > c*X**N
    k = F(9,10)
    assert L < -N*log_bounds(X)[1]
    pi0, pi1 = row("3.1415926 3.1415927")
    i, j = pi_bounds()
    assert pi0 < i < j < pi1
    a, b = atan_small(F(1,19))
    u, v = row(".7328150 .7328152")
    assert u < pi0/4-b < pi1/4-a < v
    assert log_bounds(F(19))[1]/2 < F("1.473") < pi0*2*u/L

    def angles(p):
        m, M = log_bounds(p/c)
        val = [w*(1+2*z/L) for w in [u,v] for z in [m,M]]
        assert min(val) > -u and max(val) < u
        return min(val), max(val)

    q = []
    for j, data in enumerate(DISKS[n]):
        z, p, h, A, B, radius, low, high = row(data)
        assert 0 < z < 1 and 0 < p < 1 < h
        assert r*r*X**j <= z*z and p < P(z)
        negative(z, h)
        assert -u < low < angles(p)[0] and angles(h)[1] < high < u
        assert -1 < A < B < 1 and 0 < radius < 1
        assert A*k < tangent(low)[0] and tangent(high)[1] < k*B
        assert (B-A)*(1+radius**2) < 2*radius*(1-A*B)
        q.append(radius)
    assert len(q) == 3
    total = sum(z*z for z in q[:-1]) + q[-1]**2/(1-X)
    assert total < budget < 1
    if n == 10:
        assert total == F(89624489,90600000)
        assert budget-total == F(69511,90600000)
        assert n*F(".548")**N-F(".4942") == F(".00000005843968")
        assert q[0]**2/(1-X) > 1
        assert q[0]**2+q[1]**2/(1-X) > 1
    print(f"Degree {n}. All rational checks passed. Q_2 < {total} < {budget}.")
    print(f"  Margin below the stated bound: {budget-total}.")


def compare_tex(path):
    """Check the numeric entries in the published TeX layout, without running TeX."""
    source = path.read_text(encoding="utf-8")
    # Match literal numeric rows. A layout change may require updating this parser.
    def table(key):
        marker = r"\tabtitle{" + key + "}"
        assert source.count(marker) == 1, key
        data = source.split(marker)[1].split(r"\end{tabular}", 1)[0]
        return [r.split("\\\\")[0].replace("$", "").split("&")
                for r in data.splitlines() if re.match(r"^\d+&", r)]

    degrees = (4, 6, 8, 10)
    assert table("boundtable") == [
        [str(n), *line.split()] for n in degrees for line in EXCLUDE[n]
    ], "Table 1"
    assert table("parameters") == [
        [str(n), *PARAMETERS[n].split()[:7]] for n in degrees
    ], "Table 2"
    assert table("disks") == [
        [str(n), str(j), *line.split()[:6]] for n in degrees
        for j, line in enumerate(DISKS[n])
    ], "Table 3"
    assert table("angles") == [
        [str(n)] + [s for line in DISKS[n] for s in line.split()[-2:]]
        for n in degrees
    ], "Table 4"
    for key, pos in [("x_-", 0), ("x_+", 1), (r"x_{\rm c}", 7)]:
        values = [PARAMETERS[n].split()[pos] for n in degrees]
        expected = "&".join([key, *values])
        lines = [r.strip().rstrip("\\") for r in source.splitlines()]
        assert lines.count(expected) == 1, key
    assert r"\tfrac1{100}(73,44,18,1)" in source
    assert r"\widehat Q_2=\frac{89624489}{90600000}" in source
    assert r"\frac{99}{100}-\widehat Q_2=\frac{69511}{90600000}" in source
    assert r"10(.548)^5-.4942=.00000005843968" in source
    assert r"c_*=57/20" in source and r"k=9/10" in source
    for n, delta in zip(degrees, (73, 44, 18, 1)):
        values = PARAMETERS[n].split()
        assert F(values[-1]) == 1-F(delta,100)
        q = [r.split()[5] for r in DISKS[n]]
        formula = "+".join(t+"^2" for t in q) + "/(1-"+values[1]+")"
        assert f"{n}&{formula}&<&{values[-1]}"+r"\\" in source, n
    print("TeX tables, multiplier bounds, degree 10 margins and drift coefficients agree.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check-tex", action="store_true",
                        help="also compare numeric entries with the companion paper")
    args = parser.parse_args()
    if args.check_tex:
        compare_tex(Path(__file__).with_name("fibonacci_degrees_4_to_10.tex"))
    for degree in (4, 6, 8, 10):
        verify(degree)
