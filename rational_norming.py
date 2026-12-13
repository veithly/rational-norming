"""Exact norming constants on finite rational grids in [0,1].

check(nodes, degree, loss) decides whether every real polynomial of degree
at most degree has uniform norm <= loss times the grid sup. Returns
(ok, certificates); a failure certificate ends with an exact rational
point, witness polynomial (coefficients in ascending powers), and value.
All arithmetic is rational. Intended for modest degrees, not huge grids.
"""
from fractions import Fraction as Q
from math import prod


def _rational(x):
    if isinstance(x, float):
        raise TypeError("use fractions or decimal strings, not binary floats")
    return Q(x)


def _eval(c, x):
    value = Q(0)
    for a in reversed(c):
        value = x * value + a
    return value


def _product(roots):
    c = [Q(1)]
    for r in roots:
        c = [x - r*y for x,y in zip([Q(0)] + c, c + [Q(0)])]
    return c


def _weights(B, x):
    return tuple(prod(((x-z)/(y-z) for z in B if z != y), start=Q(1)) for y in B)


def _interpolate(B, signs):
    c = [Q(0)] * len(B)
    for y,s in zip(B, signs):
        p = _product(z for z in B if z != y)
        w = s / _eval(p, y)
        c = [a + w*b for a,b in zip(c,p)]
    return tuple(c)


def _trim(c):
    c = list(c)
    while c and c[-1] == 0:
        c.pop()
    return c


def _derivative(c):
    return _trim(i*a for i,a in enumerate(c) if i)


def _mod(p, q):
    p = _trim(p)
    while len(p) >= len(q):
        k = len(p)-len(q)
        f = p[-1] / q[-1]
        for j,v in enumerate(q):
            p[k+j] -= f*v
        p = _trim(p)
    return p


def _root_count(c, a, b):
    """Distinct real roots in (a,b); neither endpoint may be a root."""
    if not (_eval(c,a) and _eval(c,b)):
        raise ValueError("root at endpoint")
    p = _trim(c)
    seq = [p]
    q = _derivative(p)
    while q:
        seq.append(q)
        p,q = q, [-x for x in _mod(p,q)]

    def variations(x):
        signs = [v > 0 for f in seq if (v := _eval(f,x))]
        return sum(s != t for s,t in zip(signs,signs[1:]))
    return variations(a)-variations(b)


def contacts(nodes, d, u):
    """Exchange one contact at a time, decreasing the interpolation cost."""
    B = nodes[:d+1]
    pivots = 0
    while True:
        m = _weights(B,u)
        signs = tuple(1 if x > 0 else -1 for x in m)
        c = _interpolate(B,signs)
        y = max(nodes,key=lambda x: abs(_eval(c,x)))
        h = _eval(c,y)
        if abs(h) <= 1:
            return B,c,pivots
        v = tuple((1 if h>0 else -1)*z for z in _weights(B,y))
        step,i = min((x/z,i) for i,(x,z) in enumerate(zip(m,v)) if x*z>0)
        D = tuple(sorted(B[:i]+B[i+1:]+(y,)))
        # Exact pivot identity (the added node receives mass +/- step).
        assert sum(map(abs,_weights(D,u))) == sum(map(abs,m))-step*(abs(h)-1)
        B = D
        pivots += 1


def check(nodes, degree, loss):
    """Decision and audit data. Loss must be rational and >=1."""
    E = tuple(sorted(set(map(_rational,nodes))))
    K = _rational(loss)
    if not isinstance(degree,int) or degree<0 or not E or E[0]<0 or E[-1]>1 or K<1:
        raise ValueError("need a nonempty grid in [0,1], integral degree >=0 and loss >=1")
    if len(E)<=degree:
        c = tuple(_product(E))
        x = E[0]/2 if E[0]>0 else (E[0]+E[1])/2 if len(E)>1 else Q(1)
        return False,[dict(point=x,polynomial=c,value=abs(_eval(c,x)))]
    records=[]
    for a,b in zip((Q(0),)+E,E+(Q(1),)):
        if a==b:
            continue
        mid=(a+b)/2
        basis,c,steps = contacts(E,degree,mid)
        row=dict(gap=(a,b),basis=basis,polynomial=c,pivots=steps)
        records.append(row)
        bad=None
        if a not in E or b not in E:
            x=a if a not in E else b
            if _eval(c,x)>K:
                bad=x
        elif degree>=2:
            if K==1:
                bad=mid
            else:
                f=(c[0]-K,)+c[1:]
                row["roots"]=_root_count(f,a,b)
                # Both ends < K; one double root means equality at peak.
                if row["roots"]==2:
                    lo,hi=a,b
                    g=_derivative(c)
                    while bad is None:
                        x=(lo+hi)/2
                        if _eval(c,x)>K:
                            bad=x
                        elif _eval(g,x)>0:
                            lo=x
                        else:
                            hi=x
        if bad is not None:
            row.update(point=bad,value=_eval(c,bad))
            return False,records
    return True,records
