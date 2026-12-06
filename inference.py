"""Exact linear projections for ADC probability bands with shared setting offsets.

Inputs should be integers or fractions.Fraction (strings such as '1/3' also work).
Rows represent a*x <= bound, strict=True changes <= to <.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import isqrt


class Empty(ValueError):
    """The bands and external constraints are jointly infeasible."""


@dataclass(frozen=True)
class Row:
    a: tuple
    bound: F
    strict: bool = False


def canonical(rows):
    tight = {}
    for a, b, strict in ((r.a, r.bound, r.strict) for r in rows):
        scale = next((abs(x) for x in a if x), None)
        if scale is None:
            if b < 0 or (not b and strict):
                raise Empty("A constant constraint is false")
            continue
        scale = F(scale)
        a = tuple(x/scale for x in a)
        b = F(b)/scale
        old = tight.get(a)
        if old is None or b < old[0] or (b == old[0] and strict):
            tight[a] = (b,strict)
    return [Row(a,b,s) for a,(b,s) in tight.items()]


def eliminate(rows, k):
    pos, neg, carrying = [], [], []
    for r in rows:
        x = r.a[k]
        coeff = r.a[:k] + r.a[k+1:]
        if x == 0:
            carrying.append(Row(coeff,r.bound,r.strict))
        else:
            t = abs(x)
            reduced = Row(tuple(y/t for y in coeff),r.bound/t,r.strict)
            (pos if x>0 else neg).append(reduced)
    for p,n in product(pos,neg):
        carrying.append(Row(tuple(a+b for a,b in zip(p.a,n.a)),
                            p.bound+n.bound,p.strict or n.strict))
    return canonical(carrying)


def project(rows, objective):
    """Return ((lower,attained),(upper,attained)), with None for an infinite end."""
    c = tuple(map(F,objective))
    n = len(c)
    rows = list(rows)
    if any(len(r.a)!=n for r in rows):
        raise ValueError('Dimension mismatch')
    extended = [Row(tuple(map(F,r.a))+(F(0),),F(r.bound),r.strict) for r in rows]
    # Append y=c*x and eliminate all x coordinates, leaving y.
    t = c+(F(-1),)
    extended += [Row(t,F(0)),Row(tuple(-a for a in t),F(0))]
    extended = canonical(extended)
    while n:
        def score(k):
            return sum(r.a[k]>0 for r in extended)*sum(r.a[k]<0 for r in extended)
        k = min(range(n),key=score)
        extended = eliminate(extended,k)
        n -= 1
    ends = [(None,False),(None,False)]
    for r in extended:
        a = r.a[0]
        ends[int(a>0)] = (r.bound/a,not r.strict)
    return tuple(ends)


def band_cells(bands):
    """Validate and flatten a rectangular array of closed probability bands."""
    if not bands or not bands[0] or any(len(row)!=len(bands[0]) for row in bands):
        raise ValueError('Expected a nonempty rectangular threshold-by-setting array')
    cells = []
    for i,row in enumerate(bands):
        for j,(lo,hi) in enumerate(row):
            lo,hi=F(lo),F(hi)
            if not 0<=lo<=hi<=1:
                raise ValueError('Invalid probability interval')
            if hi==0 or lo==1:
                raise Empty('Strictly increasing full-support CDF cannot take this value')
            cells.append((i,j,lo,hi))
    return cells


def comparisons(bands):
    cells = band_cells(bands)
    return [(i,j,k,l,hi<lo) for i,j,_,hi in cells for k,l,lo,_ in cells
            if (i,j)!=(k,l) and hi<=lo]


def joint(bands, offsets):
    """Variable order T[0:k], then actual shifts a[0:m]. Add anchors separately."""
    edges=comparisons(bands)
    k,m=len(bands),len(bands[0])
    if len(offsets)!=m:
        raise ValueError('One offset interval per setting is required')
    rows=[]
    def add(terms,b,strict=False):
        coeff=[F(0)]*(k+m)
        for idx,value in terms:
            coeff[idx] += value
        rows.append(Row(tuple(coeff),F(b),strict))
    for i in range(k-1):
        add([(i,1),(i+1,-1)],0,True)
    for j,(lo,hi) in enumerate(offsets):
        lo,hi=F(lo),F(hi)
        if lo>hi: raise ValueError('Reversed offset bounds')
        add([(k+j,1)],hi)
        add([(k+j,-1)],-lo)
    for i,j,t,l,strict in edges:
        add([(i,1),(t,-1),(k+j,-1),(k+l,1)],0,strict)
    return canonical(rows)


def accepts(bands, offsets, thresholds):
    """Independent, faster exact membership oracle using strict-cycle detection."""
    if len(thresholds)!=len(bands) or len(offsets)!=len(bands[0]):
        raise ValueError('Dimension mismatch')
    T=list(map(F,thresholds))
    if any(a>=b for a,b in zip(T,T[1:])):
        return False
    try:
        pairs=comparisons(bands)
    except Empty:
        return False
    n=len(offsets)+1
    edges=[(j,l,T[k]-T[i],int(strict)) for i,j,k,l,strict in pairs]
    root=n-1
    for j,(lo,hi) in enumerate(offsets):
        lo,hi=F(lo),F(hi)
        if lo>hi: raise ValueError('Reversed offset bounds')
        edges += [(root,j,hi,0),(j,root,-lo,0)]
    return feasible_graph(n,edges)


def feasible_graph(n,edges):
    # A strict edge contributes (b,-1), understood lexicographically.
    # A cycle is forbidden iff its weight is lexicographically negative.
    d=[(F(0),0)]*n
    for _ in range(n):
        changed=False
        for i,j,b,s in edges:
            value=(d[i][0]+b,d[i][1]-s)
            if value<d[j]:
                d[j]=value
                changed=True
        if not changed: return True
    return False


def ln_upper(x):
    """Rational upper bound on log(x), x>=1, via the atanh series."""
    x=F(x)
    if x<1: raise ValueError('Expected x>=1')
    k=x.numerator.bit_length()-x.denominator.bit_length()
    if x<2**k: k-=1
    def approx(y):
        z=(y-1)/(y+1)
        p=z
        accum=F(0)
        for i in range(20):
            accum+=p/(2*i+1)
            p*=z*z
        return 2*(accum+p/(41*(1-z*z)))
    return k*approx(F(2)) + approx(x/2**k)


def histogram_bands(histograms,alpha=F(1,20),grid=10**6):
    """Outward-rounded DKW bands; histograms[j] contains individual ADC code counts."""
    alpha=F(alpha)
    if not 0<alpha<1 or not isinstance(grid,int) or grid<=0:
        raise ValueError('Require 0<alpha<1, positive integer rounding grid')
    if not histograms or len(histograms[0])<2:
        raise ValueError('Require settings and at least two codes')
    nc=len(histograms[0])
    log_bound=ln_upper(2*len(histograms)/alpha)
    bands=[[] for _ in range(nc-1)]
    for counts in histograms:
        if len(counts)!=nc or any(not isinstance(k,int) or k<0 for k in counts):
            raise ValueError('Require nonnegative integer counts and equal code alphabet')
        n=sum(counts)
        if not n: raise ValueError('Each included setting needs a positive sample size')
        square=grid**2*log_bound/(2*n)
        q=isqrt(square.numerator//square.denominator)
        if q*q<square: q+=1
        radius=F(q,grid)
        cumulative=0
        for i,k in enumerate(counts[:-1]):
            cumulative+=k
            p=F(cumulative,n)
            bands[i].append((max(F(0),p-radius),min(F(1),p+radius)))
    return bands


def compact_edges(bands, offsets):
    """Yield sparse graph weights as (tail,head,threshold index,sign,constant,strict).
    Graph variables are b_j=-a_j, Q_p for internal probability endpoints, and
    a reference. Hence the bounds for b_j are [-B_j,-A_j].
    """
    cells=band_cells(bands)
    m=len(bands[0])
    if len(offsets)!=m: raise ValueError('Dimension mismatch')
    levels=sorted({v for _,_,lo,hi in cells for v in (lo,hi) if 0<v<1})
    node={v:m+i for i,v in enumerate(levels)}
    root=m+len(levels)
    edges=[]
    for low,high in zip(levels,levels[1:]):
        edges.append((node[high],node[low],None,0,F(0),True))
    for i,j,lo,hi in cells:
        if lo>0: edges.append((j,node[lo],i,1,F(0),False))
        if hi<1: edges.append((node[hi],j,i,-1,F(0),False))
    for j,(lo,hi) in enumerate(offsets):
        lo,hi=F(lo),F(hi)
        if lo>hi: raise ValueError('Reversed offset bounds')
        edges += [(root,j,None,0,-lo,False),(j,root,None,0,hi,False)]
    return root+1, edges


def accepts_compact(bands, offsets, thresholds):
    """Exact graph membership using O(Km) vertices and edges."""
    if len(thresholds)!=len(bands): raise ValueError('Dimension mismatch')
    T=list(map(F,thresholds))
    if any(x>=y for x,y in zip(T,T[1:])): return False
    try:
        n,spec=compact_edges(bands,offsets)
    except Empty:
        return False
    edges=[(i,j,b if k is None else b+s*T[k],int(strict))
           for i,j,k,s,b,strict in spec]
    return feasible_graph(n,edges)


def sparse_joint(bands,offsets):
    """Return (dimension, sparse_rows) in order T_i, -a_j, Q_p for increasing p.
    Each sparse row comprises {column: coefficient}, RHS, and a strict flag.
    Only O(Km) nonzero coefficients and rows are generated after endpoint sorting.
    """
    K=len(bands)
    n,edges=compact_edges(bands,offsets)
    root=n-1
    rows=[({i:1,i+1:-1},F(0),True) for i in range(K-1)]
    for tail,head,k,sign,b,strict in edges:
        a={}
        if tail!=root: a[K+tail]=-1
        if head!=root: a[K+head]=1
        if k is not None: a[k]=-sign
        rows.append((a,b,strict))
    return K+root,rows
