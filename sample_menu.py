"""Adaptive two-transition pilot. A callback obtains two fresh cumulative counts."""
from math import ceil, log
from itertools import combinations

def locate(offsets, length, target, density, alpha, acquire):
    """acquire(offset_lo, offset_hi, n) returns counts below T_low and T_high respectively."""
    if not (0 < target <= length and 0 < density and 0 < alpha < .25):
        raise ValueError("invalid range, target, density or alpha")
    pairs = {b-a:(a,b) for a,b in combinations(sorted(set(offsets)),2) if 0<b-a<length}
    grid = sorted([0,*pairs,length])
    if max(b-a for a,b in zip(grid,grid[1:]))>target:
        raise ValueError("target is finer than the difference grid")
    j=1
    while j<len(grid)-1:
        if grid[j+1]-grid[j-1]<=target:
            grid.pop(j)
            j=max(1,j-1)
        else:
            j+=1
    widths=[]
    width=length
    while width>3*target:
        widths.append(width)
        width*=2/3
    used=0
    lo,hi=0,length
    def measure(d,e,fail):
        nonlocal used
        n=ceil(2*log(4/fail)/e**2)
        a,b=acquire(*pairs[d],n)
        if not (0<=a<=n and 0<=b<=n):
            raise ValueError("invalid cumulative counts")
        used+=2*n
        return (b-a)/n
    for i,w in enumerate(widths):
        if hi-lo<=w*2/3:continue
        d=min(grid[1:-1],key=lambda x:abs(x-(hi+lo)/2))
        e=density*w/6
        delta=measure(d,e,alpha/(2**(len(widths)-i+1)))
        if delta>e: lo=max(lo,d)
        elif delta < -e: hi=min(hi,d)
        else: lo,hi=max(lo,d-w/3),min(hi,d+w/3)
        if lo>hi:return None,used
    queries=[d for d in grid[1:-1] if lo<d<hi]
    assert len(queries)<=7
    for d in queries:
        e=density*target/2
        delta=measure(d,e,alpha/14)
        left,right=delta-e,delta+e
        lo=max(lo,d+min(left,0)/density)
        hi=min(hi,d+max(right,0)/density)
        if lo>hi:return None,used
    return (lo,hi),used

if __name__=='__main__':
    import numpy as np
    rng=np.random.default_rng(386)
    gaps=[2.4,8.0,24.76,31.9]
    menu=[0,1,2,4,5,9,14,19,24,25,30,31,32]
    for gap in gaps:
        def sample(a,b,n):
            # CDF (x+34)/68 on [-32,32] with remaining mass in positive tails.
            return rng.binomial(n,(34-a)/68),rng.binomial(n,(34+gap-b)/68)
        bracket,used=locate(menu,32,1,1/68,.05,sample)
        assert bracket and bracket[0]<=gap<=bracket[1] and bracket[1]-bracket[0]<=1+1e-10
        print(f'true {gap:.3f}; bracket {bracket}; total conversions {used}')
