"""Exact two-threshold ADC spacing projection with a known density floor.

All inputs are integers, rational strings, or fractions. At setting d, rows
give closed cumulative probability bands for the lower and upper threshold.
"""
from dataclasses import dataclass
from fractions import Fraction as Q


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q
    lo_closed: bool = True
    hi_closed: bool = True

    def __str__(self):
        return f"{'[' if self.lo_closed else '('}{self.lo}, {self.hi}{']' if self.hi_closed else ')'}"

    def contains(self, x):
        return (self.lo < x or self.lo_closed and self.lo == x) and (
            x < self.hi or self.hi_closed and x == self.hi)

    def nonempty(self):
        return self.lo < self.hi or self.lo == self.hi and self.lo_closed and self.hi_closed

    def constrain(self, a, b, strict):
        """Intersect with a*z+b < 0 if strict, and <= 0 otherwise."""
        if not a:
            return self if b < 0 or not strict and b == 0 else None
        v = -b/a
        lo, hi, lc, hc = self.lo, self.hi, self.lo_closed, self.hi_closed
        if a > 0:
            if v < hi:
                hi, hc = v, not strict
            elif v == hi:
                hc = hc and not strict
        else:
            if v > lo:
                lo, lc = v, not strict
            elif v == lo:
                lc = lc and not strict
        item = Interval(lo,hi,lc,hc)
        return item if item.nonempty() else None


@dataclass(frozen=True)
class Cell:
    slope: int
    offset: Q
    band: Interval

    def x(self, z):
        return self.slope*z+self.offset


def cells_for(rows, length, span):
    rows = list(rows)
    if length <= 0 or span < 0 or not rows:
        raise ValueError("require positive spacing range, nonnegative span, and data")
    free = Interval(Q(0),Q(1),False,False)
    cells = [Cell(0,-span,free), Cell(0,length,free)]
    for d, low_lo, low_hi, high_lo, high_hi in rows:
        d = Q(d)
        if not 0 <= d <= span:
            raise ValueError("test offset outside the supplied hardware span")
        for slope, a, b in [(0,low_lo,low_hi),(1,high_lo,high_hi)]:
            a, b = Q(a), Q(b)
            if not 0 <= a <= b <= 1:
                raise ValueError("data require a closed subinterval of [0,1]")
            cells.append(Cell(slope,-d,Interval(a,b)))
    return cells


def chamber(cells, rho, interval):
    sample=(interval.lo+interval.hi)/2
    result=interval
    for i in cells:
        for j in cells:
            if i.x(sample)>j.x(sample):
                continue
            # p_j >= p_i + rho*(x_j-x_i). On ties, both directions occur.
            a=rho*(j.slope-i.slope)
            b=i.band.lo-j.band.hi+rho*(j.offset-i.offset)
            result=result.constrain(a,b,not i.band.lo_closed or not j.band.hi_closed)
            if result is None:
                return None
    return result


def coalesce(parts):
    result=[]
    for part in parts:
        if part is None:
            continue
        if not result:
            result.append(part)
            continue
        prev=result[-1]
        if prev.hi==part.lo and (prev.hi_closed or part.lo_closed):
            result[-1]=Interval(prev.lo,part.hi,prev.lo_closed,part.hi_closed)
        else:
            result.append(part)
    return result


def project(rows, length, span, rho):
    length, span, rho = map(Q,(length,span,rho))
    if rho<=0:
        raise ValueError("the strict-order proof requires a positive density floor")
    cells=cells_for(rows,length,span)
    cuts={Q(0),length}
    for i in cells:
        for j in cells:
            if i.slope!=j.slope:
                z=(j.offset-i.offset)/(i.slope-j.slope)
                if 0<z<length:
                    cuts.add(z)
    cuts=sorted(cuts)
    pieces=[]
    for a,b in zip(cuts,cuts[1:]):
        pieces.append(chamber(cells,rho,Interval(a,b,False,False)))
        # z=0 is outside the physical model, z=L is admissible.
        pieces.append(chamber(cells,rho,Interval(b,b,True,True)))
    return coalesce(pieces)
