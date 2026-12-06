"""Demonstrate the exact identified interval on a seeded finite histogram."""
from fractions import Fraction as Q
import random
from sharp import project

N=65536
L=M=6
RHO=Q(1,16)
Z=Q(12,5)
OFFSETS=[0,1,4,6]
EPSILON=Q(1,128) # exceeds sqrt(log(2*4/0.05)/(2*65536))
rng=random.Random(20261206)
rows=[]
for d in OFFSETS:
    p0=Q(1,2)-RHO*d
    p1=p0+RHO*Z
    counts=[0,0,0]
    for _ in range(N):
        u=rng.random()
        counts[int(u>=float(p0))+int(u>=float(p1))]+=1
    a,b=Q(counts[0],N), Q(counts[0]+counts[1],N)
    rows.append((d,max(0,a-EPSILON),min(1,a+EPSILON),max(0,b-EPSILON),min(1,b+EPSILON)))
    print(d,*counts)
out=project(rows,L,M,RHO)
print('Exact interval:',*[str(i) for i in out])
print('Decimal bounds:',[(float(i.lo),float(i.hi)) for i in out])
assert len(out)==1 and out[0].contains(Z)
