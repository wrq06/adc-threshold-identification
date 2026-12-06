"""Rational checks of localisation paths for every admissible decision outcome."""
from fractions import Fraction as Q
from itertools import combinations
from math import ceil, log
from random import Random

rng=Random(14519)
num_states=0
num_runs=0


def thin(points,t):
    out=sorted(set(points))
    i=1
    while i<len(out)-1:
        if out[i+1]-out[i-1]<=t:
            del out[i]
            i=max(1,i-1)
        else:
            i+=1
    return out


def verify(paths,L,t,z):
    global num_states
    states={(Q(0),L)}
    W=L
    while W>3*t:
        next_states=set()
        for lo,hi in states:
            assert lo<=z<=hi and hi-lo<=W
            if hi-lo<=2*W/3:
                next_states.add((lo,hi))
                continue
            midpoint=(lo+hi)/2
            d=min(paths,key=lambda p:abs(p-midpoint))
            assert lo<d<hi and abs(d-midpoint)<=t/2
            # Every definite-sign and indeterminate branch compatible with
            # any true s of the correct sign and magnitude >=rho*|z-d|.
            if z>d: next_states.add((d,hi))
            if z<d: next_states.add((lo,d))
            if abs(z-d)<=W/3:
                next_states.add((max(lo,d-W/3),min(hi,d+W/3)))
        num_states+=len(next_states)
        W*=Q(2,3)
        states=next_states
    for lo,hi in states:
        assert lo<=z<=hi and hi-lo<=3*t
        choices=[p for p in paths if lo<p<hi]
        assert len(choices)<=7
        # Every open candidate gap in this final bracket has width <=t.
        local=[lo]+choices+[hi]
        assert all(b-a<=t for a,b in zip(local,local[1:]))


for L in map(Q,[8,16,33,65,128]):
    for _ in range(14):
        sites=sorted(set([0,int(L)]+rng.sample(range(1,int(L)),min(10,int(L)-1))))
        points=sorted({Q(j-i) for i,j in combinations(sites,2)}|{Q(0),L})
        G=max(b-a for a,b in zip(points,points[1:]))
        for t in {G,min(L,2*G),min(L,3*G)}:
            menu=thin(points,t)
            assert all(c-a>t for a,c in zip(menu,menu[2:]))
            for z in [L]+[Q(rng.randrange(1,int(4*L)),4) for _ in range(8)]:
                verify(menu,L,t,z)
                num_runs+=1

for ratio in [1,2,3,3.001,5,10,100,10000,10**7]:
    for alpha in [.24,.125,.05,.001,1e-8]:
        # Worst rounding ratio for allowed rho is approached at rho*L=1.
        rho_t=1/ratio
        W=ratio; S=0
        while W>3:
            W*=2/3; S+=1
        actual=14*ceil(8/rho_t**2*log(56/alpha))
        for i in range(S):
            j=S-1-i
            rho_W=(rho_t*ratio)*(2/3)**i
            actual+=2*ceil(72/rho_W**2*log(16*2**j/alpha))
        assert actual<=150/rho_t**2*log(56/alpha)
print(f'{num_runs} menu/goal/truth combinations, {num_states} admissible coarse '
      'bracket states and 45 ceiling-aware budget cases passed.')
