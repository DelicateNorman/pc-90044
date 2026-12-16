"""Two-species discrete Fock test of the pathwise Wick rule, with rational weights."""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
assert __debug__

def matrix(colors):
    # Unnormalized occupation basis: creation has coefficient one;
    # annihilation gives the occupation count. Two modes per color.
    vac=(0,)*4
    states={vac:Q(1)}
    for i in reversed(range(len(colors))):
        current={}
        for occ,z in states.items():
            for p in (1,2):
                a=2*colors[i]+p-1
                for step in (1,-1):
                    n=list(occ)
                    n[a]+=step
                    if n[a]<0:
                        continue
                    k=tuple(n)
                    w=p*(1 if step>0 else occ[a])
                    current[k]=current.get(k,0)+z*w
        states={k:z*Q(i+1,i+2)**(k[0]+2*k[1]+k[2]+2*k[3]) for k,z in current.items()}
    return states.get(vac,Q(0))

def wick(colors):
    @lru_cache(None)
    def pairs(pos):
        if not pos:
            return Q(1)
        i=pos[0]
        total=Q(0)
        for j in pos[1:]:
            if colors[i]==colors[j]:
                # Attenuation gaps i+1,...,j telescope, allowing crossings.
                r=Q(i+2,j+2)
                total+=(r+4*r*r)*pairs(tuple(k for k in pos[1:] if j!=k))
        return total
    return pairs(tuple(range(len(colors))))

n=0
for k in range(9):
    for word in product((0,1),repeat=k):
        assert matrix(word)==wick(word)
        n+=1
assert matrix((0,1,0,1))>0  # omitting crossings would give zero
assert matrix((0,0,0,1))==0
print(n,"words, alternating four-letter crossing",matrix((0,1,0,1)))
print("PASS")
