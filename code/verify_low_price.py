"""New quick consistency checks for the research note, not a Lean proof."""
import itertools as it
import json
import math
from pathlib import Path
import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
BITS = list(it.product(range(2), repeat=4))
Z = sp.symbols(" ".join("z"+"".join(map(str,x)) for x in BITS))
GAMMA = (1+1/math.sqrt(2))*(-math.log2(1/3)/3-2*math.log2(2/3)/3)

def dimension(n,m):
    return m*math.comb(n+3,3)*(n+1)**2-(m-1)*(n+1)**4

def expected_numerator(m):
    cs=[sum((-1)**j*math.comb(16,j)*dimension(i-j,m)
        for j in range(min(i,16)+1)) for i in range(25)]
    while cs and cs[-1]==0: cs.pop()
    return cs

def check_generators(m):
    data=json.loads((ROOT/"results"/f"egas_low_price_gen{m}.json").read_text())
    assert data["hilbert_numerator"]==data["expected_numerator"]==expected_numerator(m)
    assert [len(data["gen"+str(k)]) for k in [2,3,4]]==([19,16,0] if m==4 else [1,160,0])
    # Independently check that each generator vanishes under EACH pair parameterization.
    for expression in data["gen2"]+data["gen3"]+data["gen4"]:
        p=sp.Poly(sp.sympify(expression,locals={str(x):x for x in Z}),*Z)
        for i,j in data["edges"]:
            singles=[k for k in range(4) if k not in [i,j]]
            terms={}
            for powers,c in p.terms():
                sig=tuple(sum(power for x,power in zip(BITS,powers) if (x[i],x[j])==v)
                          for v in it.product(range(2),repeat=2))
                sig+=tuple(sum(power*x[k] for x,power in zip(BITS,powers)) for k in singles)
                terms[sig]=terms.get(sig,0)+c
            assert all(c==0 for c in terms.values()), (m,expression,i,j)
    print(f"m={m}: generators vanish; saved Hilbert numerator agrees with formula")

def replica_probabilities(T,n=2):
    # For n=2 explicit swap action, no fitted quantities.
    v=np.multiply.outer(T,T).transpose(0,4,1,5,2,6,3,7).reshape(-1)
    v=v/np.linalg.norm(v)
    e=[(0,1),(1,2),(2,3),(0,3)]
    def p(subset):
        u=v.copy()
        for i in subset:
            u=(u+u.reshape((2,)*8).swapaxes(2*i,2*i+1).reshape(-1))/2
        return float(np.vdot(v,u).real)
    p0=p(range(4))
    def union(edges):
        # On globally symmetric vectors, pair synchronization follows
        # from symmetry at the two other parties.
        return sum(p([k for k in range(4) if k not in pair]) for pair in edges)-(len(edges)-1)*p0
    return np.array([1-p0,1-union(e),1-union(list(it.combinations(range(4),2)))])

if __name__=="__main__":
    print("gamma =", GAMMA)
    for n in range(1,5):
        d=math.comb(n+15,15)
        print(n,d,d-(n+1)**4,d-dimension(n,4),d-dimension(n,6))
    for m in [4,6]: check_generators(m)
    for t in [0.,.1,.3,.5,.8,1.]:
        T=np.zeros((2,)*4); T[0,0,0,0]=T[1,1,1,1]=1
        T[0,1,0,1]=T[1,0,1,0]=t
        p=replica_probabilities(T)
        want=[7/16,3/16+t*t/(1+t*t)**2,1/16]
        assert np.allclose(p,want,atol=1e-12)
        print("t =",t,"Q probabilities =",p)
    print("All quick consistency checks passed.")
