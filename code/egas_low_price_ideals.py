import itertools as it, time, json, math
import sympy as sp
from collections import defaultdict
from functools import lru_cache
inds=list(it.product(range(2),repeat=4))
z=sp.symbols(' '.join('z'+''.join(map(str,k)) for k in inds))
T=dict(zip(inds,z))
def det_polys(i,j):
    others=[k for k in range(4) if k not in (i,j)]
    p=defaultdict(lambda:0)
    for v,w in it.product(it.product(range(2),repeat=2),repeat=2):
        l=[0]*4;r=[0]*4
        l[i]=0;r[i]=1
        for k,a,b in zip(others,v,w):l[k]=a;r[k]=b
        l[j]=0;r[j]=1
        p[tuple(a+b for a,b in zip(v,w))]+=T[tuple(l)]*T[tuple(r)]
        l[j]=1;r[j]=0
        p[tuple(a+b for a,b in zip(v,w))]-=T[tuple(l)]*T[tuple(r)]
    return [sp.expand(p[k]) for k in sorted(p)]
J=sp.expand(sum((-1)**sum(i)*T[i]*T[tuple(1-a for a in i)] for i in inds)/2)
G0=det_polys(0,2)+det_polys(1,3)+[J]
print('19 quad independent?',sp.Matrix([[sp.Poly(f,*z).coeff_monomial(z[i]*z[j]) for i,j in it.combinations_with_replacement(range(16),2)] for f in G0]).rank(),flush=True)
print('J =',J,flush=True)
start=time.time()
G=sp.groebner(G0,*z,order='grevlex',domain=sp.QQ)
print('groebner count',len(G.polys),'seconds',time.time()-start,flush=True)
lm=[tuple(p.LM(order=G.order)) for p in G.polys]
print('degrees',dict((d,sum(sum(p)==d for p in lm)) for d in sorted(set(map(sum,lm)))),flush=True)
# Hilbert numerator via monomial ideal recursion over exponents.
def min_gens(gs):
    gs=sorted(set(gs),key=lambda a:(sum(a),a))
    ans=[]
    for a in gs:
        if not any(all(x<=y for x,y in zip(b,a)) for b in ans):ans.append(a)
    return tuple(ans)
def add(A,B,shift=0,coef=1):
    C=list(A)+[0]*max(0,len(B)+shift-len(A))
    for i,b in enumerate(B):C[i+shift]+=coef*b
    while C and C[-1]==0:C.pop()
    return tuple(C)
@lru_cache(None)
def hnum(gs):
    if not gs:return (1,)
    if gs[0]==(0,)*16:return ()
    # remove one generator m; H(R/I) = H(R/I_without) - t^deg m H(R/(I_without:m))
    m=max(gs,key=lambda a:(sum(a),a))
    rem=tuple(g for g in gs if g!=m)
    col=min_gens(tuple(tuple(max(0,b-a) for a,b in zip(m,g)) for g in rem))
    return add(hnum(rem),hnum(col),sum(m),-1)
# Exact numerator expected for union B_n=4*C(n+3,3)*(n+1)^2-3*(n+1)^4
p=hnum(min_gens(lm))
def hf(n):return sum(a*math.comb(n-i+15,15) for i,a in enumerate(p) if n>=i)
def expected(n):return 4*math.comb(n+3,3)*(n+1)**2-3*(n+1)**4
def expected_num(i):return sum((-1)**j*math.comb(16,j)*expected(i-j) for j in range(min(i,16)+1))
q=tuple(expected_num(i) for i in range(22))
while q and q[-1]==0:q=q[:-1]
print('hilbert numerator',p,'expected',q,'equal',p==q,'cache',hnum.cache_info(),flush=True)
for n in range(7):print(n,math.comb(n+15,15),hf(n),expected(n),flush=True)
with open('egas_low_price_ideals_results.json','w') as f:json.dump(dict(generators=list(map(str,G0)),groebner_count=len(G.polys),hilbert_numerator=p,expected_numerator=q,hilbert_function=[[n,math.comb(n+15,15),hf(n)] for n in range(7)]),f,indent=2)
