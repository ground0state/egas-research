import itertools as it, math, json, sys, time
from collections import defaultdict
from functools import lru_cache
import sympy as sp
inds=list(it.product(range(2),repeat=4))
z=sp.symbols(' '.join('z'+''.join(map(str,k)) for k in inds))
T=dict(zip(inds,z))
def det_polys(i,j):
    others=[k for k in range(4) if k not in (i,j)]
    p=defaultdict(lambda:0)
    for v,w in it.product(it.product(range(2),repeat=2),repeat=2):
        l=[0]*4;r=[0]*4;l[i]=0;r[i]=1
        for k,a,b in zip(others,v,w):l[k]=a;r[k]=b
        l[j]=0;r[j]=1
        p[tuple(a+b for a,b in zip(v,w))]+=T[tuple(l)]*T[tuple(r)]
        l[j]=1;r[j]=0
        p[tuple(a+b for a,b in zip(v,w))]-=T[tuple(l)]*T[tuple(r)]
    return [sp.expand(p[k]) for k in sorted(p)]
J=sp.expand(sum((-1)**sum(i)*T[i]*T[tuple(1-a for a in i)] for i in inds)/2)
@lru_cache(None)
def mons(n):
    return list(it.combinations_with_replacement(range(16),n))
def weight(m):
    return tuple(sum(inds[i][k] for i in m) for k in range(4))
def signature(m,edge):
    i,j=edge;other=[a for a in range(4) if a not in edge]
    return (tuple(sorted(2*inds[l][i]+inds[l][j] for l in m)),)+tuple(sum(inds[l][o] for l in m) for o in other)
def asdict(expr):
    p=sp.Poly(expr,*z)
    return {tuple(it.chain.from_iterable([i]*k for i,k in enumerate(e))):v for e,v in p.terms()}
def gen(n,edges,prev):
    # homogeneous and all generators multiweighted
    groups=defaultdict(list)
    for m in mons(n):groups[weight(m)].append(m)
    sps=defaultdict(list)
    for f in prev:
        d=asdict(f);deg=len(next(iter(d)))
        for m in mons(n-deg):
            vec={tuple(sorted(k+m)):v for k,v in d.items()}
            w=weight(next(iter(vec)))
            sps[w].append(vec)
    out=[]
    for w,ms in groups.items():
        rows=defaultdict(dict)
        for i,m in enumerate(ms):
            for e in edges:rows[e,signature(m,e)][i]=1
        mat=sp.Matrix([[v.get(i,0) for i in range(len(ms))] for v in rows.values()])
        null=mat.nullspace()
        prevrows=[sp.Matrix([v.get(m,0) for m in ms]) for v in sps[w]]
        if not null:continue
        prevmat=sp.Matrix.hstack(*prevrows) if prevrows else sp.zeros(len(ms),0)
        comb=prevmat.row_join(sp.Matrix.hstack(*null))
        _,piv=comb.rref()
        for idx in piv:
            if idx>=prevmat.cols:
                vec=null[idx-prevmat.cols]
                den=sp.ilcm(*[v.q for v in vec]) if len(vec)>1 else vec[0].q
                expr=sum(v*den*sp.prod(z[j] for j in m) for v,m in zip(vec,ms) if v)
                out.append(sp.expand(expr))
    return out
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
    m=max(gs,key=lambda a:(sum(a),a))
    rem=tuple(g for g in gs if g!=m)
    col=min_gens(tuple(tuple(max(0,b-a) for a,b in zip(m,g)) for g in rem))
    return add(hnum(rem),hnum(col),sum(m),-1)
if __name__=='__main__':
    num=int(sys.argv[1])
    edges=[(0,1),(1,2),(2,3),(0,3)] if num==4 else list(it.combinations(range(4),2))
    prev=det_polys(0,2)+det_polys(1,3)+[J] if num==4 else [J]
    out=dict(edges=edges,gen2=list(map(str,prev)))
    for n in (3,4):
        new=gen(n,edges,prev)
        print('degree',n,'new gen',len(new),flush=True)
        if new:print('first',new[0],flush=True)
        prev+=new
        out['gen'+str(n)]=list(map(str,new))
        with open('egas_low_price_gen'+str(num)+'.json','w') as f:json.dump(out,f,indent=2)
    t=time.time()
    G=sp.groebner(prev,*z,order='grevlex',domain=sp.QQ)
    print('groebner count',len(G.polys),'seconds',time.time()-t,flush=True)
    lm=[tuple(p.LM(order=G.order)) for p in G.polys]
    print('degrees',dict((d,sum(sum(p)==d for p in lm)) for d in sorted(set(map(sum,lm)))),flush=True)
    p=hnum(min_gens(lm))
    def expected(n):return num*math.comb(n+3,3)*(n+1)**2-(num-1)*(n+1)**4
    def expected_num(i):return sum((-1)**j*math.comb(16,j)*expected(i-j) for j in range(min(i,16)+1))
    q=tuple(expected_num(i) for i in range(25))
    while q and q[-1]==0:q=q[:-1]
    print('hilbert numerator',p,'expected',q,'equal',p==q,flush=True)
    out.update(groebner_count=len(G.polys),hilbert_numerator=p,expected_numerator=q)
    with open('egas_low_price_gen'+str(num)+'.json','w') as f:json.dump(out,f,indent=2)
