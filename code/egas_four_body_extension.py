"""Exact chart/projector tests and finite W4 star extraction.
Run with Python 3 and SymPy: python code/egas_four_body_extension.py
The asymptotic proof is in W4_price_extension.tex; finite examples are checks only.
"""
from collections import defaultdict, Counter
from itertools import product, combinations
from math import comb, log2, factorial, prod
from pathlib import Path
import json, random
import sympy as sp

BITS = list(product(range(2), repeat=4))
CUTS = [(0, 1), (0, 2), (0, 3)]
def hd(z):
    a = z[0]*z[3]-z[1]*z[2]
    b = z[0]*z[7]+z[3]*z[4]-z[1]*z[6]-z[2]*z[5]
    c = z[4]*z[7]-z[5]*z[6]
    return sp.expand(b*b-4*a*c)
def slices(T, e, t):
    return [T.get(b[:e]+(0,)+b[e:],0)+t*T.get(b[:e]+(1,)+b[e:],0)
            for b in product(range(2), repeat=3)]
def flatten(T, X):
    Y=[a for a in range(4) if a not in X]
    M=sp.zeros(2**len(X),2**len(Y))
    for b in BITS:
        i=sum(b[j]*2**(len(X)-1-k) for k,j in enumerate(X))
        j=sum(b[a]*2**(len(Y)-1-k) for k,a in enumerate(Y))
        M[i,j]=T.get(b,0)
    return M
def data(d):
    return {tuple(map(int,k)):sp.sympify(v) for k,v in d.items()}

def chart_tests():
    v=sp.symbols("v0:8"); t=sp.Symbol("t")
    T={b:(int(sum(b[:3])==1) if b[3]==0 else v[4*b[0]+2*b[1]+b[2]])
       for b in BITS}
    pol=[sp.Poly(hd(slices(T,e,t)),t) for e in range(4)]
    q=v[3]**2+v[5]**2+v[6]**2-2*(v[3]*v[5]+v[3]*v[6]+v[5]*v[6])
    assert pol[3].nth(1)==4*v[7]
    assert sp.expand(pol[3].nth(2).subs(v[7],0)-q)==0
    for e,(i,j,k) in enumerate([(1,2,3),(1,4,5),(2,4,6)]):
        assert sp.expand(pol[e].nth(0)-((v[i]-v[j])**2+4*v[0]*v[k]))==0
    m,n,k,x,y,r,alpha,beta=sp.symbols("m n k x y r alpha beta", real=False)
    # Direct local shear calculation: e1 -> e1 + alpha_i e0, sum alpha_i = 0.
    N=sp.Matrix([[m+n-k,2*m],[2*n,m+n-k]])
    Nsub=N.subs({m:-x*x/(4*r),n:-y*y/(4*r),k:-(y-x)**2/(4*r)})
    assert Nsub.applyfunc(sp.factor)==(-sp.Matrix([x,y])*sp.Matrix([[y,x]])/(2*r)).applyfunc(sp.factor)
    new=[]
    aa=[alpha,beta,-alpha-beta]
    for j in product(range(2),repeat=3):
        new.append(sp.expand(sum(v[i]*prod((aa[a] if b[a] and not j[a] else 1)
                    if b[a]>=j[a] else 0 for a in range(3))
                    for i,b in enumerate(product(range(2),repeat=3)))))
    subs={v[3]:m,v[5]:n,v[6]:k,v[7]:0}
    assert sp.expand((new[1]-new[2]-v[1]+v[2]).subs(subs)-(N*sp.Matrix([alpha,beta]))[0])==0
    assert sp.expand((new[1]-new[4]-v[1]+v[4]).subs(subs)-(N*sp.Matrix([alpha,beta]))[1])==0
    U=data({"1000":1,"0100":1,"0010":1,"0111":m,"1011":n,"1101":k})
    q2=m*m+n*n+k*k-2*(m*n+m*k+n*k)
    assert all(sp.expand(hd(slices(U,e,t))-t*t*q2)==0 for e in range(4))
    dets=[sp.factor(flatten(U,X).det()) for X in CUTS]
    assert dets==[k*(m-n),-n*(k-m),-m*(k-n)]
    # Check radical via powers: common zero implies m=n=k=0.
    G=sp.groebner([q2,*dets],m,n,k)
    assert all(G.reduce(u**4)[1]==0 for u in (m,n,k))
    return {"W_slice_necessary_equations":[str(pol[3].nth(1)),str(q)]+[str(pol[e].nth(0)) for e in range(3)],
            "conic":str(q2),"contraction_hyperdeterminants":[str(t*t*q2)]*4,
            "flattening_determinants":list(map(str,dets)), "radical_check":"m^4,n^4,k^4 in ideal (q, dets)"}

def polynomial_projectors():
    z=sp.symbols("z0:16"); T=dict(zip(BITS,z))
    dets=[sp.Poly(flatten(T,X).det(),*z) for X in CUTS]
    def inner(p,q):
        return sp.Rational(sum(c*q.coeff_monomial(m)*prod(factorial(x) for x in m)
                               for m,c in p.terms()),factorial(4))
    G=sp.Matrix(3,3,lambda i,j:inner(dets[i],dets[j]))
    assert G==sp.Matrix([[1,sp.Rational(1,2),-sp.Rational(1,2)],
                         [sp.Rational(1,2),1,sp.Rational(1,2)],
                         [-sp.Rational(1,2),sp.Rational(1,2),1]])
    assert G.rank()==2 and G*G==sp.Rational(3,2)*G
    assert (dets[0]-dets[1]+dets[2]).is_zero
    states={
      "W3_product":data({"1000":1,"0100":1,"0010":1}),
      "GHZ3_product":data({"0000":1,"1110":1}),
      "W4":data({"1000":1,"0100":1,"0010":1,"0001":1}),
      "GHZ4":data({"0000":1,"1111":1}),
      "diagonal_Bell_pairs":data({"0000":1,"1010":1,"0101":1,"1111":1}),
      "conic_1_1_4":data({"1000":1,"0100":1,"0010":1,"0111":1,"1011":1,"1101":4}),
      "conic_1_1_0":data({"1000":1,"0100":1,"0010":1,"0111":1,"1011":1}),
      "cluster":data({"0000":1,"0011":1,"1100":1,"1111":-1}),
    }
    out={}
    for name,U in states.items():
        norm2=sum(sp.conjugate(c)*c for c in U.values())
        vals=[sp.factor(flatten(U,X).det())/norm2**2 for X in CUTS]
        g_flat=sp.Rational(2,3)*sum(sp.conjugate(c)*c for c in vals)
        g_all=1
        for a in range(4):
            M=flatten(U,(a,)); rho=M*M.conjugate().T/norm2
            g_all*=sp.factor((1-sp.trace(rho*rho))/2)
        g_ghz=0
        for e in range(4):
            f=sp.Poly(hd(slices(U,e,sp.Symbol("t"))),sp.Symbol("t"))
            for j in range(5):
                c=f.nth(j)/norm2**2
                g_ghz+=sp.conjugate(c)*c/(3*comb(4,j))
        out[name]={"normalized_det_values":list(map(str,vals)),
                   "g_flat":str(sp.factor(g_flat)),"g_all_8_lower":str(sp.factor(g_all)),
                   "g_G":str(sp.factor(g_ghz)),
                   "cut_ranks":[flatten(U,X).rank() for X in CUTS]}
    assert out["W4"]["g_G"]=="0" and out["W4"]["g_flat"]=="0"
    assert out["W4"]["g_all_8_lower"]=="81/65536"
    assert out["conic_1_1_4"]["g_G"]=="0" and out["conic_1_1_4"]["g_flat"]!="0"
    return {"Gram":[list(map(str,G.row(i))) for i in range(3)],
            "rank":2,"states":out,"all4_projection_ranks":
            {n:comb(n+15,15)-4*(n+1)*comb(n+7,7)+6*(n+1)**2*comb(n+3,3)-3*(n+1)**4 for n in range(1,9)}}

def entropy(p):
    return -p*log2(p)-(1-p)*log2(1-p)
def numeric_bounds():
    w=1+2**-.5
    def terms(p):
        a=(1-p)/3; H=entropy(p)+(1-p)*log2(3)
        return a,H,entropy(a),entropy(p)
    def eq(p):
        a,H,ha,hp=terms(p); return (H-ha)/2-2*a
    L,R=.001,.25
    for _ in range(70):
        mid=(L+R)/2
        if eq(mid)<0: L=mid
        else: R=mid
    p_star=(L+R)/2
    d={}
    for name,p in [("rational_p_1_over_6",1/6),("threshold",p_star),("uniform",.25)]:
        a,H,ha,hp=terms(p)
        d[name]={"p":p,"a":a,"joint_entropy":H,"modulus_exponent":max(2*a,(H-ha)/2),
          "gap":eq(p),"GHZ4_rate":hp,"GHZ3_rate":ha-hp,"price_lb":2*hp+w*(ha-hp)}
    assert 13**13>2**20*5**10*3**3
    assert d["rational_p_1_over_6"]["price_lb"]>2*entropy(.25)
    return d

def subsets(mask,k):
    ix=[i for i in range(mask.bit_length()) if mask>>i&1]
    return [sum(1<<i for i in c) for c in combinations(ix,k)]
def partition_edges(n,l,k):
    full=(1<<n)-1
    for A in subsets(full,l):
        for B in subsets(full^A,l):
            rem=full^A^B
            for C in subsets(rem,l):
                yield (A,B,C,rem^C)
def finite_test(n,l,k,M,trials):
    # Practical small average-free sets, not the asymptotic modulus.
    Gamma={v for v in range((M-1)//3+1) if all(ch in "01" for ch in tobase4(v))}
    assert all((a+b+c-3*d)%M!=0 or a==b==c==d for a,b,c,d in product(Gamma,repeat=4))
    edges=list(partition_edges(n,l,k)); rng=random.Random(912+n+M)
    full=(1<<n)-1
    masks=[subsets(full,l)]*3+[subsets(full,k)]
    best={"r":0,"s":0,"value_per_copy":0}
    for _ in range(trials):
        q=[rng.randrange(M) for i in range(n)]; off=[rng.randrange(M) for a in range(3)]
        sums=[0]*(1<<n)
        for j in range(1,1<<n):
            bit=j&-j; sums[j]=sums[j^bit]+q[bit.bit_length()-1]
        keep=[{j for j in masks[a] if (off[a]+sums[j])%M in Gamma} for a in range(3)]
        keep.append({j for j in masks[3] if ((sum(off)+sums[full^j])*pow(3,-1,M))%M in Gamma})
        E=[e for e in edges if all(e[a] in keep[a] for a in range(4))]
        cnt=[Counter(e[a] for e in E) for a in range(3)]
        groups=defaultdict(list)
        for e in E:
            if all(cnt[a][e[a]]==1 for a in range(3)): groups[e[3]].append(e)
        for s in sorted({len(g) for g in groups.values()}):
            chosen=[g[:s] for g in groups.values() if len(g)>=s]
            r=len(chosen)
            price=(2*log2(r)+(1+2**-.5)*log2(s))/n
            if r and (not best["r"] or price>best["value_per_copy"]):
                es={e for g in chosen for e in g}
                vs=[{e[a] for e in es} for a in range(4)]
                induced={e for e in edges if all(e[a] in vs[a] for a in range(4))}
                assert induced==es and len(es)==r*s
                best={"r":r,"s":s,"value_per_copy":price,"verified_induced":True}
    return {"n":n,"l":l,"k":k,"M":M,"Gamma":sorted(Gamma),"trials":trials,"N":len(edges),**best}
def tobase4(v):
    if v==0:return "0"
    r=""
    while v:r=str(v%4)+r;v//=4
    return r

def main():
    out={"chart":chart_tests(),"projectors":polynomial_projectors(),
         "W4_bounds":numeric_bounds(),
         "finite_extraction":[finite_test(11,3,2,37,32),finite_test(11,3,2,31,32)]}
    e,f=out["finite_extraction"]
    assert e["r"]>1 and f["s"]>1 and e["verified_induced"] and f["verified_induced"]
    out["finite_product_extraction"]={"n":e["n"]+f["n"],"r":e["r"]*f["r"],"s":e["s"]*f["s"],"verified_by_tensor_product":True}
    dest=Path(__file__).resolve().parents[1]/"results/egas_four_body_extension.json"
    dest.parent.mkdir(exist_ok=True)
    dest.write_text(json.dumps(out,indent=2,ensure_ascii=False)+"\n")
    print(json.dumps(out,indent=2,ensure_ascii=False))
if __name__=="__main__":main()
