"""W/GHZ extension for the unit square. Exact polynomial/representation checks,
entropy optimization, and verified finite hash restrictions. No claim that the
global EGAS price of W equals the lower bound.
"""
import itertools as it
import math
import json
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np
import sympy as sp
from scipy.optimize import brentq

BITS=list(it.product(range(2),repeat=4))
z=sp.symbols(" ".join("z"+"".join(map(str,j)) for j in BITS))
Z=dict(zip(BITS,z))
x,y=sp.symbols("x y")

def h(p):
    return -p*math.log2(p)-(1-p)*math.log2(1-p) if 0<p<1 else 0.

d=math.sqrt(2); w=1+d/2; b=w-d
p=brentq(lambda t:b*math.log2((1-t)/t)-d/2*math.log2((1+t)/(1-t)),1e-14,1/3)
a=(1-p)/2
gamma=d*h(a)+b*h(p)

def hyperdet(vals):
    # Cayley hyperdeterminant by quadratic binary discriminant.
    M0=sp.Matrix(2,2,vals[:4]); M1=sp.Matrix(2,2,vals[4:])
    q=sp.Poly((x*M0+y*M1).det(),x,y)
    return sp.expand(q.coeff_monomial(x*y)**2-4*q.coeff_monomial(x*x)*q.coeff_monomial(y*y))

def hyperdet_norm_sq(expr,variables):
    return sum(c*c/sp.Integer(math.factorial(4)//math.prod(math.factorial(k) for k in exp))
               for exp,c in sp.Poly(expr,*variables).terms())

def symbolic_detector():
    v=sp.symbols('v0:8')
    delta=hyperdet(v); assert hyperdet_norm_sq(delta,v)==3
    coeffs=[]
    for omitted in range(4):
        args=[]
        for t in it.product(range(2),repeat=3):
            indices=list(t);indices.insert(omitted,0);first=Z[tuple(indices)]
            indices[omitted]=1;second=Z[tuple(indices)]
            # Distinct indeterminates here; hyperdet() uses global x,y for its pencil.
            u0,u1=sp.symbols('u0 u1')
            args.append(u0*first+u1*second)
        f=sp.Poly(hyperdet(args),u0,u1)
        coeffs.append([sp.expand(f.coeff_monomial(u0**(4-j)*u1**j)) for j in range(5)])
    flats=[c for cs in coeffs for c in cs]
    norms=[hyperdet_norm_sq(c,z) for c in flats]
    # coefficient of u0^(4-j)u1^j has norm^2=3*binomial(4,j).
    assert norms==[3*math.comb(4,j) for _ in range(4) for j in range(5)],norms
    # disjoint supports of different omitted-site and u1 count sectors?
    # Check inner products exactly, using monomial basis weights.
    poly=[dict(sp.Poly(c,*z).terms()) for c in flats]
    for i in range(len(poly)):
        for j in range(i):
            inner=sum(c*poly[j].get(e,0)/sp.Integer(math.factorial(4)//math.prod(math.factorial(k) for k in e))
                      for e,c in poly[i].items())
            assert inner==0,(i,j,inner)
    # Kronecker invariant multiplicity of [2,2]^⊗3 under diagonal S4.
    multiplicity=(1*2**3+6*0**3+3*2**3+8*(-1)**3+6*0**3)//24
    assert multiplicity==1
    # Exact normalized expectation: sum |quartic coefficients|^2 / (3*C(4,j)).
    examples={
        'product':{'0000':1},
        'edge_AB':{'0000':1,'1100':1},
        'diagonal_AC':{'0000':1,'1010':1},
        'W3_ABC':{'1000':1,'0100':1,'0010':1},
        'GHZ3_ABC':{'0000':1,'1110':1},
        'W4':{'1000':1,'0100':1,'0010':1,'0001':1},
        'GHZ4':{'0000':1,'1111':1},
        'two_Bell_pairs_AC_BD':{'0000':1,'0101':1,'1010':1,'1111':1},
        'cluster':{'0000':1,'0011':1,'1100':1,'1111':-1},
    }
    out={}
    for name,vals in examples.items():
        norm2=sum(sp.sympify(q)**2 for q in vals.values())
        subs={var:sp.sympify(vals.get(''.join(map(str,t)),0)) for t,var in Z.items()}
        per=[]
        for cs in coeffs:
            per.append(sp.simplify(sum(f.subs(subs)**2/(3*sp.Integer(math.comb(4,j))) for j,f in enumerate(cs))/norm2**4))
        out[name]={'per_omitted_site':[str(k) for k in per],
                   'total':str(sum(per)),'float':float(sum(per))}
    assert out['W3_ABC']['total']=='0'
    assert out['GHZ3_ABC']['total']=='1/48'
    assert out['GHZ4']['total']=='1/72'
    return {'cayley_delta':str(delta),'delta_norm_squared':3,'projector_rank':20,
            'sector_rank':5,'S4_invariant_multiplicity':multiplicity,
            'coefficients':[[str(f) for f in cs] for cs in coeffs],
            'coefficient_norm_squared':[int(c) for c in norms],'examples':out}

def bits(k,n):
    return [sum(1<<j for j in t) for t in it.combinations(range(n),k)]

def progression_free(M):
    # Simple finite AP-free set (ternary 0,1 digits) embedded in [0,M/2).
    # For asymptotic proof use Behrend sets of size M^(1-o(1)), NOT this
    # finite illustrative choice.
    g=[0]; q=1
    while 2*(max(g)+q)<M:
        g+= [j+q for j in g];q*=3
    assert all((x0+y0-2*z0)%M!=0 or x0==y0==z0 for x0,y0,z0 in it.product(g,repeat=3))
    return g

def hash_trial(n,k,tries=200,seed=13):
    assert n>=k>=1 and (n-k)%2==0
    l=(n-k)//2; full=(1<<n)-1
    A=np.array(bits(l,n),dtype=np.int64); B=np.array(bits(k,n),dtype=np.int64)
    DA=math.comb(n-l,k); DB=math.comb(n-k,l)
    # Enumerate all partition edges once (A,B,C). Indexed by bit masks.
    aa=[];bb=[];cc=[]
    for bmask0 in B:
        bmask=int(bmask0)
        al=A[(A&bmask)==0]
        aa.extend(al.tolist());bb.extend([bmask]*len(al));cc.extend((full^al^bmask).tolist())
    aa=np.asarray(aa,dtype=np.int64);bb=np.asarray(bb,dtype=np.int64);cc=np.asarray(cc,dtype=np.int64)
    assert len(aa)==len(B)*DB
    # Finite trial uses smaller M than proof for efficiency; final extraction is verified explicitly.
    M=int(sp.nextprime(max(3,2*DA))); gam=progression_free(M); inv2=pow(2,-1,M)
    rng=np.random.default_rng(seed+n*100+k); best=None
    masks=np.arange(1<<n,dtype=np.int64)
    for _ in range(tries):
        weights=rng.integers(0,M,size=n,dtype=np.int64); u,v=rng.integers(0,M,size=2)
        hashes=sum(((masks>>i)&1)*weights[i] for i in range(n))
        ha=(hashes[aa]+u)%M;hb=(hashes[bb]+v)%M;hc=((hashes[full^cc]+u+v)*inv2)%M
        keep=np.isin(ha,gam)&(ha==hb)&(ha==hc)
        A0,B0,C0=aa[keep],bb[keep],cc[keep]
        if len(A0)==0:continue
        degA=np.bincount(A0,minlength=1<<n);degC=np.bincount(C0,minlength=1<<n)
        good=(degA[A0]==1)&(degC[C0]==1)
        A0,B0,C0=A0[good],B0[good],C0[good]
        deg=Counter(B0.tolist())
        for s in sorted(set(deg.values())):
            r=sum(j>=s for j in deg.values())
            if not r:continue
            price=(w*math.log2(r)+d*math.log2(s))/n
            if best is None or price>best['price']:
                groups=defaultdict(list)
                for ia,ib,ic in zip(A0,B0,C0):
                    if deg[int(ib)]>=s and len(groups[int(ib)])<s:groups[int(ib)].append((int(ia),int(ib),int(ic)))
                chosen=set(it.chain.from_iterable(groups.values()))
                sa={q[0] for q in chosen};sb={q[1] for q in chosen};sc={q[2] for q in chosen}
                induced={(ia,ib,full^ia^ib) for ia in sa for ib in sb
                         if (ia&ib)==0 and (full^ia^ib) in sc}
                assert induced==chosen and len(chosen)==r*s and len(sa)==len(sc)==r*s and len(sb)==r
                best={'n':n,'k_B':k,'k_A_C':l,'r':r,'s':s,'price':price,'M':M,'Gamma_size':len(gam),
                      'edge_count':len(aa),'verified_restriction':True}
    return best

def main():
    output={'weights':{'alpha_A_C':d/2,'alpha_B':b,'triangle_width':w},
            'p_B':p,'p_A_C':a,'GHZ_rate':h(p),'E_AC_rate':h(a)-h(p),
            'old_lower_bound':w*h(1/3),'new_lower_bound':gamma,'GHZ_price':w,'F_S3_at_lower_bound':2**(gamma/w),'F_S4_at_lower_bound':2**(gamma/2),
            'symbolic':symbolic_detector()}
    output['finite_hash_trials']=[hash_trial(n,k,tries=t) for n,k,t in [(8,2,300),(10,2,200),(12,2,120),(14,2,100),(16,2,40)]]
    outpath=Path(__file__).resolve().parents[1]/'results'/'egas_w_ghz_extension.json'
    outpath.write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps({k:v for k,v in output.items() if k!='symbolic'},indent=2))
    print('20 orthogonal Cayley-coefficient witnesses, rank 20; exact examples:')
    print(json.dumps(output['symbolic']['examples'],indent=2))
if __name__=='__main__':main()
