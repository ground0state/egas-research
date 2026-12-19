import itertools as it, math, json, sys, time
from collections import defaultdict
import numpy as np
from scipy.linalg import eigh,svd
from scipy.special import logsumexp
a=1-1/np.sqrt(2); b=np.sqrt(2)-1
# 4-bit column type; full symmetric n-copy space orbit basis by histograms.
def partitions(n,cap=None):
    if n==0:
        yield ()
        return
    for j in range(min(n,cap or n),1-1,-1):
        for p in partitions(n-j,j): yield (j,)+p
def c_eigen(p):
    cs=[j-i for i,k in enumerate(p) for j in range(k)]
    return sum(cs)+.01*(sum(x*x for x in cs)-len(cs)*(len(cs)-1)/2)
def ent(p):
    n=sum(p)
    return -sum(k/n*math.log2(k/n) for k in p)
def weights(hist):
    return tuple(sum(1 for v in hist if v & (1<<s)) for s in range(4))
def orbit_size(hist):
    return math.factorial(len(hist))//math.prod(math.factorial(hist.count(j)) for j in set(hist))
def mix(hist,indices,mask,rotation):
    v=list(hist)
    for i,j in zip(indices,rotation):
        v[i]=(hist[i]&~mask)|(hist[j]&mask)
    return tuple(sorted(v))
def matrix(hists,mask,three):
    d=len(hists)
    ni={h:i for i,h in enumerate(hists)}
    ns=np.sqrt(np.array([orbit_size(h) for h in hists],dtype=float))
    W=np.zeros((d,d))
    n=len(hists[0])
    pairs=list(it.combinations(range(n),2))
    triples=list(it.combinations(range(n),3)) if three else []
    for k,h in enumerate(hists):
        counts=defaultdict(float)
        for i,j in pairs:
            counts[mix(h,(i,j),mask,(j,i))]+=1
        for i,j,l in triples:
            counts[mix(h,(i,j,l),mask,(j,l,i))]+=.01
            counts[mix(h,(i,j,l),mask,(l,i,j))]+=.01
        for g,c in counts.items():
            j=ni[g]; W[j,k]=c*ns[k]/ns[j]
    assert np.max(np.abs(W-W.T))<1e-8
    return (W+W.T)/2
def get_op(hists,mask,labels,three):
    vals,U=eigh(matrix(hists,mask,three))
    allv=np.array([x[0] for x in labels])
    ind=np.abs(vals[:,None]-allv[None,:]).argmin(axis=1)
    err=np.max(np.abs(vals-allv[ind]))
    assert err<1e-7, (err,mask,vals)
    l=np.array([labels[j][1] for j in ind])
    return l,U
def states(hists,ts):
    n=len(hists[0]); V=np.zeros((len(hists),len(ts)))
    for i,h in enumerate(hists):
        # site order little endian, AC equal, BD equal: 0,5,10,15.
        if all(j in (0,5,10,15) for j in h):
            k=sum(j in (5,10) for j in h)
            V[i]=[math.sqrt(orbit_size(h))*t**k/(2*(1+t*t))**(n/2) for t in ts]
    return V
def apply_power(v,U,l,r):
    return U@(2**(l*r/2)*(U.T@v).T).T
def calc(n,ts,rs):
    start=time.time()
    # For n<=5 transposition eigenvalues distinct; use 3-cycle term beyond.
    three=n>=6
    labels=[(c_eigen(p) if three else sum(j-i for i,k in enumerate(p) for j in range(k)),n*ent(p),p) for p in partitions(n)]
    ev=[x[0] for x in labels]; assert len(set(ev))==len(ev)
    blocks=defaultdict(list)
    for h in it.combinations_with_replacement(range(16),n):
        k=weights(h)
        if k[0]==k[2] and k[1]==k[3]:
            blocks[k].append(h)
    tot=np.zeros((len(rs),len(ts)))
    masses=np.zeros(len(ts)); maxdim=0
    for labels_w,hists in blocks.items():
        V=states(hists,ts)
        if not np.any(V): continue
        masses+=np.sum(V*V,axis=0); maxdim=max(maxdim,len(hists))
        # singleton entropy operators commute with each other and with both cuts.
        Lsum=np.zeros((len(hists),len(hists)))
        for mask in (1,2,4,8):
            l,U=get_op(hists,mask,labels,three); Lsum+=(U*l)@U.T
        lS,US=eigh(Lsum)
        lX,UX=get_op(hists,3,labels,three)
        lY,UY=get_op(hists,9,labels,three)
        # Split into common blocks using commuting singleton sum.
        cuts=np.r_[0,np.where(np.diff(lS)>1e-7)[0]+1,len(lS)]
        for lo,hi in zip(cuts[:-1],cuts[1:]):
            B=US[:,lo:hi]; v=B.T@V
            if np.max(np.abs(v))<1e-12: continue
            lx,ux=eigh(((UX.T@B).T*lX)@(UX.T@B))
            ly,uy=eigh(((UY.T@B).T*lY)@(UY.T@B))
            overlap=uy.T@ux
            v=ux.T@v
            for i,r in enumerate(rs):
                A=2**(r*lx/2); C=2**(r*ly/2)
                _,s,vh=svd(C[:,None]*overlap/A[None,:],full_matrices=False,lapack_driver='gesvd')
                Q=(np.sqrt(s)[:,None]*vh)*A[None,:]
                _,sQ,vhQ=svd(Q,full_matrices=False,lapack_driver='gesvd')
                Vw=vhQ@v
                tot[i]+=2**(r*a*lS[lo]/2)*np.sum((sQ**(2*b))[:,None]*Vw**2,axis=0)
    assert np.max(np.abs(masses-1))<1e-8,masses
    H=2*np.log2(tot)/np.array(rs)[:,None]/n
    data=dict(n=n,ts=ts,rs=rs,H=H.tolist(),maxdim=maxdim,blocks=len(blocks),runtime=time.time()-start)
    print(json.dumps(data),flush=True)
    return data
if __name__=='__main__':
    ts=[0.,.01,.1,.3,.5,.8,1.]
    rs=[.5,1.,2.,3.,4.]
    out=[]
    for n in map(int,sys.argv[1:]):
        out.append(calc(n,ts,rs))
        with open('egas_twist_blocks_results.json','w') as f: json.dump(out,f,indent=2)
