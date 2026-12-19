import numpy as np
from itertools import permutations,product
from scipy.linalg import eigh
from functools import lru_cache
from math import factorial
n=3
d=2**(4*n)
perms=list(permutations(range(n)))
def sign(p):
    return (-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
@lru_cache(None)
def perm_idx(sites,p):
    axes=list(range(4*n))
    for s in sites:
        for i in range(n):
            axes[s*n+i]=s*n+p[i]
    return np.arange(d).reshape((2,)*(4*n)).transpose(axes).ravel()
def proj(v,sites,k):
    if n==3 and k==1: return v-proj(v,sites,0)-proj(v,sites,2)
    return sum((1 if k==0 else sign(p))*v[perm_idx(sites,p)] for p in perms)/factorial(n)
def tp(t):
    y=np.zeros((2,)*4)
    y[0,0,0,0]=y[1,1,1,1]=1
    y[0,1,0,1]=y[1,0,1,0]=t
    z=y
    for i in range(n-1): z=np.multiply.outer(z,y)
    z=z.transpose([4*i+s for s in range(4) for i in range(n)]).ravel()
    return z/np.linalg.norm(z)
sites_ab=(0,1);sites_ad=(0,3)
def comm(v):
    return proj(proj(v,sites_ad,0),sites_ab,0)-proj(proj(v,sites_ab,0),sites_ad,0)
def eigpow(M,p):
    a,u=eigh((M+M.T)/2)
    if np.min(a)<=0: raise ValueError(f'nonpositive {a}')
    return (u*a**p)@u.T
def obs(v):
    # Restrict to cyclic subspace of the two sets of projections.
    b=[v/np.linalg.norm(v)]
    j=0
    while j<len(b):
        for sites in (sites_ab,sites_ad):
            for k in (0,2):
                q=proj(b[j],sites,k)
                for _ in range(2):
                    for e in b: q-=np.dot(e,q)*e
                norm=np.linalg.norm(q)
                if norm>1e-10: b.append(q/norm)
        j+=1
        if len(b)>100: raise Exception("large subspace")
    B=np.column_stack(b)
    mats=[]
    for sites in (sites_ab,sites_ad):
        p0=B.T@np.column_stack([proj(e,sites,0) for e in b])
        p2=B.T@np.column_stack([proj(e,sites,2) for e in b])
        p1=np.eye(len(b))-p0-p2
        # 2^(3 H([2,1]/3))=27/4; 2^(3 log 3)=27
        mats.append((p0,p1,p2))
    return mats
alpha=1-np.sqrt(2)/2
beta=np.sqrt(2)-1
w=alpha/2
z=beta/2
def eval_obs(mats,r,K):
    xp,yp=mats
    powers=lambda ps,v: sum(c*p for c,p in zip(np.array([1.,6.75,27.])**v,ps))
    U=powers(xp,r/2); Ui=powers(xp,-r/2); V=powers(yp,r/2)
    _,sing,vh=np.linalg.svd(V@Ui)
    # write G as a Gram matrix to avoid tiny negative eigenvalues
    Q=(np.sqrt(sing)[:,None]*vh)@U
    G=Q.T@Q
    _,singq,vhq=np.linalg.svd(Q)
    return np.sum(singq**(4*z)*vhq[:,0]**2)*6.75**(r*w*K)
def run(t):
    v=tp(t)
    sectors=[]
    for lab in product((0,1),repeat=4):
        u=v.copy()
        for s,k in enumerate(lab): u=proj(u,(s,),k)
        p=np.dot(u,u)
        if p>1e-18: sectors.append((p,sum(lab),obs(u)))
    estimates=[]
    for r in (1.,2.,4.,6.,8.,10.):
        e=sum(p*eval_obs(m,r,K) for p,K,m in sectors)
        estimates.append(2*np.log2(e)/(r*n))
    print(f't={t:g}, comm={np.linalg.norm(comm(v)):.10g}, sector_mass={sum(s[0] for s in sectors):.12f}, dims={[len(s[2][0][0]) for s in sectors]}, H3={estimates}')
for t in (0,.1,.3,.5,.8,1.): run(t)
