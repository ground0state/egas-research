import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import minimize
import time,json
ALPHA=1-2**-.5; BETA=2**.5-1
CUTS=[((0,),ALPHA),((1,),ALPHA),((2,),ALPHA),((3,),ALPHA),((0,1),BETA),((0,3),BETA)]

def input_tensor(n,t):
    d=2**n
    T=np.zeros((d,)*4)
    for x in range(d):
        for y in range(d): T[x,y,x,y]=t**((x^y).bit_count())
    return T/np.linalg.norm(T)

def apply_axis(T,A,axis):
    return np.moveaxis(np.tensordot(A,T,axes=(1,axis)),0,axis)

def objective_tensor(T,grad=True):
    s=np.vdot(T,T).real
    if not np.isfinite(s) or s<1e-150: raise FloatingPointError('zero state')
    out=0.; G=np.zeros_like(T); ent=[]
    for left,w in CUTS:
        right=tuple(k for k in range(4) if k not in left)
        perm=left+right; inv=np.argsort(perm); shape=T.transpose(perm).shape
        M=T.transpose(perm).reshape(np.prod(shape[:len(left)]),-1)
        rho=M@M.conj().T/s
        p,U=np.linalg.eigh(rho)
        p=np.maximum(p,0); logs=np.log2(np.maximum(p,1e-300))
        e=-p@logs; out+=w*e; ent.append(float(e))
        if grad:
            # derivative with complex Euclidean inner product Re <G,dT>.
            gradM=(-2*w/s)*(U@((logs+e)[:,None]*(U.conj().T@M)))
            G+=gradM.reshape(shape).transpose(inv)
    return out,G,ent

def unpack(x,d,cplx):
    if cplx:
        a=x.reshape(2,4,d,d); return a[0]+1j*a[1]
    return x.reshape(4,d,d)
def pack(A,cplx):
    return np.stack((A.real,A.imag)).reshape(-1) if cplx else A.real.reshape(-1)

def value_grad(x,T,cplx,retent=False):
    d=T.shape[0]; A=unpack(x,d,cplx); layers=[T]
    for i in range(4):
        layers.append(apply_axis(layers[-1],A[i],i))
    val,G,ents=objective_tensor(layers[-1],not retent)
    if retent: return val,ents
    dA=np.zeros_like(A)
    for i in range(3,-1,-1):
        M=np.moveaxis(layers[i],i,0).reshape(d,-1)
        P=np.moveaxis(G,i,0).reshape(d,-1)
        dA[i]=P@M.conj().T
        G=apply_axis(G,A[i].conj().T,i)
    return -val,-pack(dA,cplx)

def start_matrix(d,rng,cplx,kind):
    I=np.tile(np.eye(d),(4,1,1)); noise=rng.normal(size=I.shape)
    if cplx: noise=noise+1j*rng.normal(size=I.shape)
    if kind=='identity': return I.astype(complex if cplx else float)
    if kind=='near': return I+.25*noise/np.sqrt(d)
    if kind=='random': return noise/np.sqrt(d)
    if kind=='diag': return I*np.exp(rng.normal(0,1.1,size=(4,d,1)))
    if kind=='ill':
        # nearly rank-deficient random filters
        out=[]
        for a in noise:
            U,_,V=np.linalg.svd(a); sv=np.exp(-rng.uniform(0,5,size=d));out.append(U@np.diag(sv)@V)
        return np.array(out)

def optimize(n,t,restarts,seed=112):
    rng=np.random.default_rng(seed+int(t*1000)+10000*n); T=input_tensor(n,t);d=T.shape[0]
    baseline=objective_tensor(T,False)[0]
    report={'n':n,'t':t,'baseline':baseline/n,'best':baseline/n,'runs':[]}
    begin=time.time()
    for cplx in [False,True]:
        for k in range(restarts):
            kind=['identity','near','random','diag','ill'][k%5]
            A=start_matrix(d,rng,cplx,kind)
            x0=pack(A,cplx)
            try:
                r=minimize(value_grad,x0,args=(T,cplx),jac=True,method='L-BFGS-B',options={'maxiter':200,'ftol':1e-12,'gtol':1e-7,'maxls':35})
                val,ents=value_grad(r.x,T,cplx,True); val/=n
                info={'complex':cplx,'kind':kind,'value':val,'iters':int(r.nit),'success':bool(r.success),'gradnorm':float(np.linalg.norm(r.jac)),'entropies':[e/n for e in ents]}
                report['runs'].append(info)
                if val>report['best']: report['best']=val
            except Exception as e: report['runs'].append({'complex':cplx,'kind':kind,'error':str(e)})
    report['secs']=time.time()-begin
    return report

if __name__=='__main__':
    from scipy.optimize import check_grad
    T=input_tensor(1,.3); rng=np.random.default_rng(2)
    for c in [False,True]:
        x=pack(start_matrix(2,rng,c,'near'),c)
        err=check_grad(lambda x: value_grad(x,T,c)[0],lambda x:value_grad(x,T,c)[1],x)
        print('gradient check',c,err,flush=True)
    results=[]
    for n in [1,2,3]:
        for t in [.1,.3,.5,.8]:
            res=optimize(n,t,5)
            results.append(res)
            with open('egas_results.json','w') as f:json.dump(results,f,indent=2)
            print('n',n,'t',t,'baseline',res['baseline'],'best',res['best'],'delta',res['best']-res['baseline'],'sec',res['secs'],'successful',sum(r.get('success',False) for r in res['runs']),flush=True)
