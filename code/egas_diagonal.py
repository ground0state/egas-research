import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1';os.environ['MKL_NUM_THREADS']='1'
import numpy as np, time,json
from scipy.optimize import minimize
from scipy.special import logsumexp
from egas_experiment import ALPHA,BETA,input_tensor,pack,value_grad,start_matrix

def diag_fun(z,logM):
    d=logM.shape[0]; u,v=z[:d],z[d:]; logp=logM+u[:,None]+v[None,:]; logp-=logsumexp(logp); p=np.exp(logp)
    lx=logsumexp(logp,axis=1); ly=logsumexp(logp,axis=0)
    h=-(2*ALPHA*(lx[:,None]+ly[None,:])+2*BETA*logp)/np.log(2)
    val=np.sum(p*h); q=p*(h-val)
    grad=np.r_[q.sum(axis=1),q.sum(axis=0)]
    return -val,-grad

def product_seed(z,n):
    return np.r_[[sum(z[(x>>i)&1] for i in range(n)) for x in range(2**n)],[sum(z[2+((y>>i)&1)] for i in range(n)) for y in range(2**n)]]

def diag_opt(n,t,seed,base1=None,restarts=12):
    d=2**n;rng=np.random.default_rng(seed+n*319+int(t*1000));bits=np.array([[int(j).bit_count() for j in range(d)]])[0]; logM=2*np.log(t)*bits[np.arange(d)[:,None]^np.arange(d)[None,:]]
    starts=[('identity',np.zeros(2*d))]
    if base1 is not None:
        z=product_seed(base1,n);starts.append(('product',z))
        for k in range(n):
            # bit permutation flips jointly X and Y, separate starts with product opt plus noise
            perm=np.arange(d)^(1<<k);starts.append(('product_flip',np.r_[z[:d][perm],z[d:][perm]]+rng.normal(0,.2,2*d)))
    for i in range(restarts):
        scale=[.5,1,3,5,10][i%5];starts.append(('random'+str(scale),rng.normal(0,scale,2*d)))
    best=(-np.inf,None,None); records=[]
    for kind,start in starts:
        r=minimize(diag_fun,start,args=(logM,),jac=True,method='L-BFGS-B',options={'maxiter':400,'ftol':1e-12,'gtol':1e-8,'maxls':40})
        val=-r.fun/n
        records.append((kind,val,int(r.nit),bool(r.success)))
        if val>best[0]:best=(val,r.x,kind)
        if kind=='product' and -diag_fun(start,logM)[0]/n>best[0]:best=(-diag_fun(start,logM)[0]/n,start,'product_initial')
    return best,records

if __name__=='__main__':
    out=[]; bases={}
    for t in [.1,.3,.5,.8]:
        b,records=diag_opt(1,t,69,restarts=20); bases[t]=b[1]
        print('base',t,b[0],b[2],b[1],flush=True)
        for n in [2,3,4,5,6,8]:
            begin=time.time(); b,records=diag_opt(n,t,69,bases[t],restarts=12 if n<=6 else 6)
            print('diag',n,t,b[0],b[2], 'sec',time.time()-begin,flush=True)
            out.append({'n':n,'t':t,'best':b[0],'z':b[1].tolist(),'kind':b[2],'runs':records});json.dump(out,open('egas_diagonal_results.json','w'),indent=2)
