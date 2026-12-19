import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1';os.environ['MKL_NUM_THREADS']='1'
import numpy as np,time,json
from scipy.optimize import minimize
from egas_experiment import input_tensor,pack,value_grad,start_matrix
from egas_diagonal import diag_opt,product_seed

def fromz(z):
    d=len(z)//2;u=np.exp((z[:d]-np.mean(z[:d]))/4);v=np.exp((z[d:]-np.mean(z[d:]))/4)
    return np.array([np.diag(u),np.diag(v),np.diag(u),np.diag(v)])
out=[]
for n in [1,2,3,4]:
    for t in [.1,.3,.5,.8] if n<=3 else [.1,.3,.5]:
        begin=time.time(); T=input_tensor(n,t);d=T.shape[0];rng=np.random.default_rng(338+n*251+int(t*1000));base=diag_opt(1,t,69,restarts=10)[0][1];z=product_seed(base,n);A=fromz(z)
        rec=[]; best=(-np.inf,None)
        for cplx in [False,True]:
            for k,scale in enumerate([0,.03,.2,.7,1.5] if n<=3 else [0,.1,.7]):
                x=A.astype(complex if cplx else float)
                noise=rng.normal(size=x.shape)/np.sqrt(d)
                if cplx:noise=noise+1j*rng.normal(size=x.shape)/np.sqrt(d)
                x=x+scale*noise
                x0=pack(x,cplx)
                val0,ents=value_grad(x0,T,cplx,True);val0/=n
                try:
                    if scale==0:
                        val=val0;r=None
                    else:
                        r=minimize(value_grad,x0,args=(T,cplx),jac=True,method='L-BFGS-B',options={'maxiter':200 if n<=3 else 100,'ftol':1e-11,'gtol':1e-6,'maxls':30})
                        val,ents=value_grad(r.x,T,cplx,True);val/=n
                    info={'cplx':cplx,'scale':scale,'initial':val0,'value':val,'iterations':0 if r is None else int(r.nit),'success':True if r is None else bool(r.success),'ents':[e/n for e in ents]};rec.append(info)
                    if val>best[0]:best=(val,info)
                except Exception as e:rec.append({'error':str(e),'cplx':cplx,'scale':scale})
        out.append({'n':n,'t':t,'best':best[0],'best_info':best[1],'runs':rec,'secs':time.time()-begin});json.dump(out,open('egas_seeded_results.json','w'),indent=2)
        print('full seeded',n,t,best[0],best[1]['cplx'],best[1]['scale'],'sec',time.time()-begin,flush=True)
