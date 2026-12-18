"""Rank associations, HC3 OLS, paired patient bootstrap and multiplicity control."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata,spearmanr,norm
from importlib import import_module

_audit_engine = import_module("03_audit_engine")
bh = _audit_engine.bh
CP = _audit_engine.CP
matrices = _audit_engine.matrices
standard = _audit_engine.standard
_audit_reference = import_module("04_audit_reference")
B = _audit_reference.B
need = _audit_reference.need
PROXIES=['absolute_purity','methyl_leuk']
TERMS=['score','age10','male','stage_advanced']
def draw(n,seed):
    return np.random.default_rng(seed).integers(n,size=(B,n))
def boot_rho(x,y,seed):
    ids=draw(len(y),seed)
    u=rankdata(x[ids],axis=1);u-=u.mean(1,keepdims=True)
    v=rankdata(y[ids],axis=1);v-=v.mean(1,keepdims=True)
    den=np.sqrt((u*u).sum(1)*(v*v).sum(1))
    need((den>0).all(),'At least one bootstrap sample has invariant ranks')
    return (u*v).sum(1)/den
def proxies(x,tc):
    rows=[]
    for j,name in enumerate(PROXIES):
        y=tc['proxy'][:,j];s=106109+j
        r,p=spearmanr(x,y);lo,hi=np.quantile(boot_rho(x,y,s),[.025,.975])
        rows.append(dict(proxy=name,n=len(x),rho=r,L95=lo,U95=hi,p=p,bootstrap=B,seed=s))
    t=pd.DataFrame(rows);t['q_BH']=bh(t.p)
    return t
def hc3(x,y):
    """Sandwich using leverage-corrected residuals and the normal reference."""
    need(np.linalg.matrix_rank(x)==x.shape[1],'Score collinear with adjustment terms')
    p=np.linalg.pinv(x)
    b=p@y
    h=(x*p.T).sum(1)
    need((h<1-1.e-12).all(),'Leverage too high for HC3')
    u=(y-x@b)/(1-h)[:,None]
    se=np.sqrt((p[1,:,None]**2*u**2).sum(0))
    need((se>0).all() and np.isfinite(se).all(),'Non-estimable HC3 standard errors')
    beta=b[1];half=norm.ppf(.975)*se;pv=2*norm.sf(abs(beta/se))
    return dict(beta=beta,HC3_SE=se,L95=beta-half,U95=beta+half,p=pv,q_BH=bh(pv),
                R2=1.-((y-x@b)**2).sum(0)/((y-y.mean(0))**2).sum(0))
def boot_slopes(X,Y,ids):
    """Fixed 349-case calibration and outcome units. Only matched case rows resample."""
    out=[]
    for step in range(0,len(ids),80):
        block=ids[step:step+80]
        x=X[block];yt=Y[block]
        t=x.swapaxes(1,2)
        sol=np.linalg.solve(t@x,t@yt)
        out.append(sol[:,1,:])
    vals=np.concatenate(out,axis=0)
    need(np.isfinite(vals).all(),'Nonfinite bootstrap estimate')
    for j in [0,len(ids)//2-1,len(ids)-1]:
        target=np.linalg.lstsq(X[ids[j]],Y[ids[j]],rcond=None)[0][1]
        if not np.allclose(vals[j],target,atol=3.e-10,rtol=0):raise ArithmeticError('OLS resample check failed')
    return vals
def paired(v,seed):
    lo,hi=np.quantile(v,[.025,.975])
    left=int((v<=0).sum());right=int((v>=0).sum())
    return dict(L95=lo,U95=hi,n_le0=left,n_ge0=right,p=min(1.,2*(min(left,right)+1)/(len(v)+1)),seed=seed)
def checkpoints(x,tc):
    y=tc['outcomes'];n=len(x)
    w=pd.DataFrame({'checkpoint':CP,'n':n,'bootstrap':B})
    shared={};per_end={};diag=[]
    for model,z in matrices(tc).items():
        X=np.column_stack([z[:,0],x,z[:,1:]])
        result=hc3(X,y)
        mat=standard(X[:,1:]);s=np.linalg.svd(mat,compute_uv=False)
        cond=s[0]/s[-1];vif=np.diag(np.linalg.inv(np.corrcoef(mat.T)))
        for col,value in zip(TERMS+(PROXIES if model=='M3' else []),vif):
            diag.append(dict(model=model,term=col,VIF=value,condition_index=cond,flag=value>=5 or cond>30))
        for key,val in result.items():w[model if key=='beta' else model+'_'+key]=val
        w[model+'_max_VIF']=vif.max();w[model+'_condition_index']=cond
        shared[model]=boot_slopes(X,y,draw(n,107011))
        per_end[model]=np.column_stack([shared[model][:,0]]+
            [boot_slopes(X,y[:,[j]],draw(n,107011+j))[:,0] for j in range(1,len(CP))])
    w['delta']=w.M3-w.M2;w['change_abs']=w.M3.abs()-w.M2.abs()
    w['smaller_absolute_slope']=w.change_abs<0
    w['sign_reversal']=w.M2*w.M3<0
    w['both_significant_reversal']=w.sign_reversal&(w.M2_q_BH<.05)&(w.M3_q_BH<.05)
    for field,b in [('delta',per_end),('shared_delta',shared)]:
        d=b['M3']-b['M2']
        stats=pd.DataFrame([paired(d[:,j],107011+(j if field=='delta' else 0)) for j in range(len(CP))])
        stats['q_BH']=bh(stats.p)
        w=w.join(stats.add_prefix(field+'_'))
    return w,pd.DataFrame(diag)
