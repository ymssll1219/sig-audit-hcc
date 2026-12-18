"""Frisch–Waugh–Lovell decomposition for a mean of within-profile gene ranks.
No causality is identified by the accounting identity. Intercepts are required.
"""
import numpy as np
import pandas as pd

def orth(z,x):
    if z.ndim!=2 or np.linalg.matrix_rank(z)!=z.shape[1] or not np.all(z[:,0]==1):
        raise ValueError('A full-rank nuisance design with intercept is required')
    q=np.linalg.qr(z,mode='reduced')[0]
    return x-q@(q.T@x)

def decompose(ranks,score,sd,outcomes,nuisance,genes,endpoints,groups=None,tol=1.e-10):
    """Ranks are NOT gene-standardized. The common residual score variance is model-specific."""
    R=np.asarray(ranks,float);x=np.asarray(score,float);Y=np.asarray(outcomes,float)
    n,g=R.shape
    groups=groups if groups is not None else ['all']*g
    if not (g==len(genes)==len(set(genes))==len(groups) and x.shape==(n,) and Y.shape==(n,len(endpoints)) and sd>0):
        raise ValueError('Incompatible design or score')
    affine=R.mean(1)/sd-x
    if np.ptp(affine)>tol:raise ValueError('Score is not the calibrated arithmetic rank mean')
    parts={};betas={};details={};proof=[]
    for k,z in nuisance.items():
        Z=np.asarray(z,float)
        if np.linalg.matrix_rank(np.column_stack([Z,x]))!=Z.shape[1]+1:raise ValueError('Collinear score')
        rx=orth(Z,x);ry=orth(Z,Y);r=orth(Z,R)
        err=np.max(np.abs(rx-r.mean(1)/sd))
        denom=rx@rx
        if not (denom>1.e-16 and err<tol):raise ArithmeticError('Invalid denominator or affine identity')
        cov=r.T@ry/(n-1);var=denom/(n-1)
        C=cov/(g*sd*var)
        ols=np.linalg.lstsq(np.column_stack([Z,x]),Y,rcond=None)[0][-1]
        fwl=(rx@ry)/denom
        if max(abs(C.sum(0)-ols).max(),abs(fwl-ols).max())>=tol:raise AssertionError('Additivity failed')
        parts[k]=C;betas[k]=ols;details[k]=(cov,var)
        for j,cp in enumerate(endpoints):
            proof.append(dict(checkpoint=cp,model=k,beta_OLS=ols[j],beta_FWL=fwl[j],sum_contributions=C[:,j].sum(),
                      abs_error=abs(C[:,j].sum()-ols[j]),residual_score_variance=var,residualization_error=err,
                      sigma_349=sd,n=n,n_genes=g,tolerance=tol,passed=bool(abs(C[:,j].sum()-ols[j])<tol)))
    parts['delta']=parts['M3']-parts['M2']
    betas['delta']=betas['M3']-betas['M2']
    for j,cp in enumerate(endpoints):
        v=parts['delta'][:,j].sum()
        d=betas['delta'][j];edev=abs(v-d)
        if edev>=tol:raise AssertionError('Change identity failed')
        proof.append(dict(checkpoint=cp,model='delta',beta_OLS=d,beta_FWL=np.nan,sum_contributions=v,
              abs_error=edev,residual_score_variance=np.nan,residualization_error=np.nan,
              sigma_349=sd,n=n,n_genes=g,tolerance=tol,passed=bool(edev<tol)))
    rows=[]
    for i,(gene,group) in enumerate(zip(genes,groups)):
        for j,cp in enumerate(endpoints):
            row=dict(gene=gene,group=group,checkpoint=cp,n=n,n_genes=g,sigma_349=sd)
            for k in ('M2','M3'):
                row.update({f'cov_residual_{k}':details[k][0][i,j],
                            f'var_score_residual_{k}':details[k][1],
                            f'c_{k}':parts[k][i,j],f'beta_{k}':betas[k][j]})
            row.update(delta_c=parts['delta'][i,j],delta_beta=betas['delta'][j])
            rows.append(row)
    return pd.DataFrame(rows),pd.DataFrame(proof),parts,betas

def cancellation(vals):
    """0=no opposing sign, 1=complete offset. A zero gross sum is undefined."""
    x=np.asarray(vals,float)
    pos=x[x>0].sum();neg=x[x<0].sum();gross=pos-neg;net=pos+neg
    return dict(positive_sum=pos,negative_sum=neg,net=net,gross=gross,
       positive_n=int((x>0).sum()),negative_n=int((x<0).sum()),zero_n=int((x==0).sum()),
       cancellation=1-abs(net)/gross if gross>0 else np.nan)
def summaries(parts,betas,group_labels,endpoints):
    """Gene sign cancellation within groups and between group nets are different quantities."""
    labels=np.asarray(group_labels)
    levels=list(dict.fromkeys(labels.tolist()))
    ans=[]
    for key,vals in parts.items():
        for j,cp in enumerate(endpoints):
            groups={k:vals[labels==k,j] for k in levels}
            groups['TOTAL']=vals[:,j]
            between=cancellation([groups[k].sum() for k in levels])['cancellation']
            for k,terms in groups.items():
                d=cancellation(terms)
                total=betas[key][j]
                ans.append(dict(checkpoint=cp,model=key,group=k,n_genes=len(terms),**d,
                        total_slope=total,signed_percent=100*d['net']/total if abs(total)>1.e-14 else np.nan,
                        between_group_cancellation=between))
    return pd.DataFrame(ans)

def paired_fwl_boot(R,x,sd,Y,nuisance,replicates=1000,seed=107011):
    """Calibrations and membership are fixed. Same patient indices for each endpoint and model."""
    n,g=R.shape;out={}
    ids=np.random.default_rng(seed).integers(n,size=(replicates,n))
    for key,z in nuisance.items():
        cache=[]
        for start in range(0,len(ids),40):
            block=ids[start:start+40]
            mat=np.column_stack([x,Y,R])[block]
            q,w=np.linalg.qr(z[block],mode='reduced')
            if (np.abs(np.diagonal(w,axis1=1,axis2=2))<1e-12).any():raise ArithmeticError('Rank-deficient resample')
            res=mat-q@(np.swapaxes(q,1,2)@mat)
            rx=res[:,:,0];y=res[:,:,1:1+Y.shape[1]];r=res[:,:,1+Y.shape[1]:]
            den=(rx**2).sum(axis=1)[:,None,None]
            C=(np.swapaxes(r,1,2)@y)/(g*sd*den)
            estimate=(rx[:,:,None]*y).sum(axis=1)/den[:,0]
            if not np.isfinite(C).all() or np.abs(C.sum(1)-estimate).max()>=1e-10:
                raise AssertionError('Bootstrap identity')
            for j in (0,len(block)-1):
                ind=block[j]
                alt=np.linalg.lstsq(np.column_stack([z[ind],x[ind]]),Y[ind],rcond=None)[0][-1]
                np.testing.assert_allclose(alt,C[j].sum(0),atol=1e-10,rtol=0)
            cache.append(C)
        out[key]=np.concatenate(cache)
    out['delta']=out['M3']-out['M2']
    return out
