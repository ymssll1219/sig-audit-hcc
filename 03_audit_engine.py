"""Vectorised midrank scoring and matched nulls. Input genes follow the local reference order.
Pure computations only. No file writes or network access. NumPy, SciPy and pandas.
"""
import numpy as np
import pandas as pd
from scipy.stats import rankdata
CP=['PDCD1','CD274','CTLA4','HAVCR2','LAG3','TIGIT']
NAMES={'N1':'Unrestricted','N2':'Abundance','N3':'Variability','N4':'Lineage','N5':'Delete11',
       'S1':'Lineage_decile','S2':'SC_pool_random','S3':'Lineage_nearest30'}
METRICS=['rho_leuk','rho_DNA','median_delta','median_abs_delta','abs_median_delta','median_M2','median_M3',
         'abs_rho_leuk','abs_rho_DNA','median_abs_M2','median_abs_M3']
DELETE_METRICS=['drop_abs_leuk','drop_abs_DNA','median_drop_abs_delta','drop_median_abs_delta',
                'drop_abs_median_delta','M2_pos_to_neg_count','M2_all_pos_to_neg','M3_pos_to_neg_count',
                'M3_all_pos_to_neg','M2_sign_changes','M3_sign_changes']
PRIMARY=['rho_leuk','rho_DNA','median_delta']
DEL_PRIMARY=['drop_abs_leuk','median_drop_abs_delta','M2_all_pos_to_neg']
def standard(x):
    x=np.asarray(x,dtype=float);s=x.std(axis=0,ddof=1)
    if (s<=0).any() or not np.isfinite(x).all():raise ValueError('Non-finite or invariant column')
    return (x-x.mean(axis=0))/s
def bh(vals):
    x=np.asarray(vals,dtype=float)
    if not (np.isfinite(x).all() and (x>=0).all() and (x<=1).all()):raise ValueError('Invalid P')
    o=np.argsort(x,kind='stable')
    ans=np.empty_like(x)
    ans[o]=np.minimum(1,np.minimum.accumulate((len(o)*x[o]/np.arange(1,len(o)+1))[::-1])[::-1])
    return ans
def empirical(x,obs,tol=1.e-12):
    x=np.asarray(x,float).ravel()
    if not np.isfinite(x).all() or not np.isfinite(obs):raise ValueError('Non-finite comparison')
    lo=int((x<obs-tol).sum());hi=int((x>obs+tol).sum());n=len(x);eq=n-lo-hi
    lower=(1+n-hi)/(n+1);upper=(1+n-lo)/(n+1)
    p=min(1.,2*min(lower,upper))
    q=np.quantile(x,[.025,.25,.50,.75,.975])
    return dict(draws=n,observed=obs,null_mean=x.mean(),null_sd=x.std(ddof=1),p025=q[0],Q1=q[1],
                null_median=q[2],Q3=q[3],IQR=q[3]-q[1],p975=q[4],n_less=lo,n_equal=eq,n_greater=hi,
                percentile=100*(lo+.5*eq)/n,lower_tail=lower,upper_tail=upper,empirical_p_two_sided=p)
def get_codes(tc,genes):
    ix=pd.Index(tc['genes']).get_indexer(genes)
    if (ix<0).any() or len(set(genes))!=len(genes) or not len(genes):
        raise ValueError('All symbols must be unique, known and nonempty')
    return ix
def matrices(tc):
    c=np.asarray(tc['clinical'],float)
    return {'M2':np.column_stack((np.ones(len(c)),c)),
            'M3':np.column_stack((np.ones(len(c)),c,standard(tc['proxy'])))}
def residual(q,x):return x-q@(q.T@x)
def midranks(tc,indices):
    """Preserve all tied zeros. 1024 counts per rank unit, stored as uint16 integers."""
    return tc['codes'][indices].astype(np.float64)/1024.
def calc_batch(tc,idx,chunk=160):
    """Calculate one row per panel with fixed size, β per TCGA calibration SD.
    All tie ranks are computed on the matched patients after, never before, subsetting.
    """
    if not isinstance(idx,np.ndarray):idx=np.asarray(idx)
    if idx.ndim!=2 or not idx.shape[1] or (idx<0).any() or (idx>=len(tc['genes'])).any():
        raise ValueError('Wrong shape or gene index')
    if idx.shape[1]>1 and (np.diff(np.sort(idx,axis=1),axis=1)==0).any():raise ValueError('Duplicate panel index')
    y=tc['outcomes'];pr=tc['proxy'];match=tc['matched']
    z=matrices(tc)
    q={k:np.linalg.qr(v,mode='reduced')[0] for k,v in z.items()}
    y_res={k:residual(q[k],y) for k in z}
    zt={k:standard(v[:,1:]) for k,v in z.items()}
    inv={k:np.linalg.inv(u.T@u/(len(u)-1)) for k,u in zt.items()}
    p_std=standard(rankdata(pr,axis=0))
    ans=[]
    for off in range(0,len(idx),chunk):
        bank=idx[off:off+chunk]
        # Integer accumulation is exact even if library or panel order changes.
        sums=tc['codes'][bank].sum(1,dtype=np.int64).T
        raw=sums.astype(float)/(1024.*bank.shape[1])
        s=standard(raw)[match]
        rho=standard(rankdata(sums[match],axis=0)).T@p_std/(len(y)-1)
        rr={'mean_349':raw.mean(0),'sd_349':raw.std(0,ddof=1),'rho_DNA':rho[:,0],'rho_leuk':rho[:,1],
            'abs_rho_DNA':np.abs(rho[:,0]),'abs_rho_leuk':np.abs(rho[:,1])}
        bs={}
        for k in z:
            x=residual(q[k],s)
            den=(x*x).sum(0)
            if (den<=1.e-16).any():raise ValueError('Degenerate adjusted score')
            bs[k]=(x.T@y_res[k])/den[:,None]
            # Schur complement gives diagonal of augmented inverse correlation matrix.
            r=zt[k].T@standard(s)/(len(s)-1)
            tmp=inv[k]@r
            vif=1./(1.-np.sum(tmp*r,axis=0))
            max_other=(np.diag(inv[k])[:,None]+tmp**2*vif).max(axis=0)
            rr[k+'_max_VIF']=np.maximum(vif,max_other)
        bs['delta']=bs['M3']-bs['M2']
        for k,v in bs.items():
            rr['median_'+k]=np.median(v,axis=1)
            rr['median_abs_'+k]=np.median(np.abs(v),axis=1)
            for j,cp in enumerate(CP):rr[k+'_'+cp]=v[:,j]
        rr['abs_median_delta']=np.abs(rr['median_delta'])
        ans.append(pd.DataFrame(rr))
    out=pd.concat(ans,ignore_index=True)
    if not np.isfinite(out.to_numpy()).all():raise ValueError('Non-finite summary')
    return out
def with_deletion(df,full):
    """All shrinkage metrics are full minus retained. Distinguish three absolute summaries."""
    t=df.copy()
    for p in ('leuk','DNA'):t['drop_abs_'+p]=full['abs_rho_'+p]-t['abs_rho_'+p]
    dcols=['delta_'+cp for cp in CP]
    drops=np.abs(np.array([full[c] for c in dcols],float))-np.abs(t[dcols].to_numpy(float))
    t['median_drop_abs_delta']=np.median(drops,axis=1)
    for j,cp in enumerate(CP):t['drop_abs_delta_'+cp]=drops[:,j]
    for h in ('median_abs_delta','abs_median_delta'):t['drop_'+h]=full[h]-t[h]
    for model in ('M2','M3'):
        cols=[model+'_'+cp for cp in CP]
        f=np.array([full[c] for c in cols],float)
        b=t[cols].to_numpy(float)
        neg=(f>0)&(b<0)
        t[model+'_pos_to_neg_count']=neg.sum(1)
        t[model+'_all_pos_to_neg']=neg.all(1).astype(int)
        t[model+'_sign_changes']=(f*b<0).sum(1)
    return t
def decile(pool,obs):
    cuts=np.unique(np.quantile(pool,np.arange(1,10)/10))
    return np.searchsorted(cuts,pool,side='left'),np.searchsorted(cuts,obs,side='left'),cuts
def binning(pool,obs,kind,field):
    x=field[pool];ref=field[obs]
    if not (np.isfinite(x).all() and np.isfinite(ref).all()):
        raise ValueError('Unmeasured gene in matching feature')
    if kind=='N4':
        lo=int(np.ceil(min(ref.min(),x.min())*4));hi=int(np.ceil(max(ref.max(),x.max())*4))
        cuts=np.arange(lo,hi)/4.
    else:cuts=decile(x,ref)[2]
    orig=cuts.copy();merges=[]
    while True:
        codes=np.searchsorted(cuts,x,side='left')
        want=np.searchsorted(cuts,ref,side='left')
        n=np.bincount(codes,minlength=len(cuts)+1);t=np.bincount(want,minlength=len(cuts)+1)
        lacks=np.flatnonzero(t>n)
        if not len(lacks):break
        left=int(lacks[0]);pos=np.flatnonzero(n>t)
        if not len(pos):raise ValueError('Candidate pool cannot supply this panel')
        def cost(j):
            edges=cuts[min(j,left):max(j,left)]
            crosses=np.isin(edges,[0.,1.]).sum() if kind=='N4' else 0
            return (crosses,abs(j-left),j)
        right=int(min(pos,key=cost));i,j=sorted([left,right])
        merges.append(list(map(float,cuts[i:j])))
        cuts=np.delete(cuts,np.s_[i:j])
    return codes,want,cuts,orig,merges
def draw_sets(reg,obs,kind,B,seed):
    """Draw matched panels. No use of checkpoint estimates, purity or leukocyte values."""
    rng=np.random.default_rng(seed)
    obs=np.asarray(obs,int)
    if len(set(obs))!=len(obs):raise ValueError('Repeated target')
    pool=np.flatnonzero(reg['pool4' if kind in ('N4','S1','S2','S3') else 'pool123'].to_numpy(bool))
    pool=np.setdiff1d(pool,obs)
    details={'method':kind,'seed':int(seed),'draws':int(B),'pool_n':int(len(pool)),'target_n':int(len(obs)),'bins':[]}
    if kind=='N5':
        if len(obs)!=27:raise ValueError('Deletion control requires 27 genes')
        return np.array([rng.choice(obs,16,replace=False) for _ in range(B)]),dict(details,pool_n=27,size=16)
    if kind in ('N1','S2'):
        return np.array([rng.choice(pool,len(obs),replace=False) for _ in range(B)]),details
    col={'N2':'median_log','N3':'sd_log','N4':'GSE149614_L','S1':'GSE149614_L','S3':'GSE149614_L'}[kind]
    feature=reg[col].to_numpy(float)
    details['coordinate']=col
    if not np.isfinite(feature[obs]).all():raise ValueError('No complete lineage coverage for signature')
    bank=np.empty((B,len(obs)),np.int32)
    if kind=='S3':
        nearest=[pool[np.argsort(abs(feature[pool]-feature[i]),kind='stable')[:30+len(obs)]] for i in obs]
        for b in range(B):
            used=set()
            for j in rng.permutation(len(obs)):
                keep=[i for i in nearest[j] if i not in used][:30]
                val=keep[int(rng.integers(0,len(keep)))]
                used.add(val);bank[b,j]=val
        return bank,details
    codes,want,cuts,orig,merges=binning(pool,obs,kind,feature)
    details['original_cutpoints']=list(map(float,orig));details['final_cutpoints']=list(map(float,cuts));details['merges']=merges
    for code in np.unique(want):
        slots=np.flatnonzero(want==code)
        choices=pool[codes==code]
        details['bins'].append({'bin':int(code),'lower_open':float(cuts[code-1]) if code else None,
                  'upper_closed':float(cuts[code]) if code<len(cuts) else None,
                  'pool_n':len(choices),'target_n':len(slots),'target_genes':reg.gene.iloc[obs[slots]].tolist()})
        if len(slots)==1:bank[:,slots[0]]=rng.choice(choices,B,replace=True)
        else:
            for j in range(B):bank[j,slots]=rng.choice(choices,len(slots),replace=False)
    if not np.all(np.searchsorted(cuts,feature[bank],side='left')==want):raise AssertionError('Matching failed')
    return bank,details

def null_report(kind,dist,obs):
    group=kind=='N5'
    metrics=list(METRICS)+(DELETE_METRICS if group else [])
    families=['M2','M3','delta']+(['drop_abs_delta'] if group else [])
    metrics+=[key+'_'+cp for key in families for cp in CP]
    prim=DEL_PRIMARY if group else PRIMARY
    results=[]
    for key in metrics:
        cp=next((s for s in CP if key.endswith('_'+s)),'')
        fam=key[:-(len(cp)+1)] if cp else 'Primary' if key in prim else 'Descriptive'
        d=empirical(dist[key],obs[key])
        results.append(dict(null=kind,design=NAMES[kind],metric=key,family=fam,checkpoint=cp,
            primary=key in prim,**d))
    out=pd.DataFrame(results);out['q_within_family']=np.nan
    for k in ['Primary']+families:
        mask=out.family==k
        out.loc[mask,'q_within_family']=bh(out.loc[mask,'empirical_p_two_sided'])
    out['event_frequency']=np.where(out.metric.str.endswith('_all_pos_to_neg'),out.null_mean,np.nan)
    return out
def frame_reference(tc,genes):
    idx=get_codes(tc,genes)
    rank=midranks(tc,idx).T
    raw=rank.mean(1)
    mu=raw.mean();sd=raw.std(ddof=1)
    if not (np.isfinite(sd) and sd>0.):raise ValueError('No variation in signature score')
    return rank[tc['matched']],(raw[tc['matched']]-mu)/sd,mu,sd
