"""Five-step signature audit. All outputs are aggregated across tumors."""
import time
import numpy as np
import pandas as pd
from importlib import import_module

_audit_reference = import_module("04_audit_reference")
STUDIES = _audit_reference.STUDIES
LINES = _audit_reference.LINES
NULLS = _audit_reference.NULLS
B = _audit_reference.B
need = _audit_reference.need
_audit_engine = import_module("03_audit_engine")
CP = _audit_engine.CP
PRIMARY = _audit_engine.PRIMARY
calc_batch = _audit_engine.calc_batch
get_codes = _audit_engine.get_codes
frame_reference = _audit_engine.frame_reference
matrices = _audit_engine.matrices
draw_sets = _audit_engine.draw_sets
null_report = _audit_engine.null_report
bh = _audit_engine.bh
_audit_decomposition = import_module("06_audit_decomposition")
decompose = _audit_decomposition.decompose
summaries = _audit_decomposition.summaries
_audit_inference = import_module("05_audit_inference")
proxies = _audit_inference.proxies
checkpoints = _audit_inference.checkpoints
def lineage(reg,genes):
    sub=reg.set_index('gene').loc[genes]
    group=(sub.GSE149614_L>1)&(sub.GSE149614_positive>=8)
    rows=[];features=[]
    for ds,n in STUDIES.items():
        l=sub[ds+'_L']
        features.append(dict(study=ds,n_donors=n,n_genes=len(genes),LBI_mean=l.mean(),
            LBI_pos_frac=(l>1).mean(),median_bias=l.median(),n_above_one=int((l>1).sum()),
            zero_count_genes=int((sub[ds+'_n_counts']==0).sum())))
        t=sub[[c for c in sub if c.startswith(ds+'_')]].rename(columns=lambda x:x[len(ds)+1:]).copy()
        t.insert(0,'group',np.where(group,'A','B'))
        t.insert(0,'study',ds)
        rows.append(t.reset_index())
    m=pd.concat(rows,ignore_index=True)
    need(len(m)==2*len(genes) and m[[c for c in LINES]].notna().all().all(),'Incomplete lineage inputs')
    return m,pd.DataFrame(features),np.where(group,'A','B')
def subset_check(tc,genes,groups,observed):
    """Direction after the prespecified GSE149614 filter, separately calibrated."""
    remain=[g for g,k in zip(genes,groups) if k=='B']
    reason='evaluated'
    s=None
    if not remain:reason='no_retained_genes'
    elif len(remain)==len(genes):reason='no_gene_removed'
    else:
        try:s=calc_batch(tc,get_codes(tc,remain)[None,:]).iloc[0]
        except ValueError as e:reason='non_estimable: '+str(e)
    out=[]
    for cp in CP:
        a=observed['M2_'+cp];b=s['M2_'+cp] if s is not None else np.nan
        out.append(dict(checkpoint=cp,filter_status=reason,n_retained=len(remain),n_removed=len(genes)-len(remain),
               original_M2=a,retained_M2=b,sign_reversal=bool(a*b<0) if s is not None else None,
               positive_to_negative=bool(a>0 and b<0) if s is not None else None))
    return pd.DataFrame(out)
def controls(data,genes,observed):
    tc=data['tc'];reg=data['reg']
    same=set(genes)==set(data['info']['targets'])
    indices=get_codes(tc,sorted(genes))
    info={};matched=[];benchmark=[];draw_summaries=[]
    for i,kind in enumerate(NULLS,1):
        cache=data['null'].loc[data['null']['null']==kind]
        desc=null_report(kind,cache,observed)
        ref=desc[desc.primary][['null','design','metric','observed','null_median','Q1','Q3','percentile']].copy()
        ref.insert(0,'scope','identical_27' if same else 'context_only')
        benchmark.append(ref)
        if same:
            r=desc;record=dict(data['matching'][kind])
            draw_data=cache[PRIMARY].copy()
            record['source']='precomputed_identical_27'
        else:
            available=reg['pool4' if kind=='N4' else 'pool123'].to_numpy(bool).copy()
            available[indices]=False
            need(available.sum()>=len(indices),'Insufficient independent control pool for '+kind)
            ids,record=draw_sets(reg,indices,kind,B,111103+i)
            need(not np.isin(ids,indices).any(),'Target leakage in null bank')
            chunk=max(1,min(160,4000000//(349*len(indices))))
            draw_data=calc_batch(tc,ids,chunk=chunk)
            r=null_report(kind,draw_data,observed)
            record['source']='new_size_matched'
            record['max_VIF']=float(draw_data.M3_max_VIF.max())
            record['draws_VIF_ge5']=int((draw_data.M3_max_VIF>=5).sum())
            record['unique_rosters']=int(len(np.unique(np.sort(ids,axis=1),axis=0)))
        p=draw_data[PRIMARY].copy()
        p.insert(0,'draw',np.arange(1,B+1));p.insert(0,'null',kind);draw_summaries.append(p)
        info[kind]=record
        r.insert(0,'source',record['source']);r.insert(1,'panel_size',len(genes))
        matched.append(r)
    full=pd.concat(matched,ignore_index=True)
    full['q_across_12_primary']=np.nan
    full.loc[full.primary,'q_across_12_primary']=bh(full.loc[full.primary,'empirical_p_two_sided'])
    return full,pd.concat(benchmark,ignore_index=True),info,pd.concat(draw_summaries,ignore_index=True)
def rate(pr,w,null,filtered):
    proxy=bool(((pr.rho.abs()>=.30)&(pr.q_BH<.05)).any())
    n=int((w.delta_q_BH<.05).sum())
    n1=bool((null[(null['null']=='N1')&null.primary].empirical_p_two_sided<.05).any())
    hits=int(proxy)+int(n>=4)+int(n1)
    label='high_composition_sensitivity' if hits==3 else 'partial_signal' if hits else 'not_triggered'
    n4=bool((null[(null['null']=='N4')&null.primary].empirical_p_two_sided<.05).any())
    return dict(rating=label,proxy_trigger=proxy,delta_trigger=n>=4,N1_trigger=n1,criteria_met=hits,
        N4_nominal_any=n4,n_delta_q_below_05=n,n_M2_M3_reversals=int(w.sign_reversal.sum()),
        n_both_q_reversals=int(w.both_significant_reversal.sum()),filter_status=filtered.filter_status.iloc[0],
        n_filter_M2_reversals=int(filtered.sign_reversal.sum()) if filtered.sign_reversal.notna().all() else None,
        n_filter_positive_to_negative=int(filtered.positive_to_negative.sum()) if filtered.positive_to_negative.notna().all() else None)
def run(data,genes):
    timings={};t=time.perf_counter()
    tc=data['tc'];reg=data['reg']
    sc,prior,groups=lineage(reg,genes)
    timings['1_lineage_seconds']=time.perf_counter()-t;t=time.perf_counter()
    ranks,score,mu,sd=frame_reference(tc,genes)
    obs=calc_batch(tc,get_codes(tc,genes)[None,:]).iloc[0]
    pr=proxies(score,tc)
    np.testing.assert_allclose(pr.rho,[obs.rho_DNA,obs.rho_leuk],atol=1e-10,rtol=0)
    timings['2_proxy_seconds']=time.perf_counter()-t;t=time.perf_counter()
    w,diagnostics=checkpoints(score,tc)
    for key in ['M2','M3','delta']:
        np.testing.assert_allclose(w[key],[obs[key+'_'+k] for k in CP],atol=1e-10,rtol=0)
    filtered=subset_check(tc,genes,groups,obs)
    timings['3_regression_seconds']=time.perf_counter()-t;t=time.perf_counter()
    terms,identity,parts,betas=decompose(ranks,score,sd,tc['outcomes'],matrices(tc),genes,CP,groups)
    for key in betas:np.testing.assert_allclose(w[key],betas[key],atol=1e-10,rtol=0)
    need(len(identity)==18 and identity.passed.all() and identity.abs_error.max()<1.e-10,'FWL check failed')
    fwl=summaries(parts,betas,groups,CP)
    timings['4_fwl_seconds']=time.perf_counter()-t;t=time.perf_counter()
    null,ref,info,draws=controls(data,genes,obs)
    flags=rate(pr,w,null,filtered)
    timings['5_control_seconds']=time.perf_counter()-t
    summary=dict(n_genes=len(genes),n_A=int((groups=='A').sum()),n_B=int((groups=='B').sum()),
           calibration=349,matched=310,background=512,bootstrap=B,mean_349=mu,sd_349=sd,
           rho_DNA=obs.rho_DNA,rho_leuk=obs.rho_leuk,median_M2=obs.median_M2,median_M3=obs.median_M3,
           median_delta=obs.median_delta,median_abs_delta=obs.median_abs_delta,
           FWL_max_abs_error=identity.abs_error.max(),max_VIF=diagnostics.VIF.max(),
           diagnostic_flag=bool(diagnostics.flag.any()),null_source=info['N1']['source'],
           N4_merged_boundaries=len(info['N4'].get('merges',[])),**flags)
    for _,row in prior.iterrows():
        for k in ['LBI_mean','LBI_pos_frac']:summary[row.study+'_'+k]=row[k]
    for _,row in null[null.primary].iterrows():summary[row['null']+'_'+row.metric+'_p']=row.empirical_p_two_sided
    tables=dict(summary=pd.DataFrame([summary]),single_cell=sc,lineage_features=prior,proxy_associations=pr,
                checkpoint_models=w,collinearity=diagnostics,filter_direction=filtered,
                fwl_gene_contributions=terms,fwl_additivity=identity,fwl_group_net=fwl,
                null_controls=null,reference27_context=ref,null_draws=draws)
    return tables,info,timings
