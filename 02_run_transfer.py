"""Primary six-cohort Rank analysis with external, pre-matched numerical inputs.

The study's input and output adapters are replaced by a portable interface.
Original point-estimate, bootstrap, HC3, FWL and test-family functions are retained.
There is no data download. Use only verified, authorised, ordered cohort inputs.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests
from threadpoolctl import threadpool_limits
from importlib import import_module

EN = import_module("03_audit_engine")
IN = import_module("05_audit_inference")
FW = import_module("06_audit_decomposition")
RF = import_module("04_audit_reference")

HERE = Path(__file__).resolve().parent
CONFIG = HERE
CONFIG_SHA256 = {
    "frozen_panels.json": "da5fb52726e1ee91f0677708972df86e2c40432dcfebbafe886d35874ba74df6",
    "gene_registry.csv": "ae5b7e2469af62b0637b0e4ae5a592910f9b46326606535290b4fdc4ba98a494"
}
for _name, _expected in CONFIG_SHA256.items():
    if hashlib.sha256((CONFIG / _name).read_bytes().replace(b"\r\n", b"\n")).hexdigest() != _expected:
        raise ValueError("Unexpected frozen configuration: " + _name)

params = json.loads((CONFIG / "frozen_panels.json").read_text(encoding="utf8"))
CANCERS = params["cohorts"]
NEW = CANCERS[1:]
CP = EN.CP
B = params["bootstrap"]
seed = params["shared_seed"]
ckcols = ["signed_delta_beta", "absolute_delta_beta"]
G = {k.replace("_B", ""): row["genes"] for k, row in params["panels"].items()}
PANELS = list(G)
FULL = G["Full27"]
GROUP = np.array([params["groups"][g] for g in FULL])
LABELS = {"A": "HCC-derived myeloid-enriched subset", "B": "HCC-derived retained subset"}
FIELDS = pd.read_csv(CONFIG / "gene_registry.csv", encoding="utf-8-sig").gene_name.tolist()
SUBSET = FIELDS[512:-6]
assert seed == 107011 and B == 1000 and len(FIELDS) == 564
assert FIELDS[:512] == params["background"] and FIELDS[-6:] == CP == params["endpoints"]


def scoring(tc, panel):
    genes = G[panel]
    ix = tc["matched"]
    ranks = EN.midranks(tc, EN.get_codes(tc, genes)).T
    raw = ranks.mean(1)
    mu, sd = raw[ix].mean(), raw[ix].std(ddof=1)
    if not sd > 0 or not np.isfinite(raw).all():
        raise ValueError("Non-estimable signature")
    return dict(panel=panel, algorithm="Rank", score=panel if panel == "Full27" else panel+"_B",
                n_genes=len(genes), scale="matched", n_cal=len(ix), mu=mu, sd=sd,
                x=(raw[ix]-mu)/sd, raw=raw, ranks=ranks[ix])


# Functions from common_v6.py, retained verbatim.
def check(x,y,tol=1e-10):
    x,y=np.asarray(x,float),np.asarray(y,float)
    assert x.shape==y.shape,(x.shape,y.shape)
    np.testing.assert_allclose(x,y,atol=tol,rtol=0,equal_nan=False)
    return float(np.max(np.abs(x-y)))

def bh(values):
    x=np.asarray(values,float)
    y=EN.bh(x)
    check(y,multipletests(x,method='fdr_bh')[1],1e-12)
    return y

# Functions from audit_core.py, retained verbatim.
def mid_code(X):
    # Preserve every tied zero and every observed tie. Match the V5 integer representation.
    bg=np.sort(X[:,:512],axis=1)
    if not np.isfinite(X).all() or X.min()<0 or X.shape[1]!=len(FIELDS):raise ValueError('Invalid expression')
    coded=np.empty((len(SUBSET),len(X)),dtype=np.uint16)
    for j,b in enumerate(bg):
        y=X[j,512:-6]
        coded[:,j]=np.searchsorted(b,y,side='left')+np.searchsorted(b,y,side='right')
    return coded

def cohort(d,scope='primary'):
    mask=np.arange(len(d['matched']))
    cl=d['clinical']
    keep_sex=bool(d['sex_in_model'])
    if scope=='female':
        mask=np.flatnonzero(cl[:,1]==0)
        keep_sex=False
    elif scope=='include_sex':keep_sex=True
    elif scope in ('single','unique_xena'):mask=np.flatnonzero(d[scope])
    elif scope!='primary':raise ValueError(scope)
    idx=d['matched'][mask]
    v=cl[mask]
    return dict(genes=np.array(SUBSET),codes=mid_code(d['tpm']),matched=idx,
        clinical=v if keep_sex else v[:,[0,2]],sex=keep_sex,proxy=d['proxy'][mask],
        outcomes=EN.standard(d['log'][idx,-6:]),log=d['log'],scope=scope)

def make_x(x,z):return np.column_stack([z[:,0],x,z[:,1:]])

def designs(tc):return EN.matrices(tc)

def ds_rank(tc,sc):
    n=len(sc['x'])
    data=dict(tc)
    data['codes']=tc['codes'][:,tc['matched']]
    data['matched']=np.arange(n)
    obs=EN.calc_batch(data,EN.get_codes(data,G[sc['panel']])[None,:]).iloc[0]
    return obs

# Functions from rank_main.py, retained verbatim.
def paired(col,values):
    r=IN.paired(values,seed)
    return {col+'_'+k:v for k,v in r.items() if k!='seed'}

def ci(arr):return np.nanquantile(arr,[.025,.975],axis=0)

def named_ci(name,arr):
    lo,hi=ci(arr)
    return {name+'_L95':lo,name+'_U95':hi}

def fit_one(tc,x,ids,needboot=True):
    Y=tc['outcomes']
    ret={};bts={};diag=[]
    for k,z in designs(tc).items():
        X=make_x(x,z)
        ret[k]=IN.hc3(X,Y)
        mat=EN.standard(X[:,1:])
        s=np.linalg.svd(mat,compute_uv=False)
        vif=np.diag(np.linalg.inv(np.corrcoef(mat.T)))
        names=['score','age10']+(['male']if tc['sex']else[])+['stage_advanced']+(['absolute_purity','methyl_leuk']if k=='M3'else [])
        assert len(vif)==len(names)
        for term,v1 in zip(names,vif):
            diag.append(dict(model=k,term=term,VIF=v1,condition_index=s[0]/s[-1],flag_VIF_ge_5=bool(v1>=5),condition_gt30=bool(s[0]/s[-1]>30)))
        ret[k]['max_VIF']=np.repeat(vif.max(),len(CP))
        if needboot:bts[k]=IN.boot_slopes(X,Y,ids)
    return ret,bts,diag

def endpoints(c,tc,sc,ids):
    x=sc['x'];panel=sc['panel'];n=len(x)
    info=dict(cancer=c,panel=panel,algorithm='Rank',score=sc['score'],n=n,n_genes=sc['n_genes'],sex_in_model=tc['sex'],scale='matched',mu=sc['mu'],sd=sc['sd'],bootstrap=B,seed=seed)
    obs=ds_rank(tc,sc)
    check([obs.mean_349,obs.sd_349],[sc['mu'],sc['sd']])
    pr=IN.proxies(x,tc)
    check(pr.rho,[obs.rho_DNA,obs.rho_leuk])
    check(pr.q_BH,bh(pr.p))
    for j,name in enumerate(pr.proxy):
        ss=IN.boot_rho(x,tc['proxy'][:,j],seed)
        pr.loc[j,'shared_L95'],pr.loc[j,'shared_U95']=ci(ss)
    pr=pr.rename(columns={'seed':'v5_seed','q_BH':'q_BH2'}).assign(cancer=c,panel=panel,algorithm='Rank',score=sc['score'],shared_seed=seed,bh_n=2,bh_method='BH',family_id=f'{c}.{panel}.Rank.proxy')
    fit,bt,dg=fit_one(tc,x,ids)
    s2=fit['M2']['beta'];s3=fit['M3']['beta']
    signed=s3-s2;absolute=np.abs(s3)-np.abs(s2)
    change={'signed_delta_beta':bt['M3']-bt['M2'],'absolute_delta_beta':np.abs(bt['M3'])-np.abs(bt['M2'])}
    rows=[]
    for j,cp in enumerate(CP):
        r=dict(**info,checkpoint=cp,sign_reversal=bool(s2[j]*s3[j]<0),absolute_attenuation=bool(absolute[j]<0),signed_decrease=bool(signed[j]<0))
        for k in ('M2','M3'):
            for q,v1 in fit[k].items():
                if q=='q_BH':continue
                r[k+'_'+q]=v1[j]
        for k,dval in zip(ckcols,[signed,absolute]):
            r[k]=dval[j]
            r.update(paired(k,change[k][:,j]))
        rows.append(r)
    out=pd.DataFrame(rows)
    for col in ['M2','M3']+ckcols:
        out[col+'_q_BH6']=bh(out[col+'_p'])
    out['BH6_family']=c+'.'+panel+'.Rank.<metric>'
    out['BH6_n']=6;out['method']='BH'
    out['VIF_max']=np.maximum(out.M2_max_VIF,out.M3_max_VIF)
    out['flag_VIF_ge_5']=out.VIF_max.ge(5)
    for k,arr in [('M2',s2),('M3',s3),('delta',signed)]:
        check([obs[k+'_'+cp]for cp in CP],arr)
    md=dict(info)
    for rec in pr.itertuples():
        key1='DNA'if rec.proxy=='absolute_purity' else 'leuk'
        for metric in ('rho','L95','U95','p','q_BH2','shared_L95','shared_U95'):
            md[key1+'_'+metric]=getattr(rec,metric)
    for k,arr,target in [('M2',s2,bt['M2']),('M3',s3,bt['M3'])]+[(k,x1,change[k])for k,x1 in zip(ckcols,[signed,absolute])]:
        md['median_'+k]=float(np.median(arr))
        md.update(named_ci('median_'+k,np.median(target,axis=1)))
        md[k+'_significant_BH6']=int((out[k+'_q_BH6']<.05).sum())
    md.update(n_signed_negative=int(sum(signed<0)),n_strength_weaker=int(sum(absolute<0)),n_sign_reversal=int(sum(s2*s3<0)),
         n_signed_negative_sig=int(sum((signed<0)&(out.signed_delta_beta_q_BH6<.05))),
         n_strength_weaker_sig=int(sum((absolute<0)&(out.absolute_delta_beta_q_BH6<.05))),
         n_strength_stronger_sig=int(sum((absolute>0)&(out.absolute_delta_beta_q_BH6<.05))),
         max_VIF=float(out.VIF_max.max()),flag_VIF_ge_5=bool(out.flag_VIF_ge_5.any()))
    return out,pr,pd.DataFrame(dg).assign(cancer=c,panel=panel,algorithm='Rank'),md,bt

def grouped(tc,sc,c,bt,ids):
    R=sc['ranks'];Y=tc['outcomes'];x=sc['x'];sd=sc['sd'];Z=designs(tc)
    gene,proof,parts,betas=FW.decompose(R,x,sd,Y,Z,FULL,CP,GROUP)
    assert len(proof)==18 and proof.passed.all() and proof.abs_error.max()<1e-10
    true=FW.summaries(parts,betas,GROUP,CP)
    boot=FW.paired_fwl_boot(R,x,sd,Y,Z,B,seed)
    assert np.array_equal(ids,IN.draw(len(x),seed))
    maxboot=max(check(boot[k].sum(1),arr)for k,arr in [('M2',bt['M2']),('M3',bt['M3']),('delta',bt['M3']-bt['M2'])])
    def canc(a,b):
        den=np.abs(a)+np.abs(b)
        return np.where(den>0,1.-np.abs(a+b)/np.where(den==0,1,den),np.nan)
    rr=[];cache={};endpoints={}
    for k in ['M2','M3','delta']:
        arr=parts[k];bm=boot[k]
        a=arr[GROUP=='A'].sum(0);b=arr[GROUP=='B'].sum(0)
        ca=canc(a,b);pa=bm[:,GROUP=='A'].sum(1);pb=bm[:,GROUP=='B'].sum(1)
        bc=canc(pa,pb);base=np.abs(pa)+np.abs(pb)
        cache[k]=[a,b,ca,pa,pb,bc]
        check(betas[k],a+b)
        for j,cp in enumerate(CP):
            g=true[(true.model==k)&(true.checkpoint==cp)]
            check([a[j],b[j],ca[j]],[g[g.group=='A'].net.iloc[0],g[g.group=='B'].net.iloc[0],g.between_group_cancellation.iloc[0]])
            gross=abs(a[j])+abs(b[j])
            lo,hi=ci(bc[:,j])
            row=dict(cancer=c,n=len(x),panel='Full27',algorithm='Rank',model=k,checkpoint=cp,
                beta=betas[k][j],**named_ci('beta',pa[:,j]+pb[:,j]),
                A_net=a[j],**named_ci('A_net',pa[:,j]),B_net=b[j],**named_ci('B_net',pb[:,j]),
                A_positive_B_negative=bool(a[j]>0 and b[j]<0),A_negative_B_positive=bool(a[j]<0 and b[j]>0),
                opposite=bool(a[j]*b[j]<0),cancellation=ca[j],cancellation_L95=lo,cancellation_U95=hi,
                gross=gross,n_zero_boot=int((base[:,j]==0).sum()),frac_small_boot=np.mean(base[:,j]<.02),
                small_denominator=bool(gross<.02 or np.mean(base[:,j]<.02)>=.05),wide_interval=bool(hi-lo>=.8),
                bootstrap_sign_opposition_fraction=np.mean(pa[:,j]*pb[:,j]<0),
                A_definition=LABELS['A'],B_definition=LABELS['B'],scale='matched',bootstrap=B,seed=seed)
            rr.append(row)
            dest=endpoints.setdefault(cp,{})
            for field in ['A_net','A_net_L95','A_net_U95','B_net','B_net_L95','B_net_U95','opposite','A_positive_B_negative','cancellation','cancellation_L95','cancellation_U95','small_denominator','wide_interval']:
                dest[k+'_'+field]=row[field]
        bounds=ci(bm)
        key_name='c_'+k if k!='delta'else'delta_c'
        for col,val in zip(['L95','U95'],bounds):gene[key_name+'_'+col]=val.ravel()
    stats=dict(cancer=c,n=len(x),scale='matched',N_assertions=len(proof),max_abs_error=proof.abs_error.max(),max_bootstrap_error=maxboot)
    for k in ['M2','M3','delta']:
        a,b,ca,pa,pb,bc=cache[k]
        for label,arr0,arr1 in [('sum_A',a,pa),('sum_B',b,pb),('sum_beta',a+b,pa+pb),('median_cancellation',ca,bc)]:
            func=np.median if label.startswith('median')else np.sum
            stats[k+'_'+label]=func(arr0)
            stats.update(named_ci(k+'_'+label,func(arr1,axis=1)))
        stats[k+'_n_opposite']=int(sum(a*b<0))
        stats[k+'_n_Apos_Bneg']=int(sum((a>0)&(b<0)))
        stats[k+'_n_Aneg_Bpos']=int(sum((a<0)&(b>0)))
    stats['median_paired_cancellation_change']=np.median(cache['M3'][2]-cache['M2'][2])
    stats.update(named_ci('median_paired_cancellation_change',np.median(cache['M3'][5]-cache['M2'][5],axis=1)))
    gene=gene.rename(columns={'sigma_349':'score_sd_matched'}).assign(cancer=c,panel='Full27',scale='matched')
    gene=gene.merge(pd.DataFrame.from_dict(endpoints,orient='index').rename_axis('checkpoint').reset_index(),on='checkpoint',validate='many_to_one')
    gene['subset_definition']=gene.group.map(LABELS)
    gene=gene[['cancer']+[n for n in gene if n!='cancer']]
    proof=proof.rename(columns={'sigma_349':'score_sd_matched'}).assign(cancer=c,panel='Full27',scale='matched',bootstrap_max_abs_error=maxboot)
    return gene,proof,pd.DataFrame(rr),stats

def multiplicity(allruns):
    assoc=[];family=[]
    for field in ['M2','M3']+ckcols:
        def add(ident,idx,col):
            t=allruns.loc[idx,['cancer','panel','algorithm','checkpoint',field+'_p']].copy()
            assert len(t)>0
            p=t[field+'_p'].to_numpy()
            q=bh(p)
            if col=='BH6':check(q,allruns.loc[idx,field+'_q_BH6'])
            else:allruns.loc[idx,field+'_q_'+col]=q
            t=t.rename(columns={field+'_p':'p'})
            ident=ident+'.'+field
            t=t.assign(metric=field,family_id=ident,n_tests=len(q),adjustment='BH',q=q,rejected=q<.05)
            assoc.append(t)
            family.append(dict(family_id=ident,metric=field,n_tests=len(q),adjustment='BH',min_p=p.min(),min_q=q.min(),n_q_below_05=int((q<.05).sum()),max_bh_difference=max(abs(q-multipletests(p,method='fdr_bh')[1]))))
        new=allruns.cancer.isin(NEW)
        for panel in PANELS:
            p=allruns.panel.eq(panel)
            for c in CANCERS:add(c+'.'+panel+'.Rank',p&allruns.cancer.eq(c),'BH6')
            add('new5.'+panel+'.Rank',new&p,'BH30')
        add('new5.external4.Rank',new&allruns.panel.ne('Full27'),'BH120')
        add('new5.all5.Rank',new,'BH150')
    return allruns,pd.concat(assoc,ignore_index=True),pd.DataFrame(family)


def load_inputs(folder, cancer):
    keys = ["tpm", "log", "matched", "clinical", "proxy", "sex_in_model"]
    path = folder / (cancer + ".npz")
    with np.load(path, allow_pickle=False) as file:
        data = {k: file[k] for k in keys}
        if "gene_order" not in file or file["gene_order"].tolist() != FIELDS:
            raise ValueError("Expected the frozen gene_order field in the local cohort file")
    ix, expr = data["matched"], data["tpm"]
    expected = dict(LIHC=310, LUAD=444, LUSC=432, BRCA=966, COAD=364, KIRC=322)[cancer]
    assert expr.ndim == 2 and expr.shape[1] == len(FIELDS) and expr.shape == data["log"].shape
    assert data["clinical"].shape == (expected, 3) and data["proxy"].shape == (expected, 2)
    assert ix.dtype.kind in "iu" and ix.shape == (expected,) and len(np.unique(ix)) == expected
    assert ix.min() >= 0 and ix.max() < len(expr)
    assert all(np.isfinite(data[k]).all() for k in keys)
    assert np.isin(data["clinical"][:, 1:], [0, 1]).all()
    assert bool(data["sex_in_model"]) == (cancer != "BRCA")
    assert ((data["proxy"] >= 0) & (data["proxy"] <= 1)).all()
    np.testing.assert_allclose(np.log2(1 + expr), data["log"], atol=2e-6, rtol=0)
    return data


def main():
    if not __debug__:
        raise SystemExit("Use Python without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True, help="Folder containing the six locally prepared cohort files")
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    if args.outdir.exists():
        raise FileExistsError("Choose a new output folder")
    pairs, proxy, summary, terms, groups = [], [], [], [], []
    for cancer in CANCERS:
        tc = cohort(load_inputs(args.inputs, cancer))
        ids = IN.draw(len(tc["matched"]), seed)
        for panel in PANELS:
            score = scoring(tc, panel)
            out, cor, _, med, bootstrap = endpoints(cancer, tc, score, ids)
            if panel == "Full27":
                gene, _, block, _ = grouped(tc, score, cancer, bootstrap, ids)
                terms.append(gene)
                groups.append(block)
            pairs.append(out)
            proxy.append(cor)
            summary.append(med)
        print("Completed", cancer, flush=True)
    joint, tests, _ = multiplicity(pd.concat(pairs, ignore_index=True))
    tables = dict(checkpoint_audit=joint, BH_tests=tests, rank_summary=pd.DataFrame(summary),
                  proxy_associations=pd.concat(proxy, ignore_index=True),
                  fwl_decomposition=pd.concat(terms, ignore_index=True),
                  fwl_groups=pd.concat(groups, ignore_index=True))
    assert len(joint) == 180 and len(tests) == 2400
    args.outdir.mkdir(parents=True)
    for name, data in tables.items():
        data.to_csv(args.outdir / (name + ".csv"), index=False)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
