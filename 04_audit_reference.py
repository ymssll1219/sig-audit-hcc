"""Verify the analysis-data schema and read one HCC reference directory."""
from pathlib import Path
import os
import hashlib
import json
import re
import numpy as np
import pandas as pd
from importlib import import_module

_audit_engine = import_module("03_audit_engine")
CP = _audit_engine.CP
METRICS = _audit_engine.METRICS
matrices = _audit_engine.matrices
STUDIES = {'GSE149614':10, 'GSE189903':4}
LINES = ['Malignant','Myeloid','T_NK','Endothelial','Fibroblast','B']
NULLS = ['N1','N2','N3','N4']
B = 1000
REF_FILES = ('tcga_local.npz','features.parquet','null27.parquet','matching.json')
FIELDS = ['gene','gene_type','median_log','sd_log','rank_sd','is_bg','is_target','is_endpoint','pool123','pool4']
for ds in STUDIES:
    FIELDS.extend([ds+'_'+k for k in ['L','positive','n_donors','dominant','top_gap','n_counts']])
    FIELDS.extend([ds+'_'+line+t for line in LINES for t in ('','_n','_bias')])
NULCOLS = ['null','run_id']+METRICS+[m+'_'+g for m in ['M2','M3','delta'] for g in CP]
def need(ok,why):
    if not ok: raise ValueError(why)
def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1048576),b''):h.update(block)
    return h.hexdigest()
def read_json(p):
    return json.loads(Path(p).read_text('utf-8-sig'))
def write_json(p,doc):
    def encode(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    Path(p).write_text(json.dumps(doc,ensure_ascii=False,indent=2,allow_nan=False,default=encode)+'\n',encoding='utf8',newline='\n')
def find_reference(requested=None, gene_path=None):
    explicit = requested or os.environ.get('SIG_AUDIT_REFERENCE')
    root = Path(explicit).expanduser().resolve() if explicit else Path(__file__).resolve().parent
    need((root / 'reference.json').is_file(), 'Expected reference.json in the reference directory')
    return root

def load_tcga(file):
    with np.load(file,allow_pickle=False) as h:
        need(set(h.files)=={'genes','codes','matched','clinical','proxy','outcomes'},'Unexpected TCGA fields')
        return {k:h[k] for k in h.files}
def validate(tc,r,targets):
    need(list(r.columns)==FIELDS and r.index.equals(pd.RangeIndex(len(r))),'Invalid registry fields or index')
    need(r.gene.notna().all() and r.gene.str.fullmatch(r'[A-Za-z0-9_.-]+').all() and r.gene.str.upper().is_unique,'Ambiguous registry symbols')
    need(np.array_equal(tc['genes'],r.gene.to_numpy()),'Mismatched TCGA/SC gene order')
    need(set(targets)==set(r.gene[r.is_target]) and len(set(targets))==len(targets)==27,'Target roster mismatch')
    need(set(r.gene[r.is_endpoint])==set(CP) and r.is_bg.sum()==512,'Incorrect endpoint or background membership')
    need((r[['is_target','is_bg','is_endpoint']].sum(axis=1)<=1).all(),'Targets, endpoints and fixed background must be disjoint')
    c=tc['codes'];ix=tc['matched']
    need(c.shape==(len(r),349) and c.dtype.kind=='u' and c.max()<=1024,'Expected integer midranks in [0,1024] across 349 tumors')
    need(ix.dtype.kind in 'iu' and ix.shape==(310,) and len(set(ix))==310 and ix.min()>=0 and ix.max()<349,'Invalid matched index array')
    for field,width in [('clinical',3),('proxy',2),('outcomes',6)]:
        a=tc[field];need(a.shape==(310,width) and np.isfinite(a).all(),f'Invalid {field}')
    need(np.isin(tc['clinical'][:,1:],[0,1]).all(),'Expected binary sex and advanced stage')
    need(np.allclose(tc['outcomes'].mean(0),0,atol=1e-10) and np.allclose(tc['outcomes'].std(0,ddof=1),1,atol=1e-10,rtol=0),'Outcomes must be z-scored on 310 tumors')
    for mat in matrices(tc).values():need(np.linalg.matrix_rank(mat)==mat.shape[1],'Singular nuisance design')
    need(np.isfinite(r[['median_log','sd_log','rank_sd']]).all().all(),'Incomplete TCGA matching features')
    p=(r.gene_type=='protein_coding')&(r.sd_log>0)&(r.rank_sd>0)&~(r.is_target|r.is_bg|r.is_endpoint)
    need(np.array_equal(p,r.pool123) and np.array_equal(p&r.GSE149614_L.notna(),r.pool4),'Invalid null pool mask')
    for ds,n in STUDIES.items():
        valid=r[ds+'_L'].notna()
        need((r.loc[valid,ds+'_n_donors']==n).all(),'Invalid donor-pair coverage')
        need(np.isfinite(r.loc[valid,[ds+'_'+l for l in LINES]].to_numpy()).all(),'Invalid six-lineage medians')
        need(r.loc[valid,ds+'_positive'].between(0,n).all(),'Invalid paired direction counts')
        need(np.allclose(r.loc[valid,ds+'_Myeloid_bias'],r.loc[valid,ds+'_L'],rtol=0,atol=1e-12),'Unpaired lineage contrast')
    need(r.loc[r.is_target,'GSE149614_L'].notna().all(),'Incomplete target coverage for Null 4')
def load_reference(path):
    root=Path(path);info=read_json(root/'reference.json')
    need(info['schema']=='hcc-rank-1' and info['endpoints']==CP and info['studies']==STUDIES,'Unsupported or reordered reference')
    for name in REF_FILES:
        need(sha(root/name)==info['sha256'][name],'Reference checksum mismatch for '+name)
    tc=load_tcga(root/'tcga_local.npz')
    r=pd.read_parquet(root/'features.parquet')
    validate(tc,r,info['targets'])
    null=pd.read_parquet(root/'null27.parquet')
    need(list(null.columns)==NULCOLS and len(null)==4*B and not null.duplicated(['null','run_id']).any(),'Incomplete null bank')
    need(np.isfinite(null[METRICS].to_numpy()).all(),'Invalid null statistics')
    match=read_json(root/'matching.json')
    for name in NULLS:
        need((null['null']==name).sum()==B and match[name]['target_n']==27 and match[name]['draws']==B,'Mismatched null size')
    return dict(tc=tc,reg=r,info=info,null=null,matching=match,ref_hash=sha(root/'reference.json'))
def parse_genes(path,reg):
    """One gene per line, case-insensitive, single explicit alias. No silent removals."""
    genes=[];mapping=[]
    canonical={g.upper():g for g in reg.gene}
    for i,text in enumerate(Path(path).read_text('utf-8-sig').splitlines(),1):
        s=text.strip()
        if not s or s.startswith('#'):continue
        if not genes and not mapping and s.casefold() in {'gene','symbol','gene_symbol'}:
            mapping.append({'line':i,'input':s,'gene':None,'rule':'header'});continue
        need(re.fullmatch(r'[A-Za-z0-9_.-]+',s),f'Expected one unweighted gene symbol on line {i}')
        key='CARS1' if s.upper()=='CARS' else s.upper()
        need(key in canonical,f'Unknown or non-unique gene symbol on line {i}: {s}')
        gene=canonical[key]
        need(gene not in genes,f'Duplicate after mapping: {gene}')
        genes.append(gene)
        mapping.append({'line':i,'input':s,'gene':gene,'rule':'CARS_to_CARS1' if s.upper()=='CARS' else 'exact' if s==gene else 'case'})
    need(genes,'No genes supplied')
    sub=reg.set_index('gene').loc[genes]
    for label,col in [('checkpoint','is_endpoint'),('fixed 512 background','is_bg')]:
        bad=sub.index[sub[col]].tolist()
        need(not bad,'Overlap with '+label+': '+', '.join(bad))
    bad=sub.index[(sub.gene_type!='protein_coding')|(sub.rank_sd<=0)|(sub.sd_log<=0)].tolist()
    need(not bad,'Non-coding or invariant target: '+', '.join(bad))
    for ds in STUDIES:
        bad=sub.index[sub[ds+'_L'].isna()].tolist()
        need(not bad,'Missing paired coverage in '+ds+': '+', '.join(bad))
    return genes,pd.DataFrame(mapping)
