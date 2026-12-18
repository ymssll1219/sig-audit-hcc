"""Human-readable report and a compact vector diagnostic. No case rows are emitted."""
from pathlib import Path
import numpy as np
import pandas as pd
from importlib import import_module

_audit_reference = import_module("04_audit_reference")
STUDIES = _audit_reference.STUDIES
LINES = _audit_reference.LINES
_audit_engine = import_module("03_audit_engine")
CP = _audit_engine.CP
PRIMARY = _audit_engine.PRIMARY
RATINGS={'high_composition_sensitivity':'High composition sensitivity',
         'partial_signal':'Partial signal','not_triggered':'Criteria not triggered'}
CN={'high_composition_sensitivity':'高组成敏感提示','partial_signal':'部分条件满足','not_triggered':'未触发预设条件'}
def fmt(val):
    if pd.isna(val):return 'NA'
    if abs(val)<.0005:return '0.000'
    return f'{val:.3f}'.replace('-','−')
def prob(p):
    return '<0.001' if p<.0005 else fmt(p)
def md_table(head,rows):
    return ['| '+' | '.join(head)+' |','|'+'|'.join(['---']+['---:']*(len(head)-1))+'|']+[
        '| '+' | '.join(str(x) for x in row)+' |' for row in rows]+['']
def markdown(out,t,genes,name,reference,info):
    r=t['summary'].iloc[0];w=t['checkpoint_models'];null=t['null_controls']
    prof=t['lineage_features']
    subset=t['filter_direction']
    status=r.filter_status
    ref='The submitted panel exactly matches the frozen 27 genes. All four precomputed distributions apply.' if r.null_source.startswith('precomputed') else (
        'Matched distributions were regenerated at the submitted size, excluding both the submitted genes and the original 27. The frozen 27-gene percentiles in [reference27_context.csv](reference27_context.csv) are descriptive only.')
    tri=lambda b:'yes' if b else 'no'
    rows=[f'# Signature audit · {name}','',f'**{RATINGS[r.rating]}**  ·  {CN[r.rating]}  ·  {r.criteria_met}/3 criteria met','',
        f'Panel size {len(genes)} · 512 fixed background genes · 349 calibration tumors · 310 matched tumors · 1,000 paired resamples','',
        f'白细胞 ρ 为 {fmt(r.rho_leuk)}，DNA 纯度 ρ 为 {fmt(r.rho_DNA)}，六项配对 Δβ 的中位数为 {fmt(r.median_delta)}。'
        f'双代理校正前后有 {r.n_M2_M3_reversals}/6 项改变符号，其中两模型均达到 q < 0.05 的有 {r.n_both_q_reversals} 项。','',
        'The rating is a research flag. It does not diagnose confounding, infer an active cell-death pathway or support clinical decisions.','',
        '![Signature audit](diagnostic.png)','','[Vector diagnostic](diagnostic.pdf) · [Summary CSV](summary.csv) · [Run manifest](run.json)','',
        '## 1. Single-cell evidence','',
        'Each gene uses the median donor-paired difference in log₂(1 + pseudobulk CPM), myeloid minus malignant. LBI_mean averages these differences. LBI_pos_frac counts values above 1.','']
    rows+=md_table(['Atlas','Donors','Genes','LBI_mean','LBI_pos_frac','Measured zero genes'],
        [[z.study,z.n_donors,z.n_genes,fmt(z.LBI_mean),fmt(z.LBI_pos_frac),z.zero_count_genes] for z in prof.itertuples()])
    genesA=t['single_cell'].query("study=='GSE149614' and group=='A'").gene
    rows+=[f'Group A (n = {r.n_A}) requires a median difference above 1 and positive differences in at least 8 of 10 GSE149614 donors. Group B (n = {r.n_B}) contains the remaining genes.','',
        'Genes in A  ·  '+(', '.join(genesA) if len(genesA) else 'none'),'',
        '[Six lineages by gene](single_cell.csv) · [Gene mapping](gene_mapping.csv)','','## 2. Molecular composition proxies','']
    rows+=md_table(['Proxy','Spearman ρ','Bootstrap 95% interval','P','BH q'],
        [['DNA purity' if x.proxy=='absolute_purity' else 'Leukocyte fraction',fmt(x.rho),f'{fmt(x.L95)} to {fmt(x.U95)}',prob(x.p),prob(x.q_BH)]
         for x in t['proxy_associations'].itertuples()])
    rows+=['Two-sided Spearman P values are adjusted across the two proxies. V4 external tables included pathology in a family of three, so those q values can differ. The intervals use patient resampling with new ranks in each draw.','',
           '## 3. Checkpoint associations','',
           'M2 includes age, sex and stage. M3 adds DNA purity and methylation-derived leukocyte fraction. Slopes measure checkpoint SD per calibration SD. Δβ = β₃ − β₂.','']
    rows+=md_table(['Checkpoint','β₂','q₂','β₃','q₃','Δβ','Paired 95% interval','qΔ'],[
        [z.checkpoint,fmt(z.M2),prob(z.M2_q_BH),fmt(z.M3),prob(z.M3_q_BH),fmt(z.delta),f'{fmt(z.delta_L95)} to {fmt(z.delta_U95)}',prob(z.delta_q_BH)] for z in w.itertuples()])
    rows+=[f'The median signed change is {fmt(r.median_delta)}. The median absolute change is {fmt(r.median_abs_delta)}. Absolute slopes shrink for {int(w.smaller_absolute_slope.sum())}/6 endpoints. The maximum VIF is {fmt(r.max_VIF)}. Collinearity flag  ·  {tri(r.diagnostic_flag)}.','',
           'HC3 Wald tests and paired two-sided bootstrap tails have separate BH families of six. Each paired comparison holds calibration fixed. Shared-draw sensitivity results are also available.','',
           '[Model estimates and paired changes](checkpoint_models.csv) · [Collinearity diagnostics](collinearity.csv)','']
    if status=='evaluated':
        rows+=[f'After removing group A and recalibrating B, {int(r.n_filter_M2_reversals)}/6 clinical slopes switch sign relative to the input panel. Of these, {int(r.n_filter_positive_to_negative)} change from positive to negative. This is a separate filter comparison.','',
                '[Filter direction by checkpoint](filter_direction.csv)','']
    else:rows+=['Filter comparison unavailable · '+str(status).replace('_',' ')+'.','']
    rows+=['## 4. Exact contribution accounting','']
    f=t['fwl_group_net']
    def net(g):
        a=f[(f.group==g)&(f.model=='delta')]
        return a.net.sum() if len(a) else 0.
    rows+=[f'The sum of six changes is {fmt(net("TOTAL"))}. A contributes {fmt(net("A"))} and B contributes {fmt(net("B"))} on the full-panel scale. Opposing signs can offset each other.','',
           f'All 18 comparisons against direct least squares passed. The maximum absolute error was {r.FWL_max_abs_error:.3e} with tolerance 1e−10. Contributions describe the score formula. They do not identify gene effects.','',
           '[Gene contributions](fwl_gene_contributions.csv) · [Group sums](fwl_group_net.csv) · [Additivity checks](fwl_additivity.csv)','',
           '## 5. Matched controls and rating','',ref,'',
           'Each reference uses 1,000 sets. Percentiles use midranks. The P values below are two-sided empirical tails with a plus-one correction.','']
    maps={'rho_leuk':'Leukocyte ρ','rho_DNA':'DNA purity ρ','median_delta':'Median Δβ'}
    rows+=md_table(['Control','Metric','Observed','Null median','IQR limits','Percentile','P','q within 3'],[
        [x.null+' '+x.design,maps[x.metric],fmt(x.observed),fmt(x.null_median),f'{fmt(x.Q1)} to {fmt(x.Q3)}',f'{x.percentile:.1f}',prob(x.empirical_p_two_sided),prob(x.q_within_family)]
        for x in null[null.primary].itertuples()])
    rows+=['N2 matches median expression and N3 matches expression SD. N4 matches the GSE149614 paired contrast. Each comparison conditions on one feature at a time. A large P value does not establish equivalence.','',
           f'- At least one |ρ| ≥ 0.30 with proxy q < 0.05  ·  {tri(r.proxy_trigger)}',
           f'- At least four Δβ tests with q < 0.05  ·  {tri(r.delta_trigger)} ({r.n_delta_q_below_05}/6)',
           f'- At least one nominal primary N1 test with P < 0.05  ·  {tri(r.N1_trigger)}','',
           f'All three trigger the high flag. A subset triggers a partial signal. N4 has any nominal primary P < 0.05  ·  {tri(r.N4_nominal_any)}. This separate comparison does not enter the rating.','']
    for kind,vals in info.items():
        if vals.get('merges'):rows+=['Matching alert · '+kind+' merged '+str(len(vals['merges']))+' undersupplied bin range(s). See [matching.json](matching.json).','']
    rows+=['[Complete null results](null_controls.csv) · [Matching details](matching.json) · [Draw-level summary statistics](null_draws.csv)','',
           '## Scope and reproducibility','',
           'The audit uses equal-weight rank means. Published coefficients, survival associations and treatment outcomes are outside this analysis. All panels share a single TCGA-LIHC evaluation cohort.','',
           'Input genes  ·  '+', '.join(genes),'',f'Reference SHA256  ·  {reference}','']
    (out/'audit_report.md').write_text('\n'.join(rows),encoding='utf8',newline='\n')
