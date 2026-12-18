"""Manuscript-style diagnostic. Vector elements and 300-dpi PNG."""
import numpy as np
import pandas as pd
from importlib import import_module

_audit_engine = import_module("03_audit_engine")
CP = _audit_engine.CP
PRIMARY = _audit_engine.PRIMARY
_audit_reference = import_module("04_audit_reference")
STUDIES = _audit_reference.STUDIES
LINES = _audit_reference.LINES
NULLS = _audit_reference.NULLS
_audit_report = import_module("08_audit_report")
RATINGS = _audit_report.RATINGS
NAVY='#17365D';TEAL='#087E8B';RED='#C44437';PURPLE='#73539F';INK='#172F45'
GREY='#546A7D';PALE='#E4ECF0';DARK='#2F5D86'
def diagnostic(out,t,name):
    import matplotlib as mpl
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    s=t['summary'].iloc[0];pr=t['lineage_features'];w=t['checkpoint_models']
    opt={'font.family':'DejaVu Sans','pdf.fonttype':42,'font.size':8.3,'axes.edgecolor':'#8393A2',
         'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.68,'axes.labelcolor':INK,
         'xtick.color':INK,'ytick.color':INK,'text.color':INK,'legend.frameon':False,
         'xtick.major.size':2.6,'ytick.major.size':2.6,'ytick.labelsize':8.2,'xtick.labelsize':8.2}
    with mpl.rc_context(opt):
        fig=Figure(figsize=(10.05,7.62),facecolor='white');FigureCanvasAgg(fig)
        fig.text(.036,.954,'Signature audit   /   '+name,fontsize=15,color=NAVY,weight='bold',va='center')
        fig.text(.965,.955,RATINGS[s.rating],fontsize=10.0,weight='bold',
                 color=RED if s.criteria_met==3 else NAVY,va='center',ha='right')
        fig.text(.036,.916,f'Panel size {s.n_genes}   ·   349 calibration tumors   ·   310 matched tumors   ·   DNA purity ρ {s.rho_DNA:.3f}   ·   leukocyte ρ {s.rho_leuk:.3f}   ·   median Δβ {s.median_delta:.3f}'.replace('-','−'),fontsize=8.9,color=GREY)
        def panel(num,x,y,title,labels):
            ax=fig.add_axes([x,y,.345,.227])
            ax.text(-.237,1.252,num+'   '+title,weight='bold',fontsize=10.15,color=INK,transform=ax.transAxes)
            ax.set_yticks(np.arange(len(labels)),labels)
            ax.set_ylim(len(labels)-.5,-.5);ax.set_axisbelow(True)
            ax.grid(axis='x',lw=.53,color=PALE);ax.tick_params(axis='y',length=0,pad=5)
            ax.spines['left'].set_visible(False)
            return ax
        def legend(ax):
            h,l=ax.get_legend_handles_labels()
            ax.legend(h,l,bbox_to_anchor=(-.246,1.016),loc='lower left',borderaxespad=0,
                   fontsize=7.85,ncol=3,handlelength=1.5,handletextpad=.45,columnspacing=1.4)
        a=panel('A',.120,.588,'Expression across six lineages',['Malignant','Myeloid','T / NK','Endothelial','Fibroblast','B cells'])
        yt=np.arange(6)
        for i,(ds,col) in enumerate(zip(STUDIES,[DARK,TEAL])):
            z=t['single_cell'];vals=z.loc[z.study==ds,LINES].mean(0)
            bias=float(pr.loc[pr.study==ds,'LBI_mean'].iloc[0])
            a.barh(yt+(.18 if i else -.18),vals,height=.325,color=col,label=f'{ds}  ·  LBI {bias:.2f}'.replace('-','−'))
        a.set_xlabel('Mean of gene-wise donor medians, log₂(1 + CPM)');legend(a)
        b=panel('B',.616,.588,'Clinical and dual-adjusted estimates',CP)
        b.axvline(0,lw=.75,color=INK)
        for k,y,col,lab in [('M2',yt-.145,DARK,'M2   Clinical'),('M3',yt+.145,RED,'M3   Dual-adjusted')]:
            b.errorbar(w[k],y,xerr=np.stack([w[k]-w[k+'_L95'],w[k+'_U95']-w[k]]),marker='o' if k=='M2' else 's',
                       mfc=col,mec='white',mew=.6,ms=5.4,color=col,capsize=2,ls='none',lw=1.14,label=lab)
        b.set_xlabel('Standardized slope with 95% HC3 interval');legend(b)
        c=panel('C',.120,.203,'Exact contributions to change',CP)
        c.axvline(0,color=INK,lw=.75);f=t['fwl_group_net'];f=f[f.model=='delta']
        neg=np.zeros(6);pos=np.zeros(6)
        for g,color,n in [('A',TEAL,s.n_A),('B',PURPLE,s.n_B)]:
            sub=f[f.group==g]
            if sub.empty:continue
            x=sub.set_index('checkpoint').loc[CP,'net'].to_numpy()
            c.barh(yt,x,left=np.where(x>=0,pos,neg),color=color,height=.49,label=f'{g}   n = {n}')
            pos+=np.maximum(x,0);neg+=np.minimum(x,0)
        c.scatter(w.delta,yt,c=INK,marker='D',edgecolors='white',linewidth=.7,s=30,label='Total Δβ',zorder=3)
        c.margins(x=.12);c.set_xlabel('Group contributions on the input score scale');legend(c)
        d=panel('D',.616,.203,'Position in size-matched controls',['N1   Random','N2   Level','N3   SD','N4   Lineage'])
        q=t['null_controls'];q=q[q.primary]
        d.axvspan(2.5,97.5,color='#F0F4F7',zorder=-2)
        d.axvline(50,color=GREY,ls='--',lw=.62)
        for j,(k,c0,marker,n) in enumerate(zip(PRIMARY,[TEAL,PURPLE,RED],['o','s','D'],['Leukocyte ρ','DNA purity ρ','Median Δβ'])):
            val=q[q.metric==k].set_index('null').loc[NULLS,'percentile'].to_numpy()
            d.scatter(val,np.arange(4)+.21*(j-1),c=c0,s=32,label=n,marker=marker,edgecolors='white',linewidths=.55,zorder=3)
        d.set_xlim(-2.5,102.5);d.set_xticks([0,25,50,75,100]);d.set_xlabel('Empirical percentile across 1,000 sets');legend(d)
        fig.add_artist(Line2D([.035,.965],[.124,.124],lw=.65,color='#BDCFD9',transform=fig.transFigure))
        texts=[f'A requires a median paired myeloid bias above 1 and a positive contrast in at least 8 of 10 GSE149614 donors.',
          'M2 adjusts for age, sex and stage. M3 adds both composition proxies. Δβ = β₃ − β₂. Shading in D spans the central 95 percentile points.',
          f'All 18 additivity checks passed (maximum error {s.FWL_max_abs_error:.2e}). The rating is an exploratory flag for research use only.']
        for j,txt in enumerate(texts):fig.text(.035,.092-j*.028,txt,color=GREY,fontsize=8.0)
        fig.savefig(out/'diagnostic.pdf',metadata={'CreationDate':None,'ModDate':None,'Creator':'sig_audit'})
        fig.savefig(out/'diagnostic.png',dpi=300,metadata={'Software':'sig_audit'})
        fig.clear()
