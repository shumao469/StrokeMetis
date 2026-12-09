from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter

base = Path(__file__).resolve().parent
df = pd.read_csv(base/'four_exposure_30_slots_audit.tsv', sep='\t')
assert len(df)==30 and (df.state=='estimated_exploratory').sum()==26
assert (df.loc[df.state=='estimated_exploratory','ci_excludes_null']==False).all()
assert ((df.min_conditional_F<10)&(df.state=='estimated_exploratory')).sum()==1
plt.rcParams.update({'font.family':'Arial','svg.fonttype':'none','pdf.fonttype':42,'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
traits=['HDL_C','M_HDL_C','M_HDL_CE','M_HDL_L','S_HDL_PL_pct']
labels=['HDL cholesterol','Medium HDL cholesterol','Medium HDL cholesteryl esters','Medium HDL total lipids','Small VLDL cholesteryl ester %']
# The source trait S_HDL_PL_pct is small HDL phospholipid proportion.
labels[-1]='Small HDL phospholipid %'
colors={0.25:'#D56254',0.5:'#347BAD',1.0:'#655C9F'}
offset={0.25:0.20,0.5:0.0,1.0:-0.20}
fig, axs=plt.subplots(1,2,figsize=(12,5.4),sharey=True,gridspec_kw={'wspace':0.08})
for ax, cohort, title in zip(axs,['EstBB','UKBB'],['EstBB / GIGASTROKE','UKBB / FinnGen R7']):
    for i,t in enumerate(traits):
        for c in [0.25,0.5,1.0]:
            row=df[(df.cohort==cohort)&(df.target==t)&(df.cutoff==c)].iloc[0]
            y=4-i+offset[c]
            if row.state!='estimated_exploratory':
                ax.plot(2.13,y,marker='x',color='#8c929a',ms=5,mew=1,clip_on=False)
                continue
            marker='D' if row.min_conditional_F<10 else 'o'
            ax.hlines(y,row.OR_low,row.OR_high,color=colors[c],lw=1.4)
            ax.plot(row.OR,y,marker=marker,ms=5.3,color=colors[c],mec='white',mew=.5)
    ax.axvline(1,color='#59616d',lw=0.8,ls='--')
    ax.set_xscale('log'); ax.set_xlim(.2,2.25)
    ax.set_xticks([.2,.5,1,2],['0.2','0.5','1','2'])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_ylim(-.55,4.55); ax.set_yticks(range(5),list(reversed(labels)))
    ax.grid(axis='x',color='#e8ebef',lw=.7); ax.set_axisbelow(True)
    ax.set_title(title,fontsize=11,fontweight='bold',loc='left',pad=12)
    ax.set_xlabel('Odds ratio (95% jackknife interval)',fontsize=9)
    ax.spines['bottom'].set_visible(True); ax.spines['bottom'].set_linewidth(0.8)
    ax.tick_params(axis='both',length=0,pad=6)
    if cohort=='UKBB': ax.text(2.13,4.48,'Not fitted',ha='center',va='bottom',fontsize=7,color='#717984')
axs[0].set_ylabel('Target metabolite',fontsize=9)
fig.text(.02,.94,'A',fontsize=15,fontweight='bold')
handles=[Line2D([0],[0],color=colors[c],marker='o',lw=1.4,markersize=5,label=f'{c:g}') for c in [0.25,.5,1.]]
handles += [Line2D([0],[0],color='#59616d',marker='D',lw=0,markersize=5,label='Minimum conditional F < 10'),Line2D([0],[0],color='#8c929a',marker='x',lw=0,markersize=5,label='Not estimated: non-positive-definite covariance')]
fig.legend(handles=handles,title='Joint small-Z cutoff',loc='lower center',bbox_to_anchor=(.53,.075),ncol=5,frameon=False,fontsize=8,title_fontsize=8,columnspacing=1.4)
fig.text(.12,.025,'Four-exposure Q-minimisation adjusted for ApoB, triglycerides and ApoA-I; intervals condition on estimated covariance.',fontsize=8,color='#444')
fig.subplots_adjust(left=.25,right=.97,top=.86,bottom=.25)
fig.savefig(base/'ApoA1_four_exposure_sensitivity.svg',bbox_inches='tight')
fig.savefig(base/'ApoA1_four_exposure_sensitivity.pdf',bbox_inches='tight')
fig.savefig(base/'ApoA1_four_exposure_sensitivity.png',dpi=300,bbox_inches='tight')
print('done', base)
