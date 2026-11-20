import pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S='../results/'
r=pd.read_csv(S+'retention_all.csv',index_col=0).loc[-1:8]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c3c2b7','axes.grid':True,'grid.color':'#e1e0d9','grid.linewidth':0.6,'axes.labelcolor':'#52514e','xtick.color':'#52514e','ytick.color':'#52514e'})
fig,ax=plt.subplots(1,2,figsize=(9,3.4),gridspec_kw={'width_ratios':[1.6,1]})
a=ax[0]
a.plot(r.index,r.treated*100,'-o',color='#2a78d6',ms=4,label='Cells near a new station')
a.plot(r.index,r.never*100,'-o',color='#898781',ms=4,label='Never-treated cells')
a.set_xlabel('Years relative to station opening'); a.set_ylabel('Pre-opening businesses still filing (%)')
a.set_ylim(35,103); a.set_xticks(range(-1,9)); a.legend(frameon=False,loc='upper right'); a.set_title('a. Share of pre-opening firms still filing',loc='left',fontsize=9.5,fontweight='bold')
b=ax[1]
b.bar(r.index,r.gap_pp,color='#2a78d6',width=0.65)
b.set_xlabel('Years relative to station opening'); b.set_ylabel('Gap (percentage points)'); b.set_xticks(range(-1,9))
b.set_title('b. Treated minus control',loc='left',fontsize=9.5,fontweight='bold'); b.axhline(0,color='#c3c2b7',lw=1)
fig.tight_layout(); fig.savefig('../paper/latex/figs/fig00_raw_retention.pdf'); fig.savefig('../paper/latex/figs/fig00_raw_retention.png',dpi=200)
