"""Workflow overview figure (Supplementary Fig. 1). All numbers are read from the results files.
Usage: python src/make_workflow.py results figures/workflow_overview"""
import json,sys
import pandas as pd
import matplotlib as mpl; mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
R=sys.argv[1].rstrip('/')+'/'
s=json.load(open(R+'summary.json'))
pu=json.load(open(R+'permutation_summary_genome.json')); pb=json.load(open(R+'permutation_summary_genome_strat_patient.json'))
nlin_all=len(pd.read_csv(R+'lineage_counts.csv'))
t=pd.read_csv(R+'all_tests.csv.gz'); f=pd.read_csv(R+'final_targets.csv')
assert len(t)==s['n_tests'] and (t.q_value<0.05).sum()==s['n_q_lt_0_05'] and len(f)==s['n_final_pairs']
assert f.Gene.nunique()==s['n_final_genes'] and f.Lineage.nunique()==s['n_final_lineages'] and t.Lineage.nunique()==s['n_lineages_n_ge_5']
N=dict(models=s['n_cell_lines_analysed']+s['n_noncancerous_in_1208'],genes=s['n_genes_total'],nc=s['n_noncancerous_in_1208'],
       lines=s['n_cell_lines_analysed'],lin_all=nlin_all,lin_t=s['n_lineages_n_ge_5'],tests=s['n_tests'],sig=s['n_q_lt_0_05'],
       pairs=s['n_final_pairs'],pg=s['n_final_genes'],pl=s['n_final_lineages'],perm=pu['n_perm'],
       nullmax=max(pu['null_final_max'],pb['null_final_max']))
fmt=lambda x:f'{x:,}'
mpl.rcParams.update({'font.family':'Arial','font.size':7,'pdf.fonttype':42,'svg.fonttype':'none'})
INK='#222222'; MUTE='#6b6b6b'; LINE='#9a9a9a'
ACC=['#3a6ea5','#3a6ea5','#3a6ea5','#3a6ea5','#c0504d']
W,H=180/25.4,128/25.4
fig=plt.figure(figsize=(W,H)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,180); ax.set_ylim(0,128); ax.axis('off')
def rbox(x,y,w,h,fc='white',ec=LINE,lw=0.6,r=1.6):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle=f'round,pad=0,rounding_size={r}',fc=fc,ec=ec,lw=lw))
stages=[('Input',fmt(N['models']),'models',f"DepMap 26Q1 Chronos gene effects, {fmt(N['genes'])} genes"),
 ('Cohort',fmt(N['lines']),'cancer cell lines',f"{N['nc']} non-cancerous models removed; {N['lin_all']} lineages, {N['lin_t']} with ≥ 5 lines tested"),
 ('Testing',fmt(N['tests']),'tests',"Every gene in every lineage, target vs all other lines (one-sided Mann–Whitney)"),
 ('Correction',fmt(N['sig']),'pairs with q < 0.05',"Benjamini–Hochberg over the whole test family"),
 ('Prioritisation',fmt(N['pairs']),'candidate pairs',f"Target median < −1 and selectivity < −0.5; {N['pg']} genes, {N['pl']} lineages")]
x0,bw,bh,gap,ytop=30,120,13.5,5.2,126
cx=x0+bw/2
for i,(lab,num,unit,desc) in enumerate(stages):
    y=ytop-bh-i*(bh+gap); last=i==len(stages)-1
    rbox(x0,y,bw,bh,fc='#fbeeee' if last else 'white',ec=ACC[i] if last else LINE,lw=0.9 if last else 0.6)
    ax.add_patch(plt.Rectangle((x0,y+1.2),1.3,bh-2.4,fc=ACC[i],ec='none'))
    ax.text(x0-3,y+bh/2,lab,ha='right',va='center',color=MUTE,fontsize=7)
    ax.text(x0+6,y+bh/2+0.2,num,ha='left',va='center',fontsize=12,fontweight='bold',color=ACC[i] if last else INK)
    ax.text(x0+34,y+bh/2+2.6,unit,ha='left',va='center',fontsize=7.5,fontweight='bold',color=INK)
    ax.text(x0+34,y+bh/2-2.4,desc,ha='left',va='center',fontsize=6.5,color=MUTE)
    if not last:
        ax.annotate('',xy=(cx,y-gap+0.4),xytext=(cx,y-0.3),arrowprops=dict(arrowstyle='-|>,head_width=0.18,head_length=0.35',color=LINE,lw=0.8))
ybot=ytop-5*bh-4*gap
cols=[('Null models','#5b8c5a',[f"{fmt(N['perm'])} label permutations,",'full pipeline rerun each time;','unrestricted and patient-block',f"null: {N['nullmax']} candidates"]),
      ('Sensitivity','#5b8c5a',['BY and Holm correction, other','thresholds, top-N genes, t-tests,','one model per patient, bootstrap,','batch and growth checks']),
      ('Replication and stability','#5b8c5a',['Sanger Project Score (separate','models and patients); DepMap','22Q1; RNAi (DEMETER2)','']),
      ('Annotation','#8a8a8a',['Genotype, TCGA, enrichment,','co-dependency, literature','(exploratory)',''])]
bw2,bh2,g2=40.5,23,3; xs=[(180-(4*bw2+3*g2))/2+i*(bw2+g2) for i in range(4)]
yb=ybot-13-bh2
ax.plot([xs[0]+bw2/2,xs[-1]+bw2/2],[ybot-6,ybot-6],color=LINE,lw=0.8)
ax.plot([cx,cx],[ybot-0.3,ybot-6],color=LINE,lw=0.8)
for x,(title,c,lines) in zip(xs,cols):
    ax.annotate('',xy=(x+bw2/2,yb+bh2+0.4),xytext=(x+bw2/2,ybot-6),arrowprops=dict(arrowstyle='-|>,head_width=0.18,head_length=0.35',color=LINE,lw=0.8))
    rbox(x,yb,bw2,bh2)
    ax.add_patch(FancyBboxPatch((x,yb+bh2-6.5),bw2,6.5,boxstyle='round,pad=0,rounding_size=1.6',fc=c,ec='none'))
    ax.add_patch(plt.Rectangle((x,yb+bh2-6.5),bw2,2,fc=c,ec='none'))
    ax.text(x+bw2/2,yb+bh2-3.25,title,ha='center',va='center',color='white',fontsize=7.5,fontweight='bold')
    ax.text(x+2.5,yb+bh2-9.5,'\n'.join(l for l in lines if l),ha='left',va='top',fontsize=6.5,color=INK,linespacing=1.45)
out=sys.argv[2]
fig.savefig(out+'.pdf'); fig.savefig(out+'.tif',dpi=300,pil_kwargs={'compression':'tiff_lzw'}); fig.savefig(out+'.png',dpi=200)
json.dump(N,open(out+'_numbers.json','w'),indent=1); print(N)
