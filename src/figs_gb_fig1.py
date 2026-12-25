"""Figure 1 of the Genome Biology version: (a) volcano plot of all gene-lineage tests (identical to Fig3 of figs_batch1.py);
(b, c) lineage size versus the number of pairs with q < 0.05 and of candidate pairs per eligible lineage.
Inputs: final_targets.csv, all_tests.csv (via load_all) and checks_coverage_lineage_size_summary.json (written by checks_coverage_lineage_size.py). Output: GB_Fig1."""
from figlib import *
F,T,lc=load_all()
fig=plt.figure(figsize=(7.3,8.3)); gs=fig.add_gridspec(2,2,height_ratios=(5.3,3.0)); axA=fig.add_subplot(gs[0,:]); axs=[fig.add_subplot(gs[1,0]),fig.add_subplot(gs[1,1])]
# ---- (a) volcano
T["nlq"]=-np.log10(T.q_value.clip(lower=1e-300)); fin=set(zip(F.Gene,F.Lineage)); T["final"]=[(g,l) in fin for g,l in zip(T.Gene,T.Lineage)]
ax=axA; g=T[~T.final]; r=T[T.final]
ax.scatter(g.Selectivity,g.nlq,s=3,c="#c8c8c8",alpha=0.6,linewidths=0,rasterized=True,label=f"Other tested pairs (n = {len(g):,})")
ax.scatter(r.Selectivity,r.nlq,s=16,c=VERM,edgecolor="white",linewidth=0.3,label=f"Candidate pairs (n = {len(r)})")
ax.axvline(-0.5,color=BLUE,ls="--",lw=1,label="Selectivity = −0.5"); ax.axhline(-np.log10(0.05),color="#555555",ls=":",lw=1,label="q = 0.05")
key={"KRAS","SOX10","CTNNB1","NMNAT1","NAMPT","HNF1B","CBFB","IRF4","MDM2","PAX8","BRAF","MYB"}
lab=r[(r.sym.isin(key))|(r.nlq.rank(ascending=False)<=6)].sort_values("nlq",ascending=False).drop_duplicates("sym")
# fixed label positions (data coordinates, horizontal alignment), chosen so that no label touches a point or a threshold line
P3={"ATP1B3":(-0.86,36.9,"right"),"NMNAT1":(-1.12,34.7,"right"),"EP300":(-0.88,31.2,"right"),"NAMPT":(-1.04,29.4,"right"),"PAICS":(-1.20,27.6,"right"),"CFL1":(-1.20,25.9,"right"),
    "SOX10":(-1.45,22.6,"right"),"IRF4":(-1.18,23.6,"right"),"MYB":(-0.90,21.9,"left"),"CTNNB1":(-1.26,21.4,"right"),"BRAF":(-1.18,18.4,"right"),"KRAS":(-1.50,15.6,"left"),
    "CBFB":(-1.20,16.0,"right"),"PAX8":(-1.18,11.4,"right"),"HNF1B":(-1.40,8.8,"right"),"MDM2":(-1.00,4.2,"right")}
for x,yv,sy,l in zip(lab.Selectivity,lab.nlq,lab.sym,lab.Lineage):   # MDM2 is a candidate in four lineages: name the one labelled
    tx_,ty_,ha_=P3[sy]; ax.annotate(sy+(f" ({l})" if sy=="MDM2" else ""),(x,yv),xytext=(tx_,ty_),ha=ha_,va="center",fontsize=8,arrowprops=dict(arrowstyle="-",color="0.4",lw=0.5,shrinkA=1,shrinkB=3))
ax.set_ylim(top=38.5)
ax.set_xlim(-1.75,0.7); ax.set_xlabel("Selectivity (median Chronos, target lineage − all other cancer cell lines)"); ax.set_ylabel("−log$_{10}$ (BH-adjusted q)"); ax.legend(loc="upper right",frameon=False)

# ---- (b, c) lineage size
S=json.load(open(O+"checks_coverage_lineage_size_summary.json"))["lineage_size"]
d=pd.DataFrame(S["per_lineage"]).T.astype(int); d["blood"]=d.index.isin(HEME)
for ax,col,key,yl in ((axs[0],"significant","size_vs_significant","Pairs with q < 0.05"),(axs[1],"prioritised","size_vs_prioritised","Candidate pairs")):
    for b,c,lab in ((False,BLUE,"Solid-tumour lineages"),(True,GREEN,"Lymphoid / myeloid")):
        s=d[d.blood==b]; ax.scatter(s.n,s[col],s=22,c=c,edgecolor="white",linewidth=0.3,label=lab)
    r=S[key]; ax.text(0.04,0.96,f"Spearman ρ = {r['rho']:.2f}\np = "+(f"{r['p']:.2f}" if r['p']>=0.01 else "{:.0f} × 10$^{{{}}}$".format(*[float(x) for x in f"{r['p']:.0e}".split("e")]).replace(".0}","}")),transform=ax.transAxes,va="top",fontsize=8)
    ax.set_xscale("log"); ax.set_xlabel("Cell lines in lineage"); ax.set_ylabel(yl)
    for L,off,ha in (("lung",(0,8),"center"),("cervix",(-6,4) if col=="prioritised" else (-4,-6),"right"),("lymphoid",(-6,0),"right"),("myeloid",(-6,0),"right")):
        ax.annotate(L,(d.loc[L,"n"],d.loc[L,col]),xytext=off,textcoords="offset points",ha=ha,va={"lung":"bottom","cervix":"bottom" if col=="prioritised" else "top","lymphoid":"center","myeloid":"center"}[L],fontsize=8)
axs[0].set_yscale("log"); axs[0].legend(loc="lower right",frameon=False)
for a,l,x in ((axA,"a",-0.07),(axs[0],"b",-0.16),(axs[1],"c",-0.16)): a.text(x,1.02,l,transform=a.transAxes,fontsize=12,fontweight="bold")
fig.tight_layout(pad=0.6,h_pad=1.4,w_pad=1.5); save(fig,"GB_Fig1")
