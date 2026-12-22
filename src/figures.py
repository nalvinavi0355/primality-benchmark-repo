import csv, math
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

S1,S2,S3,S4,S5='#257de0','#f47230','#00b894','#f2a600','#ee7fac'
TXT,TXT2,GRID='#191919','#666666','#d8d8d8'
plt.rcParams.update({'font.family':'serif','font.serif':['DejaVu Serif'],'font.size':9,
 'axes.edgecolor':TXT2,'axes.labelcolor':TXT,'text.color':TXT,'xtick.color':TXT2,
 'ytick.color':TXT2,'axes.linewidth':0.8,'figure.dpi':200,'savefig.dpi':300,
 'savefig.bbox':'tight','axes.grid':False})
ops={}
for r in csv.DictReader(open('data/ops3.csv')):
    ops[(r['test'],int(r['bits']),r['input_class'])]=float(r['median_ms'])
sweep={}
for r in csv.DictReader(open('data/tdsweep.csv')):
    sweep[(int(r['bits']),int(r['limit']))]=(float(r['mean_td_ms_per_candidate']),float(r['survival_fraction']))
SIZES=[512,1024,1536,2048]; FIPS={512:5,1024:4,1536:3,2048:2}
LIMS=[100,300,1000,3000,10000,30000,100000,200000]
COL={512:S1,1024:S2,1536:S3,2048:S4}
def model(b,L,k,lucas=False):
    C=b*math.log(2)/2; td,s=sweep[(b,L)]
    return (C*td + max(C*s-1,0)*ops[('miller_rabin',b,'composite')]
            + k*ops[('miller_rabin',b,'prime')]
            + (ops[('strong_lucas',b,'prime')] if lucas else 0.0))
def grid(ax):
    ax.grid(True,color=GRID,linewidth=0.6,alpha=.9); ax.set_axisbelow(True)
    for sp in ('top','right'): ax.spines[sp].set_visible(False)

# Fig 1 - per-round cost, with grouped label for the three coincident lines
fig,ax=plt.subplots(figsize=(5.6,3.7))
for name,key,col,mk,dy in [('Baillie-PSW','bpsw',S5,'v',0),('strong Lucas','strong_lucas',S4,'D',-11),
                           ('Solovay-Strassen','solovay_strassen',S3,'^',11),
                           ('Miller-Rabin','miller_rabin',S2,'s',0),('Fermat','fermat',S1,'o',-11)]:
    y=[ops[(key,b,'prime')] for b in SIZES]
    ax.plot(SIZES,y,color=col,lw=2,marker=mk,ms=6,mec='white',mew=1.0,zorder=3)
    ax.annotate(name,(SIZES[-1],y[-1]),xytext=(8,dy),textcoords='offset points',
                color=col,fontsize=8,va='center',fontweight='bold')
ref=[ops[('miller_rabin',512,'prime')]*(b/512)**3 for b in SIZES]
ax.plot(SIZES,ref,color=TXT2,lw=1.1,ls=(0,(4,3)),zorder=2)
ax.annotate('cubic reference',(SIZES[1],ref[1]),xytext=(5,-15),textcoords='offset points',color=TXT2,fontsize=7.5)
ax.annotate('these three coincide\n(within 2% at every size)',(1024,0.27),xytext=(-6,-52),
            textcoords='offset points',fontsize=7.5,color=TXT2,ha='left')
ax.set_xscale('log',base=2); ax.set_yscale('log')
ax.set_xticks(SIZES); ax.set_xticklabels([str(b) for b in SIZES])
ax.set_xlabel('prime size (bits)'); ax.set_ylabel('time for one test (ms)')
ax.set_xlim(470,3400); grid(ax)
ax.set_title('Cost of one primality test round',fontsize=10,loc='left',pad=8)
fig.savefig('figures/fig1_per_round.png'); plt.close(fig)

# Fig 3 - cost of extra rounds, practical range
fig,ax=plt.subplots(figsize=(5.6,3.5))
ks=np.arange(1,21)
ends=[]
for b in SIZES:
    base=model(b,100000,FIPS[b])
    y=[100*(model(b,100000,int(k))/base-1) for k in ks]
    ax.plot(ks,y,color=COL[b],lw=2,zorder=3); ends.append((y[-1],b))
ends.sort()
for i,(yv,b) in enumerate(ends):
    ax.annotate(f'{b}-bit',(ks[-1],yv),xytext=(8,(i-1.5)*9),textcoords='offset points',
                color=COL[b],fontsize=8,va='center',fontweight='bold')
for b in SIZES:
    ax.plot([FIPS[b]],[0],marker='o',ms=7,color=COL[b],mec='white',mew=1.2,zorder=4)
ax.axhline(0,color=TXT2,lw=0.8)
ax.axvline(10,color=TXT2,lw=0.8,ls=(0,(3,3)))
ax.annotate('k = 10\n(+6% to +10%)',(10,16),xytext=(6,0),textcoords='offset points',fontsize=7.5,color=TXT2)
ax.set_xlabel('Miller-Rabin rounds $k$ applied to the accepted candidate')
ax.set_ylabel('extra cost vs FIPS minimum (%)')
ax.set_xlim(0,24); ax.set_ylim(-8,26); ax.set_xticks([1,5,10,15,20]); grid(ax)
ax.set_title('Raising the round count costs little',fontsize=10,loc='left',pad=8)
ax.annotate('dots = FIPS 186-5 minimum',(1,0),xytext=(14,-16),textcoords='offset points',fontsize=7.5,color=TXT2)
fig.savefig('figures/fig3_margin.png'); plt.close(fig)

# Fig 4 - AKS
fig,ax=plt.subplots(figsize=(5.6,3.5))
ab=[];at=[]
for r in csv.DictReader(open('data/aks.csv')):
    ab.append(int(r['bits'])); at.append(float(r['aks_seconds']))
A=np.polyfit(np.log(ab),np.log(at),1)
xs=np.logspace(math.log10(8),math.log10(2300),100)
ax.plot(xs,np.exp(A[1])*xs**A[0],color=TXT2,lw=1.1,ls=(0,(4,3)),zorder=2)
ax.plot(ab,at,color=S1,lw=2,marker='o',ms=5,mec='white',mew=.8,zorder=3)
ax.annotate('measured AKS',(ab[-1],at[-1]),xytext=(9,-2),textcoords='offset points',color=S1,fontsize=8,fontweight='bold')
mr=[model(b,100000,FIPS[b])/1000 for b in SIZES]
ax.plot(SIZES,mr,color=S2,lw=2,marker='s',ms=6,mec='white',mew=1.0,zorder=3)
ax.annotate('FIPS-compliant\ngeneration',(SIZES[-1],mr[-1]),xytext=(9,-4),textcoords='offset points',
            color=S2,fontsize=8,fontweight='bold')
yv=np.exp(A[1])*1024**A[0]
ax.plot([1024],[yv],marker='*',ms=13,color=TXT,zorder=4)
ax.annotate('extrapolated at 1024 bits:\n$\\approx$ 1.8 million years',(1024,yv),xytext=(-128,-10),
            textcoords='offset points',fontsize=7.5,color=TXT)
ax.set_xscale('log',base=2); ax.set_yscale('log')
ax.set_xlabel('prime size (bits)'); ax.set_ylabel('time (seconds)')
ax.set_xticks([8,32,128,512,2048]); ax.set_xticklabels(['8','32','128','512','2048'])
ax.set_xlim(6,4200); grid(ax)
ax.set_title(f'AKS against probabilistic generation (fitted exponent {A[0]:.2f})',fontsize=10,loc='left',pad=8)
fig.savefig('figures/fig4_aks.png'); plt.close(fig)

# Fig 5 - trial-division limit
fig,ax=plt.subplots(figsize=(5.6,3.5))
best={}
for b in SIZES:
    y=[model(b,L,FIPS[b]) for L in LIMS]
    mn=min(y); best[b]=LIMS[int(np.argmin(y))]
    yr=[100*v/mn for v in y]
    ax.plot(LIMS,yr,color=COL[b],lw=2,marker='o',ms=5,mec='white',mew=.8,zorder=3)
    ax.annotate(f'{b}-bit',(LIMS[-1],yr[-1]),xytext=(8,0),textcoords='offset points',
                color=COL[b],fontsize=8,va='center',fontweight='bold')
    i=int(np.argmin(y)); ax.plot([LIMS[i]],[100],marker='*',ms=11,color=COL[b],mec='white',mew=.8,zorder=4)
ax.set_xscale('log')
ax.set_xticks(LIMS); ax.set_xticklabels(['$10^2$','','$10^3$','','$10^4$','','$10^5$',''])
ax.set_xlabel('trial-division limit'); ax.set_ylabel('cost relative to the best limit (%)')
ax.set_xlim(85,4.0e5); grid(ax)
ax.set_title('Choosing the trial-division limit matters more than the round count',fontsize=10,loc='left',pad=8)
fig.savefig('figures/fig5_td.png'); plt.close(fig)
print("best limits:",best,"| AKS exponent %.2f"%A[0])
