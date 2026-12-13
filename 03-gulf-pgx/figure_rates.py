import csv
from pathlib import Path
import matplotlib.pyplot as plt
D=Path(__file__).resolve().parent
rows=list(csv.DictReader(open(D/'calculated_rates_per_1000.csv')))
q=[r for r in rows if r['study']=='Qatar 2022']
labels=['Qatar 2022\nCYP2C19 IM+PM','Qatar 2022\nVKORC1 AA+GA']
vals=[float(r['per_1000']) for r in q]
lo=[vals[i]-float(q[i]['wilson95_low']) for i in range(2)]; hi=[float(q[i]['wilson95_high'])-vals[i] for i in range(2)]
plt.style.use('seaborn-v0_8-whitegrid')
fig,ax=plt.subplots(figsize=(9.5,5.6),dpi=180)
bar=ax.bar(labels,vals,yerr=[lo,hi],capsize=5,color=['#4c9f70','#b8792e'],edgecolor='black',linewidth=.5)
ax.set_ylabel('Observed flagged genotypes/diplotypes per 1,000 cohort members')
ax.set_ylim(0,880); ax.set_title('Verified Qatar aggregate flags; Wilson 95% intervals')
for b,v,err_hi,r in zip(bar,vals,hi,q):
    ax.text(b.get_x()+b.get_width()/2,v+err_hi+18,f"{v:.1f}\n(n={r['observed_n']}/{r['denominator']})",ha='center',va='bottom',fontsize=8,bbox={'facecolor':'white','edgecolor':'none','pad':1.5})
ax.text(0.02,0.97,'Emirati 2024 source conflict (not plotted as one estimate):\nabstract 119/298 = 399.3/1,000, conditional CI 345.3–455.9;\nFigure 4 prints IM 33.8% + PM 3.5% = 37.3%, no exact count or CI.',transform=ax.transAxes,va='top',fontsize=8.2,bbox={'facecolor':'#fff7e6','edgecolor':'#b8792e','boxstyle':'round,pad=.5'})
ax.text(0.01,-0.18,'Qatar IM+PM = Table 1 1,197 + 113 = 1,310; RM 1,804 and URM 395 remain outside this flag. VKORC1 = AA 1,596 + GA 2,799. No national utilization inference.',transform=ax.transAxes,fontsize=8)
fig.tight_layout(); fig.savefig(D/'figure_rates_per_1000.png',bbox_inches='tight'); fig.savefig(D/'figure_rates_per_1000.svg',bbox_inches='tight')
