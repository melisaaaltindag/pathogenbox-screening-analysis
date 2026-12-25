import csv, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

rows = list(csv.DictReader(open(sys.argv[1])))
pot = [r for r in rows if r['measurement']=='potency' and r['value_uM'] and not r['censor']]
hep = [r for r in rows if r['organism']=='HepG2' and r['measurement']=='toxicity_CC50' and r['value_uM']]
best = {}
for r in pot:
    v=float(r['value_uM']); c=r['compound_id']
    if c not in best or v<best[c][0]: best[c]=(v,r['organism'])
hepv = {r['compound_id']:(float(r['value_uM']), r['censor']) for r in hep}
clean,bound = [],[]
for c,(p,org) in best.items():
    if c not in hepv: continue
    cc,cen = hepv[c]
    (bound if cen=='>' else clean).append((p,cc))

fig, ax = plt.subplots(figsize=(7.4,5.2))
XMIN,XMAX,YMIN,YMAX = 3e-2, 2e1, 3e-1, 3e2
for si,col in [(10,'#dadce0'),(100,'#bdc1c6')]:
    ax.plot([XMIN,XMAX],[XMIN*si,XMAX*si], ls='--', lw=1, color=col, zorder=1)
    yr = XMAX*si
    if yr > YMAX: xr = YMAX/si; ax.annotate('SI %d'%si, xy=(xr,YMAX), xytext=(0,-11), textcoords='offset points', fontsize=8.5, color='#80868b', ha='center')
ax.scatter([p for p,_ in clean],[c for _,c in clean], s=52, facecolor='#1a73e8', edgecolor='white', lw=.8, zorder=5,
           label='CC$_{50}$ measured  (n=%d)'%len(clean))
for p,c in bound:
    ax.annotate('', xy=(p, min(c*4.5, YMAX*0.92)), xytext=(p,c), zorder=3,
                arrowprops=dict(arrowstyle='-|>', color='#f29900', lw=1.0, alpha=.75, shrinkA=0, shrinkB=0))
ax.scatter([p for p,_ in bound],[c for _,c in bound], s=52, facecolor='white', edgecolor='#e8710a', lw=1.5, zorder=4,
           label='CC$_{50}$ censored, e.g. ">10"  (n=%d)'%len(bound))
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(XMIN,XMAX); ax.set_ylim(YMIN,YMAX)
ax.set_xlabel('Most potent pathogen IC$_{50}$ (µM)')
ax.set_ylabel('HepG2 cytotoxicity CC$_{50}$ (µM)')
ax.set_title('Discarding censored cytotoxicity values removes the\nleast toxic compounds in the Pathogen Box', fontsize=12, loc='left', pad=10)
ax.legend(frameon=False, fontsize=9, loc='upper left')
for s in ('top','right'): ax.spines[s].set_visible(False)
ax.grid(True, lw=.4, color='#f1f3f4', zorder=0); ax.set_axisbelow(True)
fig.text(0.01,-0.04,'Open circles are lower bounds: the cells survived the highest dose tested, so the true CC$_{50}$ and the true\nselectivity index both lie higher. A filter that keeps only exact values keeps 19 compounds and drops these 54.\nData: Supplementary Dataset S1, Duffy et al., Antimicrob Agents Chemother 2017 (CC BY 4.0).', fontsize=7.6, color='#5f6368')
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=200, bbox_inches='tight', facecolor='white')
print("ok", len(clean), len(bound))
