"""Plot the reviewed fundamental against the known whistle length."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/fourier-mpl')
from pathlib import Path
import csv,re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator,FuncFormatter
HERE=Path(__file__).resolve().parent
rows=[]
with (HERE.parent/'alaphangok.csv').open() as stream:
 for row in csv.DictReader(stream,delimiter=';'):
  match=re.fullmatch(r'Sip_(\d+)(_eros)?',row['felvetel'])
  if match:
   rows.append({'felvetel':row['felvetel'],'hossz_cm':int(match[1]),'alaphang_Hz':float(row['alaphang_vagy_becsult_alapmodus_Hz']),'valtozo_fujas':bool(match[2])})
rows.sort(key=lambda r:r['hossz_cm'])
with (HERE/'adatpontok.csv').open('w') as stream:
 writer=csv.DictWriter(stream,fieldnames=['felvetel','hossz_cm','alaphang_Hz','valtozo_fujas'],delimiter=';',lineterminator='\n');writer.writeheader();writer.writerows(rows)
plt.rcParams.update({'figure.facecolor':'#f1f5f9','axes.facecolor':'#f1f5f9','axes.edgecolor':'#334155','text.color':'#1e293b','axes.labelcolor':'#1e293b','xtick.color':'#334155','ytick.color':'#334155','axes.titleweight':'bold','font.size':12})
fig,ax=plt.subplots(figsize=(10,6),layout='constrained')
for variable,marker,label in [(False,'o','Hossz szerinti mérések'),(True,'D','Változó fújáserősség')]:
 group=[r for r in rows if r['valtozo_fujas']==variable]
 ax.scatter([r['hossz_cm'] for r in group],[r['alaphang_Hz'] for r in group],s=65,marker=marker,color='#1f77b4',label=label,zorder=3)
for row in rows:
 value=f"{row['alaphang_Hz']:.1f}".replace('.',',')
 ax.annotate(value+' Hz',(row['hossz_cm'],row['alaphang_Hz']),xytext=(0,12),textcoords='offset points',ha='center',fontsize=10)
ax.set(title='A síp alaphangja a hossz függvényében',xlabel='Síphossz, L (cm)',ylabel='Alaphang frekvenciája, f₀ (Hz)',xlim=(5,18),ylim=(400,1300))
ax.set_xticks(range(6,18))
ax.xaxis.set_minor_locator(AutoMinorLocator(2));ax.yaxis.set_minor_locator(AutoMinorLocator(2))
for axis in [ax.xaxis,ax.yaxis]:axis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'.replace('.',',')))
ax.grid(which='major',color='#b9c9d8',alpha=.65);ax.grid(which='minor',color='#d8e2eb',alpha=.45)
ax.spines[['top','right']].set_visible(False);ax.legend(loc='upper right',framealpha=.95)
fig.savefig(HERE/'hossz_alaphang.png',dpi=180)
print(f'Plotted {len(rows)} measured lengths: '+', '.join(str(r['hossz_cm']) for r in rows)+' cm.')
