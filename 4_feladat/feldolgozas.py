"""Run from any directory: python3 4_feladat/feldolgozas.py."""
from attekintes import ROOT,load,np,plt
import json,csv
from matplotlib.ticker import AutoMinorLocator,FuncFormatter
OUT=ROOT/'output'
N=16384
OUTDOOR=[(8.,10.2),(11.4,12.1),(13.2,14.7),(16.,18.3),(22.5,27.5),(39.1,40.8),(41.7,42.4),(43.6,44.1),(69.2,72.2)]
plt.rcParams.update({'figure.facecolor':'#f1f5f9','axes.facecolor':'#f1f5f9','axes.edgecolor':'#334155','text.color':'#1e293b','axes.labelcolor':'#1e293b','xtick.color':'#334155','ytick.color':'#334155','axes.titleweight':'bold','font.size':11})

def frames_for(x,n,hop):
 return np.lib.stride_tricks.sliding_window_view(x,n)[::hop].astype(float)

def fft_power(frames,fs,n):
 w=np.hanning(n)
 frames=frames-frames.mean(axis=1,keepdims=True)
 p=abs(np.fft.rfft(frames*w,axis=1))**2/(fs*np.sum(w*w))
 p[:,1:-1]*=2
 return p

def axes_style(ax):
 ax.xaxis.set_minor_locator(AutoMinorLocator(2));ax.yaxis.set_minor_locator(AutoMinorLocator(2))
 ax.grid(which='major',color='#b9c9d8',alpha=.65);ax.grid(which='minor',color='#d8e2eb',alpha=.45)
 ax.spines[['top','right']].set_visible(False)
 ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'.replace('.',',')))

COLORS=['#e2642a','#9467bd','#168578']

def strongest_peaks(power,freq):
 candidates=np.flatnonzero((power[1:-1]>power[:-2])&(power[1:-1]>=power[2:]))+1
 selected=[]
 for k in candidates[np.argsort(power[candidates])[::-1]]:
  if all(abs(freq[k]-freq[j])>=40 for j in selected):selected.append(int(k))
  if len(selected)==3:break
 return selected

# Frequency bands chosen after visual inspection of every spectrogram and
# closer low-frequency inspection of the strong-blowing and outdoor recordings.
FUNDAMENTAL_BANDS={
 'Sip_alap':(400,480),'Sip_eros':(400,480),'Sip_eros2':(400,480),
 'Sip_14_eros':(520,620),'Sip_12':(620,720),'Sip_15':(500,590),
 'Sip_16':(470,550),'Sip_17':(440,520),'Sip_6':(1050,1300),'Sip_9':(780,920)}
F0_COLOR='#c62828'

def band_peak(freq,power,band):
 inds=np.flatnonzero((freq>=band[0])&(freq<=band[1]))
 return int(inds[np.argmax(power[inds])])

summary=[];metadata={};fundamental_rows=[]
for path in sorted((ROOT/'adatok').glob('*.m4a')):
 name=path.stem;folder=OUT/name;folder.mkdir(parents=True,exist_ok=True)
 x,fs=load(path);duration=len(x)/fs
 intervals=OUTDOOR if name=='Kulteren' else [(0.,duration)]
 chunks=[frames_for(x[round(a*fs):round(b*fs)],N,N//2) for a,b in intervals]
 frames=np.concatenate(chunks)
 power=fft_power(frames,fs,N).mean(axis=0)
 freq=np.fft.rfftfreq(N,1/fs)
 db=10*np.log10(np.maximum(power/power.max(),1e-14))
 # Rank distinct local maxima, with at least 40 Hz between selected peaks.
 peaks=strongest_peaks(power,freq)
 if name=='Sip_6':
  # Visually reviewed broad bands: do not count shoulders of the same
  # broadened fundamental as separate whistle components.
  peaks=[band_peak(freq,power,band) for band in [(900,1500),(3000,4000),(5400,6400)]]
  peaks.sort(key=lambda k:power[k],reverse=True)
 peak=peaks[0];fp=freq[peak]
 if name=='Kulteren':
  # The first five bursts share the low mode; the last burst is a different pitch.
  # Do not mistake overblown modes in bursts 6–8 for directly observed low modes.
  early_frames=np.concatenate(chunks[:5])
  early_power=fft_power(early_frames,fs,N).mean(axis=0)
  fundamentals=[(band_peak(freq,early_power,(400,480)),'alaphang, első szakaszok'),
                (band_peak(freq,fft_power(chunks[-1],fs,N).mean(axis=0),(1000,1200)),'alaphang, utolsó szakasz')]
  for i,((a,b),chunk) in enumerate(zip(intervals,chunks),1):
   pp=fft_power(chunk,fs,N).mean(axis=0)
   if i<=5:
    fk=band_peak(freq,pp,(400,480));fzero=float(freq[fk]);status='megfigyelt alaphang'
   elif i==9:
    fk=band_peak(freq,pp,(1000,1200));fzero=float(freq[fk]);status='megfigyelt alaphang'
   else:
    order={6:3,7:5,8:7}[i]
    fk=band_peak(freq,pp,{6:(1200,1400),7:(2100,2300),8:(3000,3200)}[i])
    fzero=float(freq[fk]/order);status=f'becsült alapmódus a(z) {order}. módusból; közvetlenül nem egyértelmű'
   fundamental_rows.append([name,a,b,fzero,status])
 else:
  fundamentals=[(band_peak(freq,power,FUNDAMENTAL_BANDS[name]),'alaphang')]
  fundamental_rows.append([name,0.,duration,float(freq[fundamentals[0][0]]),'megfigyelt alaphang'])
 extra_fundamentals=[(k,label) for k,label in fundamentals if k not in peaks]
 def peak_label(rank,k):
  value=f'{freq[k]:.1f}'.replace('.',',')
  roles=[label for fk,label in fundamentals if fk==k]
  description='sávmaximum' if name=='Sip_6' else 'legerősebb'
  return f'{rank}. {description}: {value} Hz'+(' ('+'; '.join(roles)+')' if roles else '')
 if name=='Kulteren':
  title='Kültéri mérés'
 elif name=='Sip_alap':
  title='Síp – eredeti hossz'
 elif name in ('Sip_eros','Sip_eros2'):
  title='Síp – változó fújáserősség'+(' (2. felvétel)' if name=='Sip_eros2' else '')
 else:
  length=name.split('_')[1]
  title=f'Síp – hossz: {length} cm'+(' – változó fújáserősség' if '_eros' in name else '')
 fig,ax=plt.subplots(figsize=(11,5),layout='constrained')
 ax.plot(freq,db,color='#1f77b4',lw=1.2)
 for rank,(k,color) in enumerate(zip(peaks,COLORS),1):
  value=f'{freq[k]:.1f}'.replace('.',',')
  ax.plot(freq[k],db[k],'o',color=color,ms=5,label=peak_label(rank,k))
 for k,label in extra_fundamentals:
  value=f'{freq[k]:.1f}'.replace('.',',')
  ax.plot(freq[k],db[k],'D',color=F0_COLOR,ms=6,label=f'{label.capitalize()}: {value} Hz')
 ax.set(title=title+' – FFT',xlabel='Frekvencia, f (Hz)',ylabel='Relatív teljesítményszint (dB)',xlim=(0,fs/2),ylim=(-80,3))
 axes_style(ax);ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.17),ncol=3,fontsize=10)
 fig.savefig(folder/'01_fft.png',dpi=180);plt.close(fig)
 zoom_entries=[(k,color,peak_label(rank,k)) for rank,(k,color) in enumerate(zip(peaks,COLORS),1)]
 for k,label in extra_fundamentals:
  value=f'{freq[k]:.1f}'.replace('.',',')
  zoom_entries.append((k,F0_COLOR,f'{label.capitalize()}: {value} Hz'))
 fig,axs=plt.subplots(1,len(zoom_entries),figsize=(5*len(zoom_entries),5),layout='constrained')
 fig.suptitle(title+' – csúcsok és alaphang',fontweight='bold')
 for ax,(k,color,panel_title) in zip(axs,zoom_entries):
  width=max(100.,freq[k]*.15);limits=(max(0.,freq[k]-width),min(fs/2,freq[k]+width))
  mask=(freq>=limits[0])&(freq<=limits[1])
  ax.plot(freq[mask],db[mask],color='#1f77b4',lw=1.2)
  ax.plot(freq[k],db[k],'o',color=color,ms=6)
  value=f'{freq[k]:.1f}'.replace('.',',')
  ax.set(title=panel_title.replace(' (alaphang','\n(alaphang'),xlabel='Frekvencia, f (Hz)',ylabel='Relatív teljesítményszint (dB)',xlim=limits,ylim=(-80,3))
  axes_style(ax)
 fig.savefig(folder/'03_fft_nagyitott.png',dpi=180);plt.close(fig)
 # Spectrogram retains original time coordinates. A window is included only when
 # entirely within a selected interval, so speech and cut edges cannot enter FFTs.
 ns=2048;hop=512;specframes=frames_for(x,ns,hop)
 starts=np.arange(len(specframes))*hop/fs;ends=starts+ns/fs
 valid=np.zeros(len(starts),dtype=bool)
 for a,b in intervals:valid|=(starts>=a)&(ends<=b)
 sp=fft_power(specframes,fs,ns)
 spdb=10*np.log10(np.maximum(sp/sp[valid].max(),1e-14));spdb[~valid]=np.nan
 sf=np.fft.rfftfreq(ns,1/fs);times=starts+ns/(2*fs)
 fig,ax=plt.subplots(figsize=(11,5),layout='constrained')
 mesh=ax.pcolormesh(times,sf,np.ma.masked_invalid(spdb.T),shading='auto',cmap='magma',vmin=-80,vmax=0,rasterized=True)
 ax.set(title=title+' – spektrogram',xlabel='Idő, t (s)',ylabel='Frekvencia, f (Hz)',xlim=(0,duration),ylim=(0,10000))
 for rank,(k,color) in enumerate(zip(peaks,COLORS),1):
  value=f'{freq[k]:.1f}'.replace('.',',')
  ax.axhline(freq[k],color=color,lw=1.2,ls='--',label=peak_label(rank,k))
 for k,label in extra_fundamentals:
  value=f'{freq[k]:.1f}'.replace('.',',')
  if name=='Kulteren':
   for j,(a,b) in enumerate(intervals[:5]):
    ax.hlines(freq[k],a,b,color=F0_COLOR,lw=1.6,label=f'{label.capitalize()}: {value} Hz' if j==0 else None)
  else:
   ax.axhline(freq[k],color=F0_COLOR,lw=1.6,label=f'{label.capitalize()}: {value} Hz')
 if name=='Kulteren':
  estimates=[row for row in fundamental_rows if row[0]==name and row[4].startswith('becsült')]
  for j,(_,a,b,fzero,_) in enumerate(estimates):
   ax.hlines(fzero,a,b,color=F0_COLOR,lw=1.6,ls=':',label='Becsült alapmódus: ≈ 433–438 Hz' if j==0 else None)
 ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.17),ncol=2,fontsize=9,framealpha=.95)
 fig.colorbar(mesh,ax=ax,label='Relatív teljesítményszint (dB)')
 fig.savefig(folder/'02_spektrogram.png',dpi=180);plt.close(fig)
 np.savetxt(folder/'fft_adatpontok.csv',np.column_stack([freq,power,db]),delimiter=';',header='frekvencia_Hz;teljesitmenysuruseg_FS2_per_Hz;relativ_teljesitmenyszint_dB',comments='',fmt='%.10g')
 metadata[name]={'source':str(path.relative_to(ROOT)),'duration_s':duration,'sample_rate_hz':fs,'analysed_intervals_s':intervals,'fft_size':N,'fft_frames':len(frames),'strongest_peak_hz':fp,'top_three_peaks_hz':[float(freq[k]) for k in peaks],'peak_min_distance_hz':40,'peak_selection_method':('maxima of visually reviewed bands 900–1500, 3000–4000, 5400–6400 Hz' if name=='Sip_6' else 'local maxima separated by at least 40 Hz'),'fundamentals_hz':[{'frequency_hz':float(freq[k]),'label':label,'in_top_three':k in peaks} for k,label in fundamentals],'fundamental_review':'visually reviewed spectrogram and harmonic pattern; frequency from reviewed FFT band'}
 summary.append([name,duration,fs,fs/N,len(frames),*[freq[k] for k in peaks]])
 print(name,f'{fp:.2f} Hz',f'{len(frames)} FFT windows')
OUT.mkdir(exist_ok=True)
(OUT/'feldolgozas.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2))
with (OUT/'osszefoglalo.csv').open('w') as stream:
 writer=csv.writer(stream,delimiter=';',lineterminator='\n');writer.writerow(['felvetel','teljes_ido_s','mintavetel_Hz','FFT_frekvencialepes_Hz','ablakok_szama','legerosebb_csucs_Hz','masodik_csucs_Hz','harmadik_csucs_Hz']);writer.writerows(summary)

with (OUT/'alaphangok.csv').open('w') as stream:
 writer=csv.writer(stream,delimiter=';',lineterminator='\n');writer.writerow(['felvetel','kezdet_s','veg_s','alaphang_vagy_becsult_alapmodus_Hz','azonositas']);writer.writerows(fundamental_rows)
