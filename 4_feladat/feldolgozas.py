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

summary=[];metadata={}
for path in sorted((ROOT/'adatok').glob('*.m4a')):
 name=path.stem;folder=OUT/name;folder.mkdir(parents=True,exist_ok=True)
 x,fs=load(path);duration=len(x)/fs
 intervals=OUTDOOR if name=='Kulteren' else [(0.,duration)]
 chunks=[frames_for(x[round(a*fs):round(b*fs)],N,N//2) for a,b in intervals]
 frames=np.concatenate(chunks)
 power=fft_power(frames,fs,N).mean(axis=0)
 freq=np.fft.rfftfreq(N,1/fs)
 db=10*np.log10(np.maximum(power/power.max(),1e-14))
 # Exclude only the DC bin: strongest positive-frequency FFT bin, no assumed fundamental.
 peak=1+int(np.argmax(power[1:]));fp=freq[peak]
 if name=='Kulteren':
  title='Kültéri mérés'
 elif name=='Sip_alap':
  title='Síp – eredeti hossz'
 elif name in ('Sip_eros','Sip_eros2'):
  title='Síp – változó fújáserősség'+(' (2. felvétel)' if name=='Sip_eros2' else '')
 else:
  length=name.split('_')[1]
  title=f'Síp – hossz: {length} cm'+(' – változó fújáserősség' if '_eros' in name else '')
 for zoom,filename in [(False,'01_fft.png'),(True,'03_fft_nagyitott.png')]:
  fig,ax=plt.subplots(figsize=(11,5),layout='constrained')
  if zoom:
   width=max(100.,fp*.15);limits=(max(0.,fp-width),min(fs/2,fp+width))
  else:limits=(0,fs/2)
  mask=(freq>=limits[0])&(freq<=limits[1])
  ax.plot(freq[mask],db[mask],color='#1f77b4',lw=1.2)
  ax.plot(fp,db[peak],'o',color='#e2642a',ms=5,label=f'Legerősebb frekvencia: {fp:.1f} Hz'.replace('.',','))
  ax.set(title=title+(' – legerősebb csúcs' if zoom else ' – FFT'),xlabel='Frekvencia, f (Hz)',ylabel='Relatív teljesítményszint (dB)',xlim=limits,ylim=(-80,3))
  axes_style(ax);ax.legend(loc='lower right',fontsize=10)
  fig.savefig(folder/filename,dpi=180);plt.close(fig)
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
 ax.axhline(fp,color='#e2642a',lw=1.2,ls='--',label=f'Legerősebb frekvencia (átlagolt FFT): {fp:.1f} Hz'.replace('.',','))
 ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.17),fontsize=10,framealpha=.95)
 fig.colorbar(mesh,ax=ax,label='Relatív teljesítményszint (dB)')
 fig.savefig(folder/'02_spektrogram.png',dpi=180);plt.close(fig)
 np.savetxt(folder/'fft_adatpontok.csv',np.column_stack([freq,power,db]),delimiter=';',header='frekvencia_Hz;teljesitmenysuruseg_FS2_per_Hz;relativ_teljesitmenyszint_dB',comments='',fmt='%.10g')
 metadata[name]={'source':str(path.relative_to(ROOT)),'duration_s':duration,'sample_rate_hz':fs,'analysed_intervals_s':intervals,'fft_size':N,'fft_frames':len(frames),'strongest_peak_hz':fp}
 summary.append([name,duration,fs,fs/N,len(frames),fp])
 print(name,f'{fp:.2f} Hz',f'{len(frames)} FFT windows')
OUT.mkdir(exist_ok=True)
(OUT/'feldolgozas.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2))
with (OUT/'osszefoglalo.csv').open('w') as stream:
 writer=csv.writer(stream,delimiter=';');writer.writerow(['felvetel','teljes_ido_s','mintavetel_Hz','FFT_frekvencialepes_Hz','ablakok_szama','legerosebb_csucs_Hz']);writer.writerows(summary)
