import os
os.environ['MPLCONFIGDIR']='/tmp/fourier-mpl'
from pathlib import Path
import subprocess,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent

def load(p):
    info=json.loads(subprocess.check_output(['ffprobe','-v','error','-show_entries','stream=sample_rate','-of','json',str(p)]))
    fs=int(info['streams'][0]['sample_rate'])
    x=np.frombuffer(subprocess.check_output(['ffmpeg','-v','error','-i',str(p),'-f','f32le','-ac','1','-']),dtype='<f4').copy()
    return x,fs

if __name__=='__main__':
    fig,axes=plt.subplots(6,2,figsize=(18,22),layout='constrained')
    for ax,p in zip(axes.flat,sorted((ROOT/'adatok').glob('*.m4a'))):
        x,fs=load(p)
        ax.specgram(x,NFFT=2048,Fs=fs,noverlap=1536,cmap='magma',vmin=-95,vmax=-25)
        ax.set_ylim(0,6000); ax.set_title(p.stem); ax.set_xlabel('Idő (s)'); ax.set_ylabel('Frekvencia (Hz)')
        print(p.stem,round(len(x)/fs,3))
    axes.flat[-1].set_visible(False)
    fig.savefig(ROOT/'eredmenyek'/'spektrogram_attekintes.png',dpi=110)
