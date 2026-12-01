"""Exploratory PSD and DC-preserving filtering; no claim to recover field truth."""
from pathlib import Path
import hashlib,json,zipfile
import numpy as np
import pandas as pd
from scipy import signal
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results/spectral_check';OUT.mkdir(exist_ok=True)
source=ROOT/'results/flight_43_native.csv';d=pd.read_csv(source)
# Select by height and continuity before computing spectral statistics.
m=(d.height_qualified_airborne&(d.height_m>=4)).to_numpy()
ss=np.flatnonzero(np.diff(np.r_[False,m,False].astype(int))==1)
ee=np.flatnonzero(np.diff(np.r_[False,m,False].astype(int))==-1)
i,j=max(zip(ss,ee),key=lambda q:d.t.iloc[q[1]-1]-d.t.iloc[q[0]])
high=d.iloc[i:j].copy();off=d[d.t.between(10,40,inclusive='left')].copy()
assert off.discharge_a.max()<2 and np.sqrt((off.gyro_norm_deg_s**2).mean())<2
FS=40.;NPER=256

def uniform(s,col):
    assert s.t.diff().max()<.04
    t=np.arange(s.t.iloc[0],s.t.iloc[-1],1/FS)
    return t,np.interp(t,s.t,s[col])

def spectrum(y):
    # Subtract one global mean, not a new mean per Welch segment. DC is stored separately.
    return signal.welch(y-y.mean(),fs=FS,window='hann',nperseg=NPER,noverlap=NPER//2,
        detrend=False,scaling='density',average='mean')

def lowpass(y,cutoff):
    return signal.sosfiltfilt(signal.butter(4,cutoff,fs=FS,output='sos'),y)

series={};rows=[];bandrows=[]
for label,s,col in [('Uncalibrated flight',high,'raw_total_nt'),('Calibrated flight',high,'corrected_total_nt'),('Motors off',off,'corrected_total_nt')]:
    t,y=uniform(s,col);f,p=spectrum(y);series[label]=(t,y,f,p)
    pd.DataFrame(dict(frequency_hz=f,psd_nt2_hz=p)).to_csv(OUT/(label.lower().replace(' ','_')+'_psd.csv'),index=False)
    dt=s.t.diff().dropna()
    rows.append(dict(series=label,native_n=len(s),native_start_s=float(s.t.iloc[0]),native_end_s=float(s.t.iloc[-1]),
        native_mean_nt=float(s[col].mean()),native_sd_nt=float(s[col].std()),uniform_n=len(y),
        uniform_mean_nt=float(y.mean()),uniform_sd_nt=float(y.std(ddof=1)),max_gap_s=float(dt.max()),
        median_native_rate_hz=float(1/dt.median()),welch_segments=int(1+(len(y)-NPER)//(NPER//2))))
    df=f[1]-f[0];total=np.sum(p[f<=10])*df
    for lo,hi in [(0,.5),(.5,2),(2,10)]:
        mask=(f>=lo)&(f<hi if hi<10 else f<=hi);power=float(p[mask].sum()*df)
        bandrows.append(dict(series=label,low_hz=lo,high_hz=hi,power_nt2=power,rms_nt=np.sqrt(power),fraction_of_psd_0_to_10hz=power/total))

BLUE='#0072b2';ORANGE='#d55e00';GREY='#999999'
plt.rcParams.update({'font.family':'Helvetica','font.size':9,'axes.labelsize':10,'legend.fontsize':8,
    'axes.linewidth':.7,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
    'axes.grid':False,'legend.frameon':False,'svg.fonttype':'none','ps.fonttype':42})

def canvas():
    fig,ax=plt.subplots(figsize=(150/25.4,90/25.4));fig.subplots_adjust(left=.17,right=.97,bottom=.19,top=.96)
    return fig,ax

def save(fig,name):
    for ext in ['png','svg']:fig.savefig(OUT/f'{name}.{ext}',dpi=300)
    plt.close(fig)

fig,ax=canvas()
for label,col,ls in [('Uncalibrated flight',BLUE,'-'),('Calibrated flight',ORANGE,'--'),('Motors off',GREY,':')]:
    t,y,f,p=series[label];ok=(f>0)&(f<=10)
    ax.loglog(f[ok],p[ok],color=col,ls=ls,lw=1.1,label=label)
ax.set(xlim=(FS/NPER,10),xlabel='Frequency (Hz)',ylabel='Power spectral density (nT$^2$ Hz$^{-1}$)')
ax.legend(loc='upper right');save(fig,'01_power_spectral_density')

t,y,_,_=series['Calibrated flight'];filtered=[];curves={}
for cutoff in [.25,.5,1.]:
    z=lowpass(y,cutoff);curves[cutoff]=z
    filtered.append(dict(cutoff_hz=cutoff,full_interval_mean_nt=float(z.mean()),full_interval_sd_nt=float(z.std(ddof=1)),
        full_interval_mean_shift_nt=float(z.mean()-y.mean()),
        interior_mean_nt=float(z[(t>=t[0]+4)&(t<=t[-1]-4)].mean()),
        interior_sd_nt=float(z[(t>=t[0]+4)&(t<=t[-1]-4)].std(ddof=1))))
fig,ax=canvas()
ax.plot(high.t,high.corrected_total_nt,color='#b0b0b0',lw=.5,label='Native calibrated readings')
ax.plot(t,curves[.5],color=ORANGE,lw=1.2,label='0.5 Hz low-pass (offline)')
ax.set(xlim=(t[0],t[-1]),xlabel='Recording time (s)',ylabel='Corrected field (nT)')
ax.xaxis.set_minor_locator(AutoMinorLocator(2));ax.yaxis.set_minor_locator(AutoMinorLocator(2))
ax.ticklabel_format(axis='y',style='plain',useOffset=False);ax.legend(loc='upper right');save(fig,'02_low_pass_comparison')

pd.DataFrame(rows).to_csv(OUT/'series_statistics.csv',index=False)
pd.DataFrame(bandrows).to_csv(OUT/'spectral_band_power.csv',index=False)
pd.DataFrame(filtered).to_csv(OUT/'filter_sensitivity.csv',index=False)
export=pd.DataFrame(dict(t=t,uniform_calibrated_nt=y))
for cutoff,z in curves.items():export[f'low_pass_{cutoff}_hz_nt']=z
export.to_csv(OUT/'filtered_series.csv',index=False)
# Small numerical checks: known tone, PSD scaling, constant preservation, and non-identifiability.
kt=np.arange(0,40,1/FS);tone=50000+10*np.sin(2*np.pi*2*kt);ff,pp=spectrum(tone)
assert abs(ff[np.argmax(pp)]-2)<=FS/NPER
assert np.isclose(np.sum(pp)*(ff[1]-ff[0]),50,rtol=.02)
assert np.allclose(lowpass(np.full(880,41314.),.5),41314.,atol=1e-5)
assert np.allclose(spectrum(tone)[1],spectrum(tone+1000)[1],atol=1e-7)

summary=dict(flight=43,series=rows,band_power=bandrows,filters=filtered,
    method=dict(grid_hz=FS,uniform_interpolation='Linear interpolation of native irregular timestamps; no extrapolation; no gaps >0.04s bridged',
    welch_window='Hann',welch_segment_samples=NPER,welch_segment_seconds=NPER/FS,overlap_fraction=.5,
    bin_spacing_hz=FS/NPER,hann_enbw_hz=1.5*FS/NPER,mean_handling='Subtract global mean for PSD only; store means separately. No per-segment detrending.',
    displayed_band_hz=[FS/NPER,10],filter='Fourth-order Butterworth SOS, forward-backward, retains DC. 0.25/0.5/1Hz sensitivity; 0.5Hz is illustrative, not optimized.'),
    limitations=['PSD cannot separate Earth DC/slow spatial change from platform DC/slow drift.',
        'Flight and motors-off reference differ in height and position. Their means are not comparable field truth; their PSDs are not pure instrument-noise spectra.',
        'Only five overlapping Welch segments in the high-flight interval; nonstationary drift and broad uncertainty. No narrowband notch is justified from this record alone.',
        'Resampling attenuates high frequencies. Only ≤10Hz is displayed; this is not a calibrated physical noise floor or proof of a band limit.',
        'Native paired Nyquist is roughly20–23Hz. Above-band motor signals may be aliased; the logger does not establish an adequate anti-alias chain.',
        'Offline forward-backward filtering is noncausal and has edge effects. Filtering cannot remove unknown constant bias or certify absolute accuracy.'],
    source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),source=str(source),
    references=['https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.welch.html',
    'https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.sosfiltfilt.html'])
(OUT/'summary.json').write_text(json.dumps(summary,indent=2))
(OUT/'index.html').write_text('''<!doctype html><meta charset="utf-8"><title>Flight43 spectral check</title>
<style>body{max-width:850px;margin:25px auto;padding:20px;font:14px Helvetica,Arial;color:#000}img{width:100%;height:auto}p{line-height:1.5}a{color:#0072b2}</style>
<img src="01_power_spectral_density.png"><p>Flight43, 60–82s, compared with motors off at10–40s. Welch PSD after global mean removal; Hann6.4s segments,50% overlap,40Hz interpolated grid. Means remain separately recorded. No Earth-field reference is inferred.</p>
<img src="02_low_pass_comparison.png"><p>Illustrative0.5Hz offline low-pass retains the field level and slow changes; it cannot identify constant platform bias. See all three cutoff choices and sampling limitations in the data.</p>
<p><a href="summary.json">Methods, statistics and limits</a> · <a href="spectral_check.zip">Download figures and data</a> · <a href="../../../../investor_visuals/2026_12_01/index.html">Individual physics-style figures</a></p>''')
with zipfile.ZipFile(OUT/'spectral_check.zip','w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(OUT.iterdir()):
        if p.is_file() and p.suffix!='.zip':z.write(p,p.name)
    z.write(Path(__file__),Path(__file__).name)
print(json.dumps(summary,indent=2));print('PASS: known-tone peak and PSD integral, mean-offset invariance, DC-preserving filter, bounded sampling gaps.')
