"""Uncalibrated sensor readings in height-ranked, independently motion-selected windows."""
from pathlib import Path
import hashlib,json,zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator,FuncFormatter,MultipleLocator

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results/raw_high_segments';OUT.mkdir(exist_ok=True)
source=ROOT/'results/flight_43_native.csv';d=pd.read_csv(source)
wsource=ROOT/'results/gps_comparison/selected_windows.csv';w=pd.read_csv(wsource)
w=w[w.flight==43].sort_values('height_m',ascending=False).head(3)
rawpath=ROOT/'input/flight_0043/mmc5983.csv';raw=pd.read_csv(rawpath)
settings=json.loads((ROOT/'input/flight_0043/meta.json').read_text())['mmc5983']
used=len(raw)//2*2;v=raw[['x','y','z']].to_numpy()[:used]
signed=raw.pol.to_numpy()[:used,None]*(v-settings['null_count'])*settings['nt_per_count']
paired=(signed[::2]+signed[1::2])/2
# Reconstruct sensor values directly from the ADC log; no Flight38 model is loaded.
assert np.allclose(paired,d[['bx_ut','by_ut','bz_ut']].to_numpy()*1000,atol=1e-8,rtol=0)
assert np.allclose(np.linalg.norm(paired,axis=1),d.raw_total_nt,atol=1e-8,rtol=0)
assert np.all(raw.pol.to_numpy()[:used:2]*raw.pol.to_numpy()[1:used:2]==-1)
plt.rcParams.update({'font.family':'Helvetica','font.size':9,'axes.labelsize':10,
    'xtick.labelsize':8.5,'ytick.labelsize':8.5,'legend.fontsize':8.5,
    'axes.linewidth':.7,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
    'axes.grid':False,'legend.frameon':False,'svg.fonttype':'none','ps.fonttype':42})
BLUE='#0072b2'
files=[];windows=[];kept=[];rawkept=[]
def canvas():
    f,ax=plt.subplots(figsize=(150/25.4,90/25.4));f.subplots_adjust(left=.17,right=.97,bottom=.19,top=.96)
    ax.xaxis.set_minor_locator(AutoMinorLocator(2));ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(which='minor',top=True,right=True)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:.0f}'))
    return f,ax

def save(f,name):
    for ext in ['png','svg']:
        p=OUT/f'{name}.{ext}';f.savefig(p,dpi=300);files.append(p)
    plt.close(f)

for r in w.itertuples():
    s=d[(d.t>=r.start_s)&(d.t<r.end_s)].copy()
    indices=s.index.to_numpy();adcindices=np.ravel(np.column_stack([2*indices,2*indices+1]))
    adc=raw.iloc[adcindices].copy();adc['paired_window_start_s']=r.start_s
    rawkept.append(adc)
    s['selected_window_start_s']=r.start_s
    s['bx_nt']=s.bx_ut*1000;s['by_nt']=s.by_ut*1000;s['bz_nt']=s.bz_ut*1000
    # Export only uncalibrated magnetic values with supporting selection diagnostics.
    kept.append(s[['t','t_mono','bx_nt','by_nt','bz_nt','raw_total_nt','height_m','gyro_norm_deg_s',
        'roll_deg','pitch_deg','yaw_deg','discharge_a','gps_speed_m_s','selected_window_start_s']])
    row=dict(start_s=r.start_s,end_s=r.end_s,n=len(s),height_m=r.height_m,gyro_rms_deg_s=r.gyro_rms_deg_s,
        roll_sd_deg=r.roll_sd_deg,pitch_sd_deg=r.pitch_sd_deg,yaw_sd_deg=r.yaw_sd_deg,
        height_p90_p10_m=r.height_p90_p10_m,current_sd_a=r.current_sd_a,
        original_strict=bool(r.original_strict),raw_mean_nt=float(s.raw_total_nt.mean()),raw_sd_nt=float(s.raw_total_nt.std()),
        raw_min_nt=float(s.raw_total_nt.min()),raw_max_nt=float(s.raw_total_nt.max()))
    windows.append(row)
    fig,ax=canvas()
    ax.plot(s.t,s.raw_total_nt,'.-',ms=2.6,lw=.65,color=BLUE,
        label=f'Uncalibrated magnitude (n = {len(s)})')
    ax.set(xlim=(r.start_s,r.end_s),xlabel='Recording time (s)',ylabel='Uncalibrated total field (nT)')
    ax.xaxis.set_major_locator(MultipleLocator(.5));ax.legend(loc='best')
    save(fig,f'raw_total_{r.start_s:.0f}_{r.end_s:.0f}')

selected=pd.concat(kept).sort_values('t');selected.to_csv(OUT/'uncalibrated_native_pairs.csv',index=False)
pd.concat(rawkept).sort_values('seq').to_csv(OUT/'original_adc_readings.csv',index=False)
pd.DataFrame(windows).to_csv(OUT/'window_statistics.csv',index=False)
for axis in ['x','y','z']:
    fig,ax=canvas()
    for r in w.sort_values('start_s').itertuples():
        s=selected[selected.selected_window_start_s==r.start_s]
        ax.plot(s.t,s[f'b{axis}_nt'],'.-',ms=2.4,lw=.65,color=BLUE)
    ax.set(xlabel='Recording time (s)',ylabel=f'Uncalibrated B{axis} (nT)',xlim=(65.5,80.5))
    ax.xaxis.set_major_locator(MultipleLocator(2))
    save(fig,f'raw_component_{axis}')
summary=dict(flight=43,recording='Most recent available archive, downloaded 1December2026; no newer flight found on2December2026.',
    selection='Three highest median-height windows from the existing relaxed-motion selection. No magnetic values enter selection or height ranking.',
    strict_quiet_windows=0,windows=windows,
    raw_definition='Native, non-overlapping SET/RESET pairs, converted from counts to nT. Hardware polarity pairing only; no Flight38 ellipsoid, smoothing, Fourier filter, resampling, detrending or per-window recentering.',
    adc_definition='Original unchanged count, polarity and timestamp rows for both members of each selected pair.',
    frame='Sensor body axes; component changes include drone attitude changes.',
    caveat='Lower motion is relative; gyro RMS is still13–15deg/s and these windows are not strict quiet-flight or independently verified Earth field readings.',
    source_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [source,wsource,rawpath]})
(OUT/'summary.json').write_text(json.dumps(summary,indent=2))
content=''
for r in windows:
    name=f'raw_total_{r["start_s"]:.0f}_{r["end_s"]:.0f}'
    content+=f'<figure><a href="{name}.svg"><img src="{name}.png"></a><figcaption>{r["start_s"]:.0f}–{r["end_s"]:.0f}s · median height {r["height_m"]:.2f}m · gyro RMS {r["gyro_rms_deg_s"]:.1f}°/s · raw mean {r["raw_mean_nt"]:.0f}nT · SD {r["raw_sd_nt"]:.0f}nT.</figcaption></figure>'
for axis in ['x','y','z']:
    content+=f'<figure><a href="raw_component_{axis}.svg"><img src="raw_component_{axis}.png"></a><figcaption>Sensor {axis.upper()} component, same three selected windows; gaps are retained.</figcaption></figure>'
(OUT/'index.html').write_text(f'''<!doctype html><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Flight43 raw high-flight readings</title>
<style>body{{font:14px Helvetica,Arial;color:#000;max-width:850px;margin:25px auto;padding:20px}}figure{{margin:24px 0 40px}}img{{width:100%;height:auto}}figcaption,p{{line-height:1.5}}a{{color:#0072b2}}</style>
<p>Flight43 · most recent available recording. Uncalibrated SET/RESET pairs. No smoothing, calibration or detrending. Windows are lower-motion candidates, not strict quiet flight.</p>{content}
<p><a href="uncalibrated_native_pairs.csv">Uncalibrated XYZ and total</a> · <a href="original_adc_readings.csv">Original ADC counts</a> · <a href="window_statistics.csv">Selection and statistics</a> · <a href="summary.json">Methods</a> · <a href="raw_high_segments.zip">Download all</a></p>''')
with zipfile.ZipFile(OUT/'raw_high_segments.zip','w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(OUT.iterdir()):
        if p.is_file() and p.suffix!='.zip':z.write(p,p.name)
    z.write(Path(__file__),Path(__file__).name)
assert len(selected)==252 and len(pd.concat(rawkept))==504
assert all(not r['original_strict'] for r in windows)
assert selected.t.is_monotonic_increasing
print(json.dumps(windows,indent=2));print('PASS: direct ADC reconstruction, 252 native pairs /504 unchanged ADC records, no magnetic selection or calibration.')
