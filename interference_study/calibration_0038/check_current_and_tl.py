"""Audit actual Flight38 current against airborne loads and the existing TL comparison."""
from pathlib import Path
import hashlib,json,zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator,MultipleLocator

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results/current_and_tl_audit';OUT.mkdir(exist_ok=True)
F=ROOT.parent/'flights_0041_0043/results'
source=ROOT/'results/revised_calibration/flight_38_corrected_native.csv'
d=pd.read_csv(source);rawsource=ROOT/'input/flight_0038/ina260.csv';raw=pd.read_csv(rawsource)
md=json.loads((ROOT/'input/flight_0038/meta.json').read_text())
origin=float(np.median(d.t_mono-d.t));delay=md['ina260']['current_mid_before_ready_s']
raw['recording_time_s']=raw.t_mono-delay-origin
raw['discharge_a']=-raw.current_a
rate=np.degrees(np.linalg.norm(d[['p','q','r']],axis=1));mask=(d.t>=2)&(d.t<124.5)&(rate<60)
assert mask.sum()==5300 and raw.loc[raw.recording_time_s.between(2,124.5,inclusive='left'),'current_a'].median()<0

def describe(values):
    v=values.dropna();return dict(n=len(v),median_a=float(v.median()),mean_a=float(v.mean()),
        sd_a=float(v.std()),p05_a=float(v.quantile(.05)),p95_a=float(v.quantile(.95)),min_a=float(v.min()),max_a=float(v.max()))
rows=[dict(flight=38,phase='Exact static-calibration sample mask:2–124.5s,gyro<60deg/s',**describe(d.loc[mask,'ina_a']))]
selected=raw[raw.recording_time_s.between(2,124.5,inclusive='left')].copy()
rawstats=describe(selected.discharge_a)
for n in [41,42,43]:
    v=pd.read_csv(F/f'flight_{n}_native.csv')
    rows.append(dict(flight=n,phase='Qualified airborne:armed,current>12A,projected height>=0.5m',**describe(v.loc[v.height_qualified_airborne,'discharge_a'])))
current=pd.DataFrame(rows);current.to_csv(OUT/'current_comparison.csv',index=False)
selected.to_csv(OUT/'flight38_raw_current_calibration_time_interval.csv',index=False)
old=ROOT/'results/transfer_variation.csv';oldmetrics=pd.read_csv(old)
comparison=oldmetrics[(oldmetrics.phase=='airborne')&oldmetrics.model.isin(['ellipsoid','TL_static_eddy'])].copy()
comparison['sd_nt']=comparison.std_ut*1000
comparison[['flight','model','n','sd_nt']].to_csv(OUT/'earlier_tl_comparison.csv',index=False)
# This records an existing experiment; no new TL model or absolute field is fitted.
plt.rcParams.update({'font.family':'Helvetica','font.size':9,'axes.labelsize':10,'axes.linewidth':.7,
    'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
    'legend.frameon':False,'legend.fontsize':8.5,'svg.fonttype':'none'})
fig,ax=plt.subplots(figsize=(150/25.4,90/25.4));fig.subplots_adjust(left=.14,right=.97,bottom=.19,top=.96)
ax.plot(selected.recording_time_s,selected.discharge_a,color='#0072b2',lw=.4,label='Raw INA260 (discharge positive)')
ax.axhline(rows[0]['median_a'],c='#d55e00',ls='--',lw=1,label='Calibration-sample median:1.40A')
ax.set(xlabel='Flight38 recording time (s)',ylabel='Battery discharge current (A)',xlim=(2,124.5),ylim=(0,2.5))
ax.xaxis.set_minor_locator(AutoMinorLocator(2));ax.yaxis.set_minor_locator(AutoMinorLocator(2));ax.yaxis.set_major_locator(MultipleLocator(.5))
ax.tick_params(which='minor',top=True,right=True);ax.legend(loc='upper left')
for ext in ['png','svg']:fig.savefig(OUT/f'flight38_measured_current.{ext}',dpi=300)
plt.close(fig)
summary=dict(current=rows,raw_current_time_interval=rawstats,
    sign='Raw INA260 discharge is negative due to reversed wiring; multiply by−1. Correct current midpoint using metadata delay.',
    current_time_midpoint_correction_s=delay,
    median_current_ratio_f43_over_cal38=rows[-1]['median_a']/rows[0]['median_a'],
    props_off_operation='All selected Flight38 magnetometer samples have armed=1; motor PWM commands vary. Commanded motor PWM is not measured propulsive load or current.',
    tl_trial=dict(status='Existing earlier candidate, not a new fit or validated field accuracy',
        calibration_interval_s=[5,130],revised_static_calibration_interval_s=[2,124.5],
        processing='Both compared candidates use the same40Hz interpolation,8Hz low-pass and20Hz decimation; same airborne evaluation masks.',
        model='Three permanent, five trace-free induced and eight derivative-product terms:16 retained terms after removing two redundant directions from the usual18-term basis. Dynamic terms do not measure motor-load current.',
        calibration_band_hz=[.1,.9],penalty='Ridge selected only by blocked Flight38 validation',
        result='Candidate including eddy terms did not outperform the static ellipsoid on either Flight37 or Flight39 airborne standard deviation. Scatter is not independent-reference error.'),
    source_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [source,rawsource,old]})
(OUT/'summary.json').write_text(json.dumps(summary,indent=2))
ctable=current[['flight','median_a','p05_a','p95_a']].round(2).to_html(index=False)
ttable=comparison.pivot(index='flight',columns='model',values='sd_nt').round(0).to_html()
(OUT/'index.html').write_text(f'''<!doctype html><meta charset="utf-8"><title>Flight38 current and TL audit</title>
<style>body{{font:14px Helvetica,Arial;max-width:900px;margin:25px auto;padding:20px}}img{{width:100%}}td,th{{padding:8px;text-align:left}}a{{color:#0072b2}}</style>
<p>Flight38 measured current,2–124.5s. Raw INA260 readings are sign-corrected for reversed wiring; the exact calibration mask additionally excludes gyro magnitude≥60°/s.</p>
<img src="flight38_measured_current.png"><p>Current comparison:median and5th–95th percentiles in amperes.</p>{ctable}
<p>Earlier matched-processing TL experiment:airborne sample standard deviation(nT). Both models trained only on Flight38,5–130s. These are earlier candidates, not the revised native-rate calibration or a new full-TL fit.</p>{ttable}
<p>The TL candidate includes permanent,induced andeddy-current terms. It cannot learn a20A load response from a1.4A calibration. Total battery current also does not identify each motor's contribution.</p>
<p><a href="summary.json">Methods and provenance</a> · <a href="current_comparison.csv">Current data</a> · <a href="earlier_tl_comparison.csv">Earlier TL comparison</a> · <a href="current_and_tl_audit.zip">Download</a></p>''')
with zipfile.ZipFile(OUT/'current_and_tl_audit.zip','w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(OUT.iterdir()):
        if p.is_file() and p.suffix!='.zip':z.write(p,p.name)
    z.write(Path(__file__),Path(__file__).name)
assert (d.loc[mask,'armed']==1).all()
assert set(comparison.flight)=={37,39} and len(comparison)==4
print(current[['flight','median_a','p05_a','p95_a']].to_string(index=False))
print(comparison[['flight','model','sd_nt']].to_string(index=False))
print('PASS: exact5300sample calibration mask,current sign,armed state,matched TL comparison; no new calibration fitted.')
