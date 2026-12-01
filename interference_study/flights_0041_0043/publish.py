"""Figures, numerical cross-checks and a report for Flights43 then41."""
from pathlib import Path
import hashlib,json,zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator,ScalarFormatter

ROOT=Path(__file__).resolve().parent
CAL=ROOT.parent/'calibration_0038/results/revised_calibration'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                     'figure.facecolor':'#fbfaf7','axes.facecolor':'#fbfaf7','savefig.facecolor':'#fbfaf7'})

def save(fig,name):
    fig.savefig(ROOT/'figures'/f'{name}.png',dpi=180,bbox_inches='tight')
    fig.savefig(ROOT/'figures'/f'{name}.svg',bbox_inches='tight');plt.close(fig)

def plain(axes):
    for ax in np.ravel(axes):
        ax.grid(alpha=.2);fmt=ScalarFormatter(useOffset=False);fmt.set_scientific(False);ax.yaxis.set_major_formatter(fmt)

def high_zoom(d,s):
    n=s['flight'];r=s['highest_two_second_window'];a,b=r['start_s'],r['end_s'];window=d[d.t.between(a,b,inclusive='left')]
    context=d[d.t.between(max(s['airborne_span_s'][0],a-12),b+16)]
    fig,ax=plt.subplots(2,2,figsize=(13,7.5),layout='constrained')
    ax[0,0].plot(context.t,context.corrected_total_nt,c='#167f83',lw=.7)
    ax[0,0].axvspan(a,b,color='#d1a353',alpha=.3)
    ax[0,0].set(title='Corrected native readings around maximum height',xlabel='Recording time (s)',ylabel='Total field (nT)')
    ax[0,1].plot(window.t,window.corrected_total_nt,'.-',c='#167f83',ms=3,lw=.65)
    ax[0,1].axhline(r['mean_nt'],c='#777',ls='--',lw=.8)
    ax[0,1].set(title=f'{a:.0f}–{b:.0f} s · {r["height_m"]:.2f} m · {r["n"]} disjoint pairs',xlabel='Recording time (s)',ylabel='Total field (nT)')
    ax[0,1].set_xlim(a,b);ax[0,1].set_xticks(np.linspace(a,b,5));ax[0,1].ticklabel_format(axis='x',style='plain',useOffset=False)
    spread=max(75,4*r['sd_nt']);ax[0,1].set_ylim(r['mean_nt']-spread,r['mean_nt']+spread);ax[0,1].yaxis.set_major_locator(MultipleLocator(25))
    ax[1,0].plot(context.t,context.height_m,c='#a06c28',label='Projected vertical clearance')
    ax[1,0].plot(context.t,context.slant_m,c='#b9b2a2',lw=.6,label='Measured slant range')
    ax[1,0].axvspan(a,b,color='#d1a353',alpha=.3);ax[1,0].set(xlabel='Recording time (s)',ylabel='Range-derived height (m)',title='Altitude selects the interval; magnetic flatness does not')
    ax[1,0].legend(fontsize=8)
    ax[1,1].hist(window.corrected_total_nt,bins=13,color='#167f83',alpha=.75)
    ax[1,1].set(title=f'Mean {r["mean_nt"]:,.1f} nT · within-window SD {r["sd_nt"]:.1f} nT',xlabel='Corrected total field (nT)',ylabel='Native pairs')
    ax[1,1].ticklabel_format(axis='x',style='plain',useOffset=False)
    plain(ax)
    fig.suptitle(f'Flight {n}: highest two-second interval\nNarrow field spread; does not pass the strict quiet-hover criteria',fontsize=13)
    save(fig,f'flight_{n}_high_altitude_detail')

def height_comparison(data):
    fig,axes=plt.subplots(1,2,figsize=(12,5),layout='constrained')
    for ax,n in zip(axes,[43,41]):
        d=data[n];m=d.height_qualified_airborne
        sc=ax.scatter(d.loc[m,'height_m'],d.loc[m,'corrected_total_nt'],c=d.loc[m,'t'],s=3,cmap='viridis',alpha=.45,rasterized=True)
        fig.colorbar(sc,ax=ax,label='Recording time (s)',shrink=.8)
        ax.set(title=f'Flight {n}',xlabel='Projected vertical clearance (m)',ylabel='Corrected total field (nT)')
    plain(axes);fig.suptitle('Field changes with height, time and position are confounded — no altitude correction fitted',fontsize=14)
    save(fig,'height_field_association')

def flight41_stops(d):
    fig,axes=plt.subplots(3,1,figsize=(12,7.5),sharex=True,layout='constrained')
    axes[0].plot(d.t,d.corrected_total_nt/1000,c='#a5a5a5',lw=.7,label='Entire recording')
    axes[0].plot(d.t,np.where(d.height_m>=2,d.corrected_total_nt/1000,np.nan),c='#167f83',lw=.8,label='Valid height ≥2 m')
    axes[0].set_ylabel('Corrected total (µT)');axes[0].legend(fontsize=8,ncol=2)
    axes[1].plot(d.t,d.height_m,c='#a06c28',lw=.8);axes[1].set_ylabel('Vertical clearance (m)')
    axes[2].plot(d.t,d.discharge_a,c='#4a6d59',lw=.7);axes[2].set(xlabel='Recording time (s)',ylabel='Discharge (A)')
    for a,b in [(138.43,148.05),(256.65,263.73)]:
        for ax in axes:ax.axvspan(a,b,color='#d1a353',alpha=.25)
    plain(axes);fig.suptitle('Flight 41: user-confirmed landings — large near-ground changes are not representative of the higher flight',fontsize=13)
    save(fig,'flight_41_landings')

def main():
    data={n:pd.read_csv(ROOT/'results'/f'flight_{n}_native.csv') for n in [43,41]}
    summaries={n:json.loads((ROOT/'results'/f'flight_{n}_summary.json').read_text()) for n in [43,41]}
    inventory=json.loads((ROOT/'inventory.json').read_text())
    rows=[];checks=[]
    for n,d in data.items():
        s=summaries[n];p=ROOT/'input'/f'flight_{n:04}';m=json.loads((p/'meta.json').read_text());raw=pd.read_csv(p/'mmc5983.csv')
        k=len(raw)//2*2
        independent=raw.pol.to_numpy()[:k:2,None]*(raw[['x','y','z']].to_numpy()[:k:2]-raw[['x','y','z']].to_numpy()[1:k:2])*m['mmc5983']['nt_per_count']/2000
        assert np.allclose(independent,d[['bx_ut','by_ut','bz_ut']],atol=1e-10)
        v=d[['bx_ut','by_ut','bz_ut']].to_numpy()-np.array(json.loads((CAL/'model.json').read_text())['offset_ut'])
        mat=np.array(json.loads((CAL/'model.json').read_text())['matrix']);metric=mat.T@mat
        independent_total=np.sqrt(np.einsum('ni,ij,nj->n',v,metric,v))*1000
        error=float(np.max(abs(independent_total-d.corrected_total_nt)))
        assert error<1e-7 and d.t.is_monotonic_increasing
        assert s['raw_sequence_gaps']==0 and s['polarity_violations']==0
        assert not pd.read_csv(ROOT/'results'/f'flight_{n}_quiet_selection.csv').accepted.any()
        checks.append(dict(flight=n,raw_pair_reconstruction='PASS',quadratic_form_total_check_max_nt=error,
                           native_pairs=len(d),raw_samples_used=k,raw_sequence='PASS',polarity='PASS',
                           no_added_magnetic_filtering=True,quiet_selection_independent_of_magnetics=True))
        high_zoom(d,s)
        bands=pd.read_csv(ROOT/'results'/f'flight_{n}_height_bands.csv')
        rows.extend(bands.to_dict('records'))
    height_comparison(data);flight41_stops(data[41])
    comparison=pd.DataFrame(rows);comparison.to_csv(ROOT/'results/comparison.csv',index=False)
    (ROOT/'results/verification.json').write_text(json.dumps(checks,indent=2))
    (ROOT/'user_confirmations.json').write_text(json.dumps(dict(hardware='Nothing changed from Flights37–39.',
         flight41_pauses='User confirmed landing at the low-current pauses around138–148s and257–264s.',
         date='2026-12-01'),indent=2))
    for s in summaries.values():s['user_confirmations_file']='../user_confirmations.json'
    for n,s in summaries.items():(ROOT/'results'/f'flight_{n}_summary.json').write_text(json.dumps(s,indent=2))
    highrows=[]
    for n,s in summaries.items():
        r=s['highest_two_second_window'];highrows.append(dict(flight=n,start_s=r['start_s'],end_s=r['end_s'],height_m=r['height_m'],n=r['n'],
            mean_nt=r['mean_nt'],observed_sd_nt=r['sd_nt'],local_mean_interval_low_nt=r['local_mean_boot_low_nt'],local_mean_interval_high_nt=r['local_mean_boot_high_nt'],
            conditional_calibration_low_nt=r['calibration_model_low_nt'],conditional_calibration_high_nt=r['calibration_model_high_nt'],strict_quiet_pass=False))
    highest=pd.DataFrame(highrows);highest.to_csv(ROOT/'results/highest_intervals.csv',index=False)
    def table(d):return d.to_html(index=False,border=0,float_format=lambda x:f'{x:,.2f}')
    def pic(name,title):return f'<section><h2>{title}</h2><a href="figures/{name}.png"><img src="figures/{name}.png" alt="{title}"></a></section>'
    c43=summaries[43];c41=summaries[41]
    head=pd.DataFrame([dict(flight=n,record_seconds=s['record_duration_s'],native_pairs=s['disjoint_pairs'],
        valid_range_peak_m=s['lidar_max_slant_m'],raw_airborne_sd_nt=s['airborne_raw']['sd_nt'],corrected_airborne_sd_nt=s['airborne_corrected']['sd_nt'],
        corrected_mean_nt=s['airborne_corrected']['mean_nt'],quiet_2s_windows=s['quiet_windows']) for n,s in summaries.items()])
    report=f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Flights43 and41 — 1 December 2026</title><style>
body{{background:#fbfaf7;color:#24344a;font:16px/1.6 system-ui,sans-serif;margin:0}}main{{max-width:1200px;margin:auto;padding:35px 25px}}h1{{font-size:36px}}h2{{margin-top:35px}}img{{width:100%;height:auto}}table{{border-collapse:collapse;display:block;overflow:auto;font-size:13px}}td,th{{border-bottom:1px solid #d5d9d7;padding:8px 11px;white-space:nowrap;text-align:left}}th{{background:#eef2ef}}a{{color:#167f83}}.callout{{border-left:5px solid #167f83;background:#edf2ee;padding:16px 20px}}.small{{font-size:13px;color:#586576}}section{{border-top:1px solid #d5d9d7;margin-top:30px}}</style><main>
<p class="small">New real-flight data · analysed Flight43 first, then Flight41 · 1 December 2026</p><h1>Higher-flight readings are substantially steadier than the near-ground transitions</h1>
<div class="callout"><b>Flight43:</b> valid lidar peak 6.23m; highest two-second median vertical clearance 6.03m. At72–74s, corrected mean 41,315.0nT and observed SD22.6nT. Across all height≥4m samples, mean41,274.2nT and SD61.1nT over41.0s of samples. <b>Flight41:</b> longer318s recording, peak3.40m; across height≥2m, mean41,315.0nT and SD125.1nT over151.8s. Neither flight contains a two-second window passing the unchanged strict quiet-hover tests.</div>
<p>The user confirmed unchanged sensor/mount/wiring and confirmed the two Flight41 landing pauses. The revised Flight38 static ellipsoid calibration is applied unchanged, with no refit, no added magnetic smoothing, no current subtraction and no altitude-to-Z correction. All field levels retain the original nominal-gain convention; absolute accuracy is unverified.</p>
<p><a href="#results">Tables</a> · <a href="#methods">Method and limitations</a> · <a href="review_bundle.zip">Download review bundle</a> · <a href="results/comparison.csv">Height-band results</a> · <a href="results/highest_intervals.csv">Highest-interval results</a></p>
{pic('flight_43_overview','Flight43 — raw/corrected field, height, attitude and current')}
<p>The broad powered envelope is about51–202s. Statistics labelled airborne require armed, discharge&gt;12A and valid projected lidar height≥0.5m. The gray trace retains powered near-ground transitions; it is not hidden or treated as ordinary airborne sensor noise. The gold band marks the highest median-height two-second interval.</p>
{pic('flight_43_high_altitude_detail','Flight43 — highest interval in full nT values')}
<p>Selection uses height, not magnetic flatness. At72–74s, height P90−P10 is0.145m; roll/pitch SD2.14°/2.23° and yaw SD2.96°. These fail the earlier0.08m height and1.5°/2° attitude thresholds. The narrow field distribution is encouraging repeatability during choppy motion, not a certified quiet hover or intrinsic sensor-noise measurement.</p>
{pic('flight_43_highest_windows','Flight43 — four highest two-second intervals and distributions')}
{pic('flight_41_overview','Flight41 — longer recording, with multiple takeoff/landing transitions')}
{pic('flight_41_landings','Flight41 — landing pauses explain why the whole-session spread is misleading')}
<p>The user confirmed landings during the low-current pauses around138–148s and257–264s. Corrected motors-off means during those pauses are approximately36.72µT and36.31µT; initial/final low-current means are45.75µT and46.67µT. These changes cannot be labelled pure motor interference: height, position, nearby magnetic material, attitude and operating state change together. Stable near-ground values are not automatically valid readings of the undisturbed regional field.</p>
<p>Across the broad powered envelope, Flight41 corrected SD is1,106nT. Requiring valid height≥0.5m reduces it to496nT; height≥2m gives125nT. These are explicitly different selections, not an extra correction or a removal of inconvenient samples based on magnetic values. All native points are retained in the CSV.</p>
{pic('flight_41_high_altitude_detail','Flight41 — highest interval in full nT values')}
<p>At172–174s, median height3.356m, mean41,167.6nT, SD28.9nT. It fails strict quiet criteria: gyro RMS17.7°/s, roll SD2.11°, pitch SD1.86°, height P90−P10 0.101m.</p>
{pic('flight_41_highest_windows','Flight41 — four highest two-second intervals and distributions')}
{pic('height_field_association','Field versus height — association, not an identified altitude correction')}
<section id="results"><h2>Recording and airborne comparison</h2><p>Airborne statistics below require valid projected height≥0.5m, armed and current&gt;12A inside the height-inferred flight envelope. Sample SD, not standard error.</p>{table(head)}
<h2>All height-band selections</h2><p>Thresholds are geometric and independent of magnetics. Bands overlap. Sample-equivalent duration sums native sample intervals; the samples may be discontinuous and are not independent draws.</p>{table(comparison[['flight','selection','n','sample_equivalent_duration_s','mean_nt','sd_nt','raw_sd_nt']])}
<h2>Highest-interval uncertainty</h2><p>Observed SD measures within-window variation. Local mean intervals use0.25/0.5s moving-block bootstraps of a two-second window and are descriptive. Calibration intervals come from the saved6/12s Flight38 block-bootstrap refits. Neither is total field accuracy; the two uncertainty sources are not combined into a certified interval.</p>{table(highest)}
<p>For Flight43, the calibration-only sensitivity range for the highest-window mean is approximately40.939–42.256µT, far wider than the22.6nT short-term SD. Unknown gain, model bias, spatial field changes and transfer/thermal effects remain outside that interval.</p></section>
<section id="methods"><h2>Acquisition and timing</h2><p>No raw sequence gaps or polarity violations were found. Flight43 has20,217 raw readings →10,108 disjoint pairs, one unused final reading; Flight41 has27,056 →13,528 pairs. Median native pair rates are41.55Hz and41.18Hz. Raw SET/RESET reconstruction and an independent quadratic-form calculation of corrected magnitude agree to numerical precision.</p>
<p>Autopilot boot timestamps are mapped to Pi monotonic time using low-round-trip-time robust affine fits to TIMESYNC responses. Fit P90 residuals: Flight43 {c43['clock']['robust_fit_residual_p90_ms']:.3f}ms; Flight41 {c41['clock']['robust_fit_residual_p90_ms']:.3f}ms. These are fit residuals, not a guarantee of absolute timestamp accuracy. Long interpolation gaps are rejected. INA discharge sign is inverted from the chip's negative raw discharge reading; its acquisition-centre offset uses metadata.</p>
<p>Lidar samples require the advertised range bounds and downward orientation25. Signal quality0 is unknown/unset, not an automatic invalid measurement. Vertical clearance is slant range×cos(roll)×cos(pitch), assuming locally level ground. This is rangefinder clearance, without a boom lever-arm correction; it is not exact magnetometer height. Barometric relative height is plotted independently and can drift. <a href="https://mavlink.io/en/services/timesync.html">TIMESYNC reference</a>; <a href="https://mavlink.io/en/messages/common.html#DISTANCE_SENSOR">range message reference</a>.</p>
<h2>Quiet selection</h2><p>Fixed disjoint2s windows: ≥65 native pairs, gyro RMS≤15°/s, roll/pitch SD≤1.5°, yaw SD≤2°, discharge-current SD≤0.55A, ≥80% valid downward range, height P90−P10≤0.08m, median height≥0.25m, armed and mean discharge&gt;12A. Neither flight passes all conditions. No thresholds were relaxed to create quiet windows. Highest windows are separately labelled and selected only by median height.</p>
<h2>GPS and interpretation</h2><p>Both logs have fresh GPS observations at about5Hz after deduplication of repeated receiver timestamps. Flight43 reports3D fix; Flight41 reports3D/DGPS fixes, not RTK. Median reported horizontal uncertainty is about1.32m. The within-flight horizontal variation is only a few metres and is not well separated from that uncertainty. GNSS is useful as a motion reference but does not establish a clean magnetic field at each sample.</p>
<p>Sensor temperature spans23.4–27.4°C in Flight43 and27.4–28.2°C in Flight41. The logger's120s readiness threshold is a configured warning, not an independently demonstrated sensor settling specification. No temperature correction is fitted. Higher-altitude scatter is lower, but altitude, time, current and horizontal position are confounded. These results do not justify treating61nT or125nT as pure sensor error or immediately substituting them into the navigation simulation.</p>
<h2>Flight42</h2><p>Inventoried only, following the requested priority:204.3s recording,17,553 raw readings, no sequence gaps, maximum valid slant range3.79m. Metadata says incomplete close. Detailed correction and phase analysis have not been performed in this pass.</p>
<h2>Files</h2><p><a href="results/flight_43_native.csv">Flight43 native data</a> · <a href="results/flight_41_native.csv">Flight41 native data</a> · <a href="results/flight_43_summary.json">Flight43 summary</a> · <a href="results/flight_41_summary.json">Flight41 summary</a> · <a href="results/flight_43_quiet_selection.csv">Flight43 quiet tests</a> · <a href="results/flight_41_quiet_selection.csv">Flight41 quiet tests</a> · <a href="results/verification.json">Numerical checks</a> · <a href="inventory.json">Archive inventory/hashes</a> · <a href="provenance.json">Source provenance</a> · <a href="README.txt">Reproduction</a></p></section></main></html>'''
    (ROOT/'report.html').write_text(report)
    (ROOT/'README.txt').write_text('Flights43 then41, 1 Dec2026. Original ZIPs in Downloads unchanged; CSV/log/metadata snapshots in input/. Calibration remains the fixed revised Flight38 model. User confirmed unchanged hardware and Flight41 landings.\n\nReproduce using /Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python with MPLCONFIGDIR=/private/tmp/magnav_mpl and OPENBLAS_NUM_THREADS=1:\n  analyze.py 43\n  analyze.py 41\n  publish.py\n\nFlight42 was inventoried only. No additional magnetic filtering, refit, current subtraction or altitude-to-Z subtraction. Quiet thresholds all unchanged: zero windows pass. Highest-window results are not quiet-hover claims. Source hashes and limitations are in report.html. Review ZIP excludes raw input snapshots and per-sample range CSVs; these remain in the workspace.\n')
    sources=[ROOT/'analyze.py',ROOT/'publish.py',CAL/'model.json',CAL/'bootstrap_parameters.npz']
    sources.extend(p for p in (ROOT/'input').rglob('*') if p.is_file())
    (ROOT/'provenance.json').write_text(json.dumps({str(p.resolve()):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},indent=2))
    with zipfile.ZipFile(ROOT/'review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in [ROOT/'report.html',ROOT/'README.txt',ROOT/'analyze.py',ROOT/'publish.py',ROOT/'inventory.json',ROOT/'provenance.json',ROOT/'user_confirmations.json',*sorted((ROOT/'figures').glob('*')),*sorted((ROOT/'results').glob('*'))]:
            if p.name.endswith('_range_samples.csv'):continue
            z.write(p,p.relative_to(ROOT))
    print(head.round(2).to_string(index=False));print(highest.round(2).to_string(index=False));print('Published',ROOT/'report.html')

if __name__=='__main__':main()
