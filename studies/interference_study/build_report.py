"""Build a standalone Flight 35 report from measured analysis outputs."""
import base64
import html
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'


def image(name,alt):
    data=base64.b64encode((OUT/name).read_bytes()).decode()
    return f'<img src="data:image/png;base64,{data}" alt="{html.escape(alt)}">'


def main():
    a=json.loads((OUT/'audit.json').read_text())
    diag=json.loads((OUT/'diagnostics.json').read_text())
    cv=pd.read_csv(OUT/'blocked_cv.csv')
    pcv=pd.read_csv(OUT/'physical_model_cv.csv')
    summary=a['model_comparison']
    physical=pcv.groupby('model').rms_xy_nt.apply(lambda x:np.sqrt(np.mean(x*x)))
    pivot=cv.pivot(index='fold',columns='model',values='rms_xy_nt')
    benefits=100*(1-pivot.attitude_current_pwm/pivot.attitude)
    fig,ax=plt.subplots(1,2,figsize=(11,4),constrained_layout=True)
    labels=['Attitude','+ current','+ PWM','+ both']
    names=['attitude','attitude_current','attitude_pwm','attitude_current_pwm']
    values=[summary[n]['oof_rms_xy_nt'] for n in names]
    bars=ax[0].bar(labels,values,color=['#304c70','#789eb8','#789eb8','#c89550'])
    ax[0].bar_label(bars,fmt='%.1f',padding=3);ax[0].set_ylim(0,270)
    ax[0].set_ylabel('Held-out component RMS (nT)');ax[0].set_title('Electrical features add little')
    ax[1].bar(['20–32','32–44','44–56','56–68','68–80'],benefits,color=['#497f78' if b>0 else '#b85d54' for b in benefits])
    ax[1].axhline(0,color='#333',lw=.7);ax[1].set_xlabel('Held-out session interval (s)')
    ax[1].set_ylabel('RMS improvement vs attitude (%)');ax[1].set_title('Benefit changes across time blocks')
    fig.savefig(OUT/'comparison.png',dpi=160);plt.close(fig)
    rows=''.join(f'<tr><td>{label}</td><td>{summary[n]["oof_rms_xy_nt"]:.1f}</td><td>{summary[n]["rms_improvement_vs_attitude_pct"]:.2f}%</td></tr>' for label,n in zip(labels,names))
    prows=''.join(f'<tr><td>{label}</td><td>{physical[n]:.1f}</td></tr>' for label,n in [('Rigid attitude','rigid'),('Rigid + current','rigid_current'),('Rigid + current + PWM','rigid_current_pwm')])
    freq=pd.read_csv(OUT/'frequency_sensitivity.csv')
    freqagg=freq.groupby(['band','model']).rms_xy_nt.apply(lambda x:np.sqrt(np.mean(x*x))).unstack()
    frows=''.join(f'<tr><td>{band}</td><td>{v.attitude:.1f}</td><td>{v.attitude_current_pwm:.1f}</td></tr>' for band,v in freqagg.iterrows())
    rigid=diag['rigid_orientation_hypothesis']
    text=f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Flight 35 — two-axis magnetic interference study</title>
<style>body{{font:17px/1.6 system-ui,sans-serif;color:#233348;background:#f6f8fa;margin:0}}main{{max-width:1050px;margin:40px auto;background:white;padding:40px;border-radius:12px}}h1{{font-size:34px;line-height:1.2}}h2{{font-size:24px;margin-top:38px}}p{{max-width:90ch}}.tag{{color:#52677c;font-size:14px}}.finding{{border-left:5px solid #c89550;background:#faf4e9;padding:16px 22px}}img{{width:100%;height:auto;margin:14px 0}}table{{border-collapse:collapse;width:100%;margin:18px 0}}th,td{{text-align:left;padding:10px;border-bottom:1px solid #d9e0e7}}th{{background:#edf2f6}}code,pre{{font-size:14px;background:#edf2f6}}pre{{padding:16px;overflow:auto}}li{{margin:8px 0}}a{{color:#235b8b}}small{{color:#52677c}}@media(max-width:700px){{main{{margin:0;padding:20px}}}}</style>
<main><div class="tag">29 November 2026 · Flight 35 only · Offline exploratory analysis</div>
<h1>What Flight 35 supports—and what it does not</h1>
<div class="finding"><strong>No electrical correction is accepted for operational use.</strong> Attitude predicts much of the measured X/Y variation. Adding current and PWM contrasts changes held-out error by only {summary['attitude_current_pwm']['rms_improvement_vs_attitude_pct']:.2f}% in the flexible model, and worsens the rigid model. The analysis produces reproducible diagnostics and explicitly experimental correction candidates, without claiming a clean Earth field.</div>
<p>Only Flight 35 enters every fit, coefficient, spectrum and test below. Flights 31–34 supply no samples, coefficients, axis calibration, lag or boom-resonance estimates. Original logs are read only; their SHA-256 hashes are in <code>results/audit.json</code>.</p>
{image('comparison.png','Held-out model errors and per-block correction benefits')}
<h2>The measurement we actually have</h2>
<p>The RM3100 provides two sequentially measured, subsequently aligned coil components. The quantity Bxy = √(Bx² + By²) is a planar magnitude, not total field. No zero-valued or reconstructed Z is inserted. Even level-yaw invariance of Bxy requires calibrated axes and offsets; raw gain-only measurements need not satisfy it.</p>
<p>The working model is <code>bxy-vector(t) = ambient projection + fixed sensor/airframe bias + current coupling + motor-command coupling + unmodelled signal</code>. The two components are fitted together where physical constraints are imposed, and separately in the empirical sensitivity model. Tilt, heading, boom deflection and electrical interference can all change these measurements. There is no independent clean field reference or valid GPS position to separate all those effects.</p>
<h2>Data checks and interval choice</h2>
<ul><li>{a['rows']:,} aligned RM samples spanning {a['duration_s']:.3f} s. Raw RM and INA sequences have no sequence-number gaps. Arming is at {a['armed_edges'][0]['t']:.3f} s and disarming at {a['armed_edges'][1]['t']:.3f} s; the actual pre-arm magnetic record is only 2.4 s.</li>
<li>The identification/evaluation interval is 20–80 s: after the ground ramp and initial lift, before the landing current collapse. Current there is {diag['hover_current_mean_a']:.2f} ± {diag['hover_current_std_a']:.2f} A (sample standard deviation). This small fluctuation range does not support extrapolating a ripple coefficient from zero current to 20 A.</li>
<li>The raw INA discharge sign is reversed once for checking against the positive-discharge export. There are {a['negative_current']['raw_samples']} genuinely signed reverse-current readings, including −7.134 A near 87.753 s. They coincide with the landing throttle drop and rising PDB-side voltage. Regeneration/braking is a plausible interpretation, not a proven diagnosis; the values are retained and the landing interval excluded from fitting.</li>
<li>Rebuilding INA interpolation using the metadata averaging midpoint differs from the export by {a['ina_alignment_hover_rms_error_a']*1000:.1f} mA RMS in 20–80 s and up to {a['ina_alignment_max_error_a']:.3f} A during fast transients. Exporter source was not located; exact interpolation equivalence is unverified. Rebuilt-current sensitivity gives 221.84 nT versus 221.88 nT, so this discrepancy does not explain the weak improvement. Five final aligned INA samples are missing and are excluded from the common analysis grid.</li>
<li>ATTITUDE source timestamps average 90.64 Hz (maximum gap 72 ms); motor-output timestamps average 168.28 Hz (maximum gap 64.51 ms). These largest gaps are outside 20–80 s: excluding ±0.2 s around source gaps above 30 ms removes no evaluation samples. The acquisition cause is unresolved.</li>
<li>{a['lidar_at_or_above_179m_samples']} aligned samples report at least 179 m. In 20–80 s, {100*a['lidar_nonphysical_over_5m_fraction_20_80']:.1f}% exceed 5 m, inconsistent with the dominant low-hover returns. Lidar is not used as a field regressor, nor is an interpolated height treated as ground truth.</li></ul>
{image('overview.png','Flight 35 field, current, attitude and clipped lidar overview')}
<h2>How the comparison avoids an easy false improvement</h2>
<p>Values are interpolated to 200 Hz, low-pass filtered at 40 Hz (sixth-order Butterworth, zero phase), then decimated to 100 Hz. A third-order, zero-phase Butterworth bandpass isolates 0.3–10 Hz for both field and predictors. Filtering and resampling can reduce displayed noise; they are not counted as removal of interference. Signal already aliased during acquisition cannot be recovered.</p>
<p>Five contiguous 12 s test blocks cover 20–80 s. Each fold trains on the remaining interval, excluding an additional 8 s on both sides of its test block to limit filter-tail leakage and local correlation. Normalization and coefficients are estimated from training samples only; ordinary least squares is used with rank checks. Training blocks may be earlier and later than a test block, appropriate to post-processing. This is one-flight blocked cross-validation, not validation on an independent flight.</p>
<p>The empirical motion nuisance terms are roll, pitch, sin(yaw), cos(yaw). Electrical candidates add total current and/or three independent PWM contrasts: (m1−m2+m3−m4)/4, (m1+m2−m3−m4)/4, (m1−m2−m3+m4)/4. These algebraic contrasts do not claim to measure motor current, thrust or RPM. Differential commands were chosen to supplement measured total current without adding an unmeasured per-motor current model.</p>
<p>The metric is component RMS: √mean((rx² + ry²)/2), in nT. It is neither the RMS of Bxy nor an estimate of absolute magnetic accuracy. Removing the predicted attitude signal is useful as a diagnostic, but is not counted as electrical compensation.</p>
<table><tr><th>Empirical nuisance + candidate features</th><th>Held-out RMS (nT)</th><th>Gain vs attitude</th></tr>{rows}</table>
<p>The band-limited measured component RMS before motion modelling is {a['raw_band_rms_xy_nt']:.1f} nT. The empirical attitude residual is 223.9 nT, about a 68% reduction in this diagnostic. The combined electrical candidate improves four blocks but worsens 32–44 s by {abs(benefits.iloc[1]):.1f}%. The aggregate electrical benefit is just 2.1 nT; this is too fragile to declare an interference-removal result.</p>
<h2>Physical and timing sensitivity</h2>
<p>A second model assumes +X forward and +Y right, using the logged body-to-NED rotation to project a single constant ambient vector onto both coils. Fixed offsets disappear under bandpass filtering. This shares three ambient coefficients across the two axes instead of fitting eight independent empirical motion coefficients.</p>
<table><tr><th>Shared-field physical model</th><th>Held-out RMS (nT)</th></tr>{prows}</table>
<p>The rigid baseline is slightly better than the empirical baseline. Electrical additions worsen its held-out score. This dependence on nuisance-model choice is another reason to withhold electrical coefficients.</p>
<p>The full-interval conditional rigid fit gives apparent NED components ({rigid['fitted_ned_ut'][0]:.2f}, {rigid['fitted_ned_ut'][1]:.2f}, {rigid['fitted_ned_ut'][2]:.2f}) µT, magnitude {rigid['magnitude_ut']:.2f} µT and inclination {rigid['inclination_deg']:.2f}°. This is compatible with the proposed axes as a working hypothesis; it is not a Z measurement or a sensor calibration. The fitted vertical component varies from about 2.4 to 6.1 µT across training folds. Rotating the board hypothesis 180° simply reverses the fitted ambient vector and leaves identical residuals. Choosing the sign requires external field knowledge or physically reading the board axes.</p>
<p>A sensitivity sweep advances attitude by −40, −20, 0, +20 and +40 ms. The empirical attitude baseline is best near 0 to −20 ms, with no decisive unique lag. The combined candidate improves from 221.9 nT at zero shift to 216.3 nT at −40 ms, while the attitude-only residual worsens to 229.4 nT. Motor features can therefore absorb timing/motion mismatch. No lag is adopted from this sweep, and no fixed 12.5 ms shift is automatically applied to attitude: filtered gyro delay is not necessarily attitude-estimator delay. Adding logged rates as nuisance predictors also fails to establish a robust electrical improvement.</p>
<h2>Where the remaining variation sits</h2>
<table><tr><th>Separately fitted frequency band</th><th>Attitude RMS (nT)</th><th>Attitude + current + PWM (nT)</th></tr>{frows}</table>
<p>Most unresolved variation is below 3 Hz. These separately filtered bands overlap at their transitions; their RMS values should not be summed. The low-frequency remainder could include real spatial field gradients in the low hover, attitude error, sensor/boom motion and residual platform effects. This flight does not identify their individual shares. No resonance frequency or 11 ms boom lag is imported from earlier sessions.</p>
<p>During 4–11 s on the ground, current spans approximately 0.42–10.47 A while mean planar field remains close to 32.63 µT. A slope conditioned on a linear time trend is only −0.46 nT/A for Bxy; the component slopes are −6.6 and −10.9 nT/A. These are descriptive single-ramp fits, confounded by time and possible motion—not DC calibration coefficients. They do not justify applying the much larger hover band-limited slopes to the full 20 A current.</p>
{image('validation.png','Cross-validated component residual time series and spectra')}
<h2>Outputs and the next defensible step</h2>
<ul><li><code>experimental_candidates_100hz.csv</code> preserves the resampled field, current and attitude. It includes out-of-fold diagnostic residuals and candidate fields with only the band-limited electrical terms subtracted. Candidate values exist only in 20–80 s and use coefficients fitted to that entire interval; they are explicitly in-sample visualizations, not the held-out scores.</li>
<li><code>physical_oof_diagnostics_100hz.csv</code> contains the rigid-model held-out residuals. These residuals have motion projection removed and are not Earth-field measurements.</li>
<li><code>models.json</code> marks every electrical candidate unaccepted. No DC, hard-iron, soft-iron, Z-axis, or navigation correction is deployed. Original sensor noise is not inferred from interpolated first differences.</li></ul>
<p>With the present data, the defensible result is a measured limit on current/PWM compensation and an attitude-based residual for investigating what remains. A stronger electrical identification needs repeated current changes with the sensor pose held fixed, plus an independent ambient reference or repeatable trajectory to protect genuine magnetic signal. A physical reading of the board axis markings would remove the mounting-sign ambiguity. Exporter/logger source would allow exact timing provenance to be checked. Those are follow-up evidence needs, not assumptions filled into this result.</p>
<p>The INA260 exceeds 15 A for approximately {a['ina_seconds_above_15a']:.1f} s in this record. Its published continuous-current limit is 15 A; do not attach the specified current accuracy to these over-limit measurements. This affects coefficient confidence, without proving that the negative pulse is an ADC failure. See the <a href="https://www.ti.com/lit/ds/symlink/ina260.pdf">TI INA260 datasheet, sections 7 and 8.3</a>.</p>
<p>The modelling distinction follows the <a href="https://math.mit.edu/~edelman/publications/signal_enhancement.pdf">MIT magnetic-navigation signal enhancement paper</a> and <a href="https://doi.org/10.1029/2021GC009745">Kaub et al., UAS magnetic compensation</a>: conventional scalar compensation assumes a true total-field measurement and appropriate calibration excitation. Those conditions are not supplied by this uncalibrated two-axis hover, so a standard full Tolles–Lawson model is not applied.</p>
<h2>Reproduce</h2>
<p>Python with NumPy, SciPy, pandas and Matplotlib is required. The commands accept <code>--source</code> for another location of the same Flight 35 folder. They perform no writes to that folder.</p>
<pre>cd {html.escape(str(HERE.parent))}
MPLCONFIGDIR=/private/tmp/magnav_mpl OPENBLAS_NUM_THREADS=1 \\
  /Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python interference_study/analyze.py
MPLCONFIGDIR=/private/tmp/magnav_mpl OPENBLAS_NUM_THREADS=1 \\
  /Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python interference_study/diagnostics.py
MPLCONFIGDIR=/private/tmp/magnav_mpl \\
  /Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python interference_study/build_report.py</pre>
<p>Checks include exact planar-magnitude consistency, timestamp/sequence checks, full-rank fits, synthetic coefficient recovery, correlated attitude/current separation, and filter passband amplitude. Full output tables retain every fold so the aggregate can be independently recomputed.</p>
</main></html>'''
    (HERE/'REPORT.html').write_text(text)
    assert '<html' in text and 'Flight 35 only' in text and 'data:image/png;base64' in text
    print(HERE/'REPORT.html')


if __name__=='__main__':main()
