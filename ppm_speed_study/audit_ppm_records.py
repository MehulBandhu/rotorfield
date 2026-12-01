"""Audit existing sensor diagnostics without treating ground surveys as flight truth."""
from pathlib import Path
import json,hashlib,zipfile,re
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent;R=P/'realistic_navigation';src=R/'source_snapshots';src.mkdir(exist_ok=True)
rows=[];sources={}
for name in ['PPM0005.CSV','PPM0008.CSV','PPM0009.CSV']:
 path=Path('/Users/mehulbandhu/Downloads')/name;a=pd.read_csv(path);g=a[a.ok.eq(1)&a.i_pol_A.gt(.3)];dec=g.loc[g.t_decay_ms.gt(0),'t_decay_ms'];ratio=a.freq_Hz/a.field_nT
 rows.append(dict(file=name,rows=len(a),firmware_ok=int(a.ok.sum()),fixed_coordinates=int((a.fix.gt(0)&a.lat.ne(0)&a.lon.ne(0)).sum()),energised_rows=int(a.i_pol_A.gt(.3).sum()),energised_ok=len(g),median_logged_error_nt=float(g.err_nT.median()),median_snr=float(g.snr.median()),positive_decay_count=len(dec),median_positive_decay_ms=float(dec.median()) if len(dec) else np.nan,decay_zero_count=int(g.t_decay_ms.eq(0).sum()),median_frequency_field_ratio=float(ratio.median())))
 sources[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest()
pd.DataFrame(rows).to_csv(R/'results/existing_ppm_log_audit.csv',index=False)
archive=Path('/Users/mehulbandhu/Downloads/PPM-01_RevA_package.zip')
with zipfile.ZipFile(archive) as z:
 for name in ['measure.c','measure.h','board.h','acq.h']:(src/name).write_bytes(z.read('PPM-01_RevA/firmware/src/'+name))
sources[str(archive)]=hashlib.sha256(archive.read_bytes()).hexdigest()
(R/'results/existing_ppm_sources.json').write_text(json.dumps({'sources_sha256':sources,'interpretation':'Existing November ground-survey logs contain frequency, SNR, fit and decay diagnostics. Logged err_nT is firmware-reported uncertainty, not independently measured accuracy. Movement/site changes prevent interpreting whole-log scatter as sensor noise. Zero t_decay_ms is a censored/unresolved diagnostic, not zero physical relaxation time. There are no synchronized raw ADC + IMU + independent flight-truth records in these files. GPS-fixed positions in PPM0005 and PPM0009 lie outside the GSI raster bounds. Observed ok fractions depend on site, coil energization and configuration; they are not flight dropout probabilities.','archived_firmware':'STM32 PPM-01 Rev A; not confirmed to be the currently deployed Pico build. Conversion coefficient matches logged frequency/field ratios. DSP uses amplitude-weighted upward-zero-crossing fits, seeded by a Goertzel scan.','sharing':'Original ground-log coordinates are not copied into the presentation package; only diagnostic aggregates and hashes are exported.'},indent=2))
print(pd.DataFrame(rows).to_string(index=False))
