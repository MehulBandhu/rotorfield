"""Rebuild the PPM grid, repeat pairs and simulation summaries from the survey and archived study.
Run from the repository root with PPM0009.CSV as the sole command-line argument.
The tables omit coordinates, times and device metadata.
"""
import csv
import hashlib
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT/'studies/ppm_speed_study/realistic_navigation/results'
OUT = ROOT/'docs/evidence'


def rows(file):
    with file.open(newline='') as f:
        return list(csv.DictReader(f))


def write(file, header, data):
    with (OUT/file).open('w',newline='') as f:
        w=csv.writer(f, lineterminator='\n')
        w.writerow(header)
        w.writerows(data)


def rms(nums):
    return math.sqrt(math.fsum(x*x for x in nums)/len(nums))


def summary(name, values):
    gaps=[b-a for a,b in zip(values[::2], values[1::2])]
    print(f'{name:24} n={len(gaps)} pairs, RMS difference {rms(gaps):.6f} nT, '
          f'pooled within-pair SD {rms(gaps)/math.sqrt(2):.6f} nT')


def collect(log):
    assert hashlib.sha256(log.read_bytes()).hexdigest()=='73c3e5771535d731aaf99a2afea73747f507c7a1a9b3c3be6699db17cd829f8e'
    actual=rows(log)
    assert len(actual)==85 and sum(int(r['ok']) for r in actual)==79
    assert float(actual[0]['freq_Hz'])==1783.42303 and float(actual[0]['t_decay_ms'])==707
    # Study 2, DECISIONS.md S3 and scripts/g01_ppm.py:plot. Four repeat pairs,
    # followed by two readings averaged at the first grid station.
    assert all(r['ok']=='1' and float(r['i_pol_A'])>.3 for r in actual[:10])
    obs=[float(row['field_nT']) for row in actual[:10]]
    summary('Four dedicated repeats', obs[:8])
    summary('Including grid repeat', obs)
    write('ppm-repeats.csv',['pair','type','first_nT','second_nT','absolute_difference_nT'],
          [[i+1,'repeat' if i<4 else 'grid_start',f'{a:.3f}',f'{b:.3f}',f'{abs(a-b):.3f}']
           for i,(a,b) in enumerate(zip(obs[::2],obs[1::2]))])
    # The outdoor plot has five rows of ten stations. The first station was read twice.
    samples=actual[8:59]
    assert len(samples)==51 and all(r['ok']=='1' for r in samples)
    fields=[float(r['field_nT']) for r in samples]
    grid=[math.fsum(fields[:2])/2]+fields[2:]
    write('ppm-ground-grid.csv',['row','station','reading_count','field_nT'],
          [[i//10+1,i%10+1,2 if i==0 else 1,f'{value:.3f}'] for i,value in enumerate(grid)])
    print(f'Outdoor plot: {len(grid)} stations, range {max(grid)-min(grid):.3f} nT')
    all_errors=rows(DATA/'waveform_errors.csv')
    reference=rows(DATA/'waveform_summary.csv')
    def subset(records,case):
        return [r for r in records if r['case']==case and float(r['speed'])==0 and float(r['gradient_nt_m'])==0]
    data=[]
    for case in ['Lite buffer','Toroid 1 Hz buffer']:
        block=subset(all_errors,case)
        assert [int(r['rep']) for r in block]==list(range(256))
        errors=[float(r['error_nt']) for r in block]
        assert math.isclose(rms(errors),float(subset(reference,case)[0]['rms_nt']),abs_tol=1e-9)
        print(f'{case}: RMS error {rms(errors):.6f} nT')
        summary(case,errors)
        data.append(errors)
    write('ppm-simulation.csv',['run','lite_error_nT','toroid_1Hz_error_nT'],
          [[i+1,a,b] for i,(a,b) in enumerate(zip(*data))])


if __name__=='__main__':
    collect(Path(sys.argv[1]))
