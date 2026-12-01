"""Geometry and four-way data split for a prospective crossover experiment."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys,json,hashlib,csv
import numpy as np
from scipy.ndimage import distance_transform_edt
R=Path(__file__).resolve().parent;P=R.parent;sys.path.insert(0,str(P/'checkerboard_study'));from experiment import source,O
from mp import split,spectrum
from mp.windows import normalise
SIDES=[.8,1.6,2.4,3.2,4.8,6.4,8.]
CASES=[dict(id=i,geometry=g,side_km=s) for i,(g,s) in enumerate([(g,s) for g in ['checkerboard','square'] for s in SIDES]+[('corridor',s) for s in [3.2,6.4,8.]])]

def hidden(case,theta=0.,phase=(0.,0.),jitter=(0.,0.)):
 y,x=np.mgrid[:128,:128]*.2;c=12.8;u=(x-c)*np.cos(theta)+(y-c)*np.sin(theta);v=-(x-c)*np.sin(theta)+(y-c)*np.cos(theta);s=case['side_km']
 if case['geometry']=='checkerboard':
  tp=int(round(s/.2));py,px=[int(a*2*tp) for a in phase];return (((np.arange(128)[None,:]+px)//tp+(np.arange(128)[:,None]+py)//tp)%2)==0
 center=-5+s/2+jitter[0];width=s if case['geometry']=='square' else .8
 return (abs(u-center)<s/2)&(abs(v-jitter[1])<width/2)

def eligible(mask,n=128):
 c=np.pad(mask.astype(np.int64),((1,0),(1,0))).cumsum(0).cumsum(1);s=c[n:,n:]-c[:-n,n:]-c[n:,:-n]+c[:-n,:-n];return np.argwhere(s==n*n)

def setup():
 for name in ['data','models','maps','results','traces','inputs','figures','validation','audit']:(R/name).mkdir(exist_ok=True)
 if (R/'DESIGN.json').exists():return
 d=split.load();z=d['z'];region=d['region'];candidates=eligible(region==split.TRAIN,300);cx=d['x'][candidates[:,1]+150];cy=d['y'][candidates[:,0]+150];score=(cx-35)**2+(cy+65)**2;calcorner=candidates[np.argmin(score)];iy,ix=map(int,calcorner);cal=np.zeros(z.shape,bool);cal[iy:iy+300,ix:ix+300]=True;guard=distance_transform_edt(~cal)*.2
 train=(region==split.TRAIN)&(guard>=10);assert eligible(train).size
 rng=np.random.default_rng(2026113001);valcorners=eligible(region==split.VAL);chosen=valcorners[rng.choice(len(valcorners),16,False)];val=np.array([z[i:i+128,j:j+128] for i,j in chosen],np.float32)
 calcorners=np.array([(iy+dy,ix+dx) for dy in [0,172] for dx in [0,172]]);calwins=np.array([z[i:i+128,j:j+128] for i,j in calcorners],np.float32);test=np.load(P/'checkerboard_study/data/windows.npz')['test'];np.savez_compressed(R/'data/windows.npz',val=val,cal=calwins,test=test)
 np.savez_compressed(R/'data/train.npz',z=np.where(train,z,np.nan).astype(np.float32),corners=eligible(train),region_train=train,calibration_region=cal)
 # Gaussian covariance reference fitted only on the same new training region.
 corners=eligible(train);cc=corners[rng.choice(len(corners),256,False)];pp=[]
 for i,j in cc:
  w=z[i:i+128,j:j+128].astype(float);t,_,_=normalise(w,np.ones_like(w,bool));pp.append(abs(np.fft.fft2(spectrum.periodic_part(t)))**2/128**2)
 ps=np.mean(pp,axis=0);fx,fy=spectrum.freqs(128);fr=np.hypot(fx,fy);sel=(fr>=3/25.6)&(fr<.4);slope=float(np.clip(-np.polyfit(np.log(fr[sel]),np.log(ps[sel]),1)[0],.5,8));S=spectrum.empirical_torus(ps,256,3/25.6,slope);np.savez_compressed(R/'data/spectrum.npz',S256=S)
 missions=[]
 for mid in range(100):
  q=np.random.default_rng([2026113002,mid]);missions.append(dict(mission=mid,site=mid%32,theta=float(q.uniform(0,2*np.pi)),phase_x=float(q.random()),phase_y=float(q.random()),error_seed=mid,geographic_repetition=mid//32))
 with (R/'missions.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=missions[0]);w.writeheader();w.writerows(missions)
 design=dict(created='2026-11-29',test_missions=100,unique_test_patches=32,independent_survey_count=1,cases=CASES,calibration=dict(corner_ij=[iy,ix],side_km=60,windows=4,nonoverlapping=True,training_buffer_km=10,training_area_km2=float(train.sum()*.04)),checkpoint_validation_windows=16,duration_s=800,along_axis_distance_km=20,speed_ms=25,primary_models=['full','empty','small','wide','safe','dr'],small_model=str(P/'checkerboard_study/models/best_711.pt'),wide_seed=811,wide_steps=4000,wide_batch=16,wide_masks='online random phases and all case geometries, full hidden-pixel loss; training region excludes calibration area',primary_particles=16384,audit_particles=65536,audit_missions=[0,10,20,30,40,50,60,70,80,90],primary_score='per-mission RMS position error while true aircraft is in hidden ground',primary_contrast='mean log((filled gap RMS + 1 m)/(empty gap RMS + 1 m))',bootstrap='paired geographical-block bootstrap, 5000 draws, simultaneous one-sided 95% bands across primary checkerboard widths',harm_definition='lower simultaneous band > 0; persistent crossover requires harm at two adjacent widths, with subsequent widths also harmful. Otherwise report regimes/brackets, not a single cutoff.',secondary_scores=['gap-exit error','20 km error','gap peak','recovery after exit','per-flight harm rate','confidence coverage','95th mission percentile'],safe_fill_rule='use a filled-cell query only in depth bins with calibration skill >=0.10 versus visible-mean fill; otherwise neutral no-map evidence',tail_caution='100 noise/path missions across 32 overlapping patches are not 100 independent geological surveys',source_data={str(source(n)):hashlib.sha256(source(n).read_bytes()).hexdigest() for n in ['data/gsi200.npz','data/split.npz']},stage='frozen design before new navigation outcomes')
 (R/'DESIGN.json').write_text(json.dumps(design,indent=2));print(json.dumps(design,indent=2),flush=True)

def final_geography():
 """Keep calibration unseen even by the previously trained small-gap network."""
 if (R/'data/navigation_windows.npz').exists():return
 d=split.load();z=d['z'];reg=d['region'];test=reg==split.TEST;cols=np.nonzero(test)[1];left=int(cols.min());calmask=test&(np.arange(z.shape[1])[None,:]<left+160);finalmask=test&(np.arange(z.shape[1])[None,:]>=left+210)
 cand=eligible(calmask);selected=[]
 for target_y in np.linspace(cand[:,0].min(),cand[:,0].max(),3):
  order=np.argsort((cand[:,0]-target_y)**2+(cand[:,1]-left-16)**2)
  for k in order:
   iy,ix=map(int,cand[k])
   if all(abs(iy-i)>=128 or abs(ix-j)>=128 for i,j in selected):selected.append((iy,ix));break
 assert len(selected)==3
 rng=np.random.default_rng(2026113009);candidates=eligible(finalmask);chosen=candidates[rng.choice(len(candidates),32,False)];cal=np.array([z[i:i+128,j:j+128] for i,j in selected],np.float32);testwins=np.array([z[i:i+128,j:j+128] for i,j in chosen],np.float32)
 np.savez_compressed(R/'data/navigation_windows.npz',cal=cal,test=testwins,cal_corners=np.array(selected),test_corners=chosen,cal_region=calmask,test_region=finalmask)
 p=json.loads((R/'DESIGN.json').read_text());(R/'design_before_calibration_audit.json').write_text(json.dumps(p,indent=2));p['calibration']=dict(source='western strip of original held-out test region; unseen by both neural optimizers',windows=3,nonoverlapping=True,calibration_strip_km=32,buffer_to_final_test_km=10,final_test_width_km=60);p['extra_unused_training_reserve']='The original 60 km reserve is still excluded from wide-network training but is not used for primary calibration because legacy training could overlap it.';p['final_test']='32 new patches drawn only from the remaining original held-out region beyond the calibration buffer';p['split_revision_reason']='Calibration independence audit before any new navigation outcomes';(R/'DESIGN.json').write_text(json.dumps(p,indent=2));print('Final geography',p['calibration'],flush=True)

if __name__=="__main__":
 setup()
 final_geography()
