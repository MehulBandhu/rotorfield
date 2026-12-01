"""Sparse point samples drawn from the finer GSI field, before any gap filling."""
import json,hashlib
import numpy as np,pandas as pd
from scipy.ndimage import map_coordinates
from settings import R,P,source,eligible,CASES

def main():
 for name in ['maps','results','audit','traces','inputs','validation','output/pdf']:(R/name).mkdir(parents=True,exist_ok=True)
 if (R/'data/windows.npz').exists():return
 original=np.load(source('mappredict/data/gsi200.npz'));reg=np.load(source('mappredict/data/split.npz'))['region'];native=np.load(source('present/data/truth80.npz'));field=native['map80'];ny,nx=original['z'].shape;axis=np.arange(ny)*2+.5;yy,xx=np.meshgrid(axis,axis,indexing='ij');z=map_coordinates(field,[yy,xx],order=1,mode='nearest');valid=np.isfinite(original['z']);z[~valid]=np.nan
 old=np.load(P/'gap_crossover_study/data/train.npz');train=old['region_train'].copy();reserved=old['calibration_region'];np.savez_compressed(R/'data/train.npz',z=np.where(train,z,np.nan).astype(np.float32),corners=eligible(train),region_train=train)
 rng=np.random.default_rng(20261130021);candidates=eligible(reg==2);vc=candidates[rng.choice(len(candidates),16,False)];val=np.array([z[i:i+128,j:j+128] for i,j in vc],np.float32)
 ri,rj=np.nonzero(reg==3);i0,j0=int(ri.min()+13),int(rj.min()+13);cal=[];check=[]
 for rr in range(3):
  for cc in range(3):
   i,j=i0+rr*178,j0+cc*178;assert np.all(reg[i:i+128,j:j+128]==3);(cal if cc<2 else check).append((i,j))
 iy,ix=np.nonzero(reserved);test=[(int(i),int(j)) for i in [iy.min(),iy.max()-127] for j in [ix.min(),ix.max()-127]]
 assert not any(train[i:i+128,j:j+128].any() for i,j in test+cal+check)
 arrays={'checkpoint_val':val,'checkpoint_corners':vc,'train_region':train,'region':reg,'test_region':reserved}
 for name,coords in [('cal',cal),('validation',check),('test',test)]:
  arrays[name]=np.array([z[i:i+128,j:j+128] for i,j in coords],np.float32);arrays[name+'_corners']=np.array(coords);arrays[name+'_native']=np.array([field[2*i:2*i+257,2*j:2*j+257] for i,j in coords],np.float32)
 np.savez_compressed(R/'data/windows.npz',**arrays);np.savez_compressed(R/'data/survey_grid.npz',x=original['x'],y=original['y'],z=z.astype(np.float32),region=reg,train=train,lon0=native['lon0'],lat0=native['lat0'])
 missions=[]
 for mid in range(100):
  q=np.random.default_rng([20261130022,mid]);missions.append(dict(mission=mid,site=mid%4,theta=float(q.uniform(0,2*np.pi)),phase_x=float(q.random()),phase_y=float(q.random()),cx=float(q.uniform(12,13.6)),cy=float(q.uniform(12,13.6))))
 pd.DataFrame(missions).to_csv(R/'missions.csv',index=False)
 plan=dict(created='2026-11-30',operational_workflow='Observe sparse survey points, fill only from those observations, navigate with independent 100 m true-field readings plus errors.',truth='GSI map80 100 m bilinear field; no masked-grid FFT used to generate survey samples.',survey_grid_m=200,survey_noise_nT=1.,survey_noise_fixed_per_geographic_patch=True,ppm=dict(hz=1,polarise_s=.45,record_s=.55,noise_nT=.1),unresolved_field_rms_nT=20,unresolved_correlation_km=.127255,unresolved_fixed_per_geographic_patch=True,cases=CASES,calibration_patches=6,navigation_validation_patches=3,fresh_final_test_patches=4,test_region='Previously reserved southeast 60 km block, excluded from the previous and current wider NN optimizer; not used for old navigation outcomes.',checkpoint_validation_windows=16,neural_steps=6000,neural_batch=16,test_missions=100,particles=8192,audit_particles=32768,audit_missions=[0,10,20,30,40,50,60,70,80,90],sources={str(source(n)):hashlib.sha256(source(n).read_bytes()).hexdigest() for n in ['mappredict/data/gsi200.npz','mappredict/data/split.npz','present/data/truth80.npz']},cal_corners=cal,validation_corners=check,test_corners=test)
 (R/'DESIGN.json').write_text(json.dumps(plan,indent=2));print(json.dumps(plan,indent=2))
if __name__=='__main__':main()
