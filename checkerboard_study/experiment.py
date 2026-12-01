"""Fresh, fixed-bank checkerboard training with geographically held-out evaluation."""
import os
os.environ['OMP_NUM_THREADS']='1';os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import sys,json,csv,hashlib,time,argparse
import numpy as np
R=Path(__file__).resolve().parent;O=Path.home()/'Projects/orca-magnav-drive/mappredict';sys.path.insert(0,str(O/'src'))
from mp import split
from mp.windows import normalise
ARCHIVE=O.parent.parent/'orca-magnav-drive_removed_20261129/mappredict'
def source(name):
 p=O/name
 return p if p.exists() else ARCHIVE/name
split.GRID200=source('data/gsi200.npz');split.SPLIT=source('data/split.npz')
SIZES=[1,2,4,8];STEPS=3000;BATCH=16;SEEDS=[711,712]

def mask(tp,variant='canonical'):
 y,x=np.mgrid[:128,:128];shift=max(1,tp//2) if variant=='shifted' else 0
 return (((x+shift)//tp+y//tp+(variant=='complement'))%2)==0

def prepare():
 for p in [R/'models',R/'figures',R/'results',R/'data']:p.mkdir(exist_ok=True)
 if (R/'data/windows.npz').exists():return
 rng=np.random.default_rng(2026112907);rows=[];arrays={}
 for region,n in [('train',32),('val',16),('test',32)]:
  z=split.field(region);ok=np.isfinite(z);c=np.pad(ok.astype(int),((1,0),(1,0))).cumsum(0).cumsum(1);ss=c[128:,128:]-c[:-128,128:]-c[128:,:-128]+c[:-128,:-128];ij=np.argwhere(ss==128*128);selected=ij[rng.choice(len(ij),n,replace=False)];wins=[]
  for rep,(iy,ix) in enumerate(selected):
   wins.append(z[iy:iy+128,ix:ix+128]);rows.append(dict(region=region,rep=rep,iy=int(iy),ix=int(ix),block=f'{iy//128}_{ix//128}'))
  arrays[region]=np.array(wins,dtype=np.float32)
 np.savez_compressed(R/'data/windows.npz',**arrays)
 with (R/'windows.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 plan=dict(created='2026-11-29',fresh_initialization=True,architecture='same U-Net G, width28 levels3, 1490581 parameters',pixels=128,cell_km=.2,square_km=[.2,.4,.8,1.6],train_windows=32,validation_windows=16,test_windows=32,training_examples=128,augmentation='none: controlled exact-example replay',mask_training='canonical fixed checkerboard, 50% missing',loss='normalized MSE on every hidden pixel, no distance cutoff',seeds=SEEDS,steps=STEPS,batch=BATCH,optimizer=dict(name='AdamW',lr=.001,weight_decay=.0001,betas=[.9,.99],warmup=100,cosine_floor=.00005,clip=1.),validation_every=100,checkpoint_selection='minimum validation canonical-mask normalized MSE; test never used for selection',evaluation_variants=['canonical','complement','shifted (except 200 m, where it duplicates complement)'],navigation_rerun=False,data_sources={str(source(n)):hashlib.sha256(source(n).read_bytes()).hexdigest() for n in ['data/gsi200.npz','data/split.npz','data/spectrum_train.npz']},source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),original_checkpoint_sha256=hashlib.sha256((O/'models/G.pt').read_bytes()).hexdigest())
 (R/'PLAN.json').write_text(json.dumps(plan,indent=2));print('Prepared and froze',plan,flush=True)

def pack(wins,variant='canonical'):
 X=[];Y=[];H=[];metadata=[]
 for rep,z in enumerate(wins):
  for tp in SIZES:
   if variant=='shifted' and tp==1:continue
   hidden=mask(tp,variant);yn,mu,amp=normalise(z,~hidden);target=(z-mu)/amp
   X.append(np.stack([yn,hidden.astype(float)]));Y.append(target);H.append(hidden);metadata.append((rep,tp,float(mu[0,0]),float(amp)))
 return np.array(X,dtype=np.float32),np.array(Y,dtype=np.float32),np.array(H,dtype=np.float32),metadata

def train(seed,steps=STEPS):
 import torch
 from mp import net
 torch.set_num_threads(1);torch.manual_seed(seed);rng=np.random.default_rng(seed);device=net.device();data=np.load(R/'data/windows.npz');model=net.build().to(device);opt=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=.0001,betas=(.9,.99))
 tx,ty,th,_=pack(data['train']);vx,vy,vh,_=pack(data['val']);tx=torch.tensor(tx,device=device);ty=torch.tensor(ty,device=device);th=torch.tensor(th,device=device);vx=torch.tensor(vx,device=device);vy=torch.tensor(vy,device=device);vh=torch.tensor(vh,device=device)
 def loss(pred,y,h):return (((pred-y)**2*h).sum((1,2))/h.sum((1,2))).mean()
 @torch.no_grad()
 def evaluate(x,y,h):
  model.eval();parts=[]
  for i in range(0,len(x),BATCH):parts.append(float(loss(model(x[i:i+BATCH],torch.zeros(len(x[i:i+BATCH]),device=device)),y[i:i+BATCH],h[i:i+BATCH]))*len(x[i:i+BATCH]))
  model.train();return sum(parts)/len(x)
 file=R/f'train_seed{seed}.jsonl';assert not file.exists(),'Training output already exists; do not overwrite';best=float('inf');start=time.monotonic();counts=np.zeros(len(tx),int)
 def record(step):
  nonlocal best
  tr=evaluate(tx,ty,th);va=evaluate(vx,vy,vh);rec=dict(seed=seed,step=step,train=tr,val=va,seconds=time.monotonic()-start,device=device)
  if step and va<best:
   best=va;torch.save(dict(model=model.state_dict(),step=step,val=va,train=tr,seed=seed),R/'models'/f'best_{seed}.pt');rec['kept']=True
  with file.open('a') as f:f.write(json.dumps(rec)+'\n')
  print(json.dumps(rec),flush=True)
 record(0)
 for step in range(1,steps+1):
  if step<=100:lr=.001*step/100
  else:lr=.00005+.00095*.5*(1+np.cos(np.pi*(step-100)/max(1,steps-100)))
  for group in opt.param_groups:group['lr']=lr
  idx=rng.integers(len(tx),size=BATCH);np.add.at(counts,idx,1);opt.zero_grad(set_to_none=True);pred=model(tx[idx],torch.zeros(BATCH,device=device));ell=loss(pred,ty[idx],th[idx]);ell.backward();torch.nn.utils.clip_grad_norm_(model.parameters(),1.);opt.step()
  if step%100==0 or step==steps:record(step)
 torch.save(dict(model=model.state_dict(),step=steps,seed=seed),R/'models'/f'last_{seed}.pt');np.save(R/f'presentations_{seed}.npy',counts)
 (R/f'training_done_{seed}.json').write_text(json.dumps(dict(seed=seed,steps=steps,seconds=time.monotonic()-start,best_val=best,minimum_example_presentations=int(counts.min()),maximum_example_presentations=int(counts.max()),all_training_examples_seen=bool((counts>0).all())),indent=2))

def baselines(shard,shards):
 from mp.gauss import Gauss
 from scipy.interpolate import LinearNDInterpolator,NearestNDInterpolator
 data=np.load(R/'data/windows.npz');gauss=Gauss(np.load(source('data/spectrum_train.npz'))['S256'],workers=1,tol=1e-5,max_iter=2000);yy,xx=np.mgrid[:128,:128]
 for ii,(region,rep) in enumerate([(r,k) for r in ['train','val','test'] for k in range(len(data[r]))]):
  if ii%shards!=shard:continue
  f=R/'results'/f'baseline_{region}_{rep:02d}.npz'
  if f.exists():continue
  z=data[region][rep];out={}
  for variant in ['canonical','complement','shifted']:
   for tp in SIZES:
    if variant=='shifted' and tp==1:continue
    h=mask(tp,variant);yn,mu,amp=normalise(z,~h);gp,info=gauss.predict(yn[None],(~h)[None],True);out[f'gaussian_{variant}_{tp}']=gp[0]*amp+mu;out[f'residual_{variant}_{tp}']=info['max_rel_residual'];xy=np.column_stack([xx[~h],yy[~h]]);target=np.column_stack([xx[h],yy[h]]);v=LinearNDInterpolator(xy,z[~h])(target);bad=~np.isfinite(v);v[bad]=NearestNDInterpolator(xy,z[~h])(target[bad]);p=z.copy();p[h]=v;out[f'linear_{variant}_{tp}']=p
  np.savez_compressed(f,**out);print(region,rep,flush=True)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('stage',choices=['prepare','train','baselines']);p.add_argument('--seed',type=int,default=711);p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1);a=p.parse_args();prepare() if a.stage=='prepare' else train(a.seed) if a.stage=='train' else baselines(a.shard,a.shards)
