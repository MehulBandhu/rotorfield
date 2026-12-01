"""Train a fresh all-gap model on an online mask distribution, with no deep-loss cutoff."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import json,time,hashlib
from pathlib import Path
import numpy as np,torch
from settings import R,CASES,hidden
from mp import net
from mp.windows import normalise

def main():
 torch.set_num_threads(1);torch.manual_seed(931);field_rng=np.random.default_rng(931);mask_rng=np.random.default_rng(932);d=np.load(R/'data/train.npz');z=d['z'];corners=d['corners'];model=net.build().to(net.device());dev=net.device();assert dev=='mps','GPU access required for this planned training'
 opt=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=.0001,betas=(.9,.99));val=np.load(R/'data/windows.npz')['checkpoint_val'];vx=[];vy=[];vh=[]
 # Fixed 68 validation examples spanning every geometry and size, selected without test data.
 for ci,case in enumerate(CASES):
  for rep in range(4):
   zz=val[(ci*3+rep)%16];q=np.random.default_rng([931,ci,rep]);h=hidden(case,q.uniform(0,2*np.pi),q.random(2));noisy=zz+q.normal(0,1,zz.shape);x,mu,amp=normalise(noisy,~h);vx.append(np.stack([x,h]));vy.append((zz-mu)/amp);vh.append(h)
 vx=torch.tensor(np.array(vx),dtype=torch.float32,device=dev);vy=torch.tensor(np.array(vy),dtype=torch.float32,device=dev);vh=torch.tensor(np.array(vh),dtype=torch.float32,device=dev)
 @torch.no_grad()
 def validate():
  model.eval();vals=[]
  for i in range(0,len(vx),16):
   pred=model(vx[i:i+16],torch.zeros(len(vx[i:i+16]),device=dev));vals.extend((((pred-vy[i:i+16])**2*vh[i:i+16]).sum((1,2))/vh[i:i+16].sum((1,2))).cpu().tolist())
  model.train();return float(np.mean(vals))
 out=R/'training.jsonl';assert not out.exists();best=float('inf');start=time.monotonic();recent=[];exposures=np.zeros(len(CASES),int)
 for step in range(6001):
  if step:
   xx=[];yy=[];hh=[]
   for _ in range(16):
    iy,ix=corners[field_rng.integers(len(corners))];zz=z[iy:iy+128,ix:ix+128];zz=np.rot90(zz,int(field_rng.integers(4)));zz=zz[:,::-1] if field_rng.random()<.5 else zz;ci=int(mask_rng.integers(len(CASES)));case=CASES[ci];h=hidden(case,mask_rng.uniform(0,2*np.pi),mask_rng.random(2),jitter=mask_rng.uniform(-2,2,2));noisy=zz+field_rng.normal(0,1,zz.shape);x,mu,amp=normalise(noisy,~h);xx.append(np.stack([x,h]));yy.append((zz-mu)/amp);hh.append(h);exposures[ci]+=1
   x=torch.tensor(np.array(xx),dtype=torch.float32,device=dev);y=torch.tensor(np.array(yy),dtype=torch.float32,device=dev);h=torch.tensor(np.array(hh),dtype=torch.float32,device=dev);lr=.001*step/100 if step<=100 else .00005+.00095*.5*(1+np.cos(np.pi*(step-100)/5900))
   for g in opt.param_groups:g['lr']=lr
   opt.zero_grad(set_to_none=True);pred=model(x,torch.zeros(16,device=dev));loss=(((pred-y)**2*h).sum((1,2))/h.sum((1,2))).mean();loss.backward();torch.nn.utils.clip_grad_norm_(model.parameters(),1.);opt.step();recent.append(float(loss.item()))
  if step%100==0:
   value=validate();rec=dict(step=step,train_recent=float(np.mean(recent[-100:])) if recent else None,val=value,seconds=time.monotonic()-start,device=dev)
   if step and value<best:best=value;torch.save(dict(model=model.state_dict(),step=step,val=value,seed=931),R/'models/neural_best.pt');rec['kept']=True
   with out.open('a') as f:f.write(json.dumps(rec)+'\n')
   print(json.dumps(rec),flush=True)
 torch.save(dict(model=model.state_dict(),step=6000,seed=931),R/'models/neural_last.pt');(R/'training_done.json').write_text(json.dumps(dict(steps=6000,seconds=time.monotonic()-start,best_val=best,case_presentations=exposures.tolist(),source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),indent=2))
if __name__=='__main__':main()
