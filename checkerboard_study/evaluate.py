import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import json,sys,hashlib,time
import numpy as np,pandas as pd
import torch
from experiment import R,O,source,mask,pack,SEEDS,SIZES
from mp import net

def main():
 torch.set_num_threads(1);data=np.load(R/'data/windows.npz');models={}
 for seed in SEEDS:
  for kind in ['best','last']:
   f=R/'models'/f'{kind}_{seed}.pt';ck=torch.load(f,map_location='cpu',weights_only=False);m=net.build();m.load_state_dict(ck['model']);m.eval();models[f'fresh_{seed}_{kind}']=m
 models['original_G']=net.load(O/'models/G.pt',dev='cpu');rows=[];examples={};counts={}
 with torch.no_grad():
  for region in ['train','val','test']:
   for variant in ['canonical','complement','shifted']:
    x,y,h,meta=pack(data[region],variant);preds={}
    for name,model in models.items():
     out=[]
     for start in range(0,len(x),16):out.append(model(torch.tensor(x[start:start+16]),torch.zeros(len(x[start:start+16]))).numpy())
     preds[name]=np.concatenate(out)
    for j,(rep,tp,mu,amp) in enumerate(meta):
     hidden=h[j].astype(bool);z=data[region][rep];base=np.sum((z[hidden]-mu)**2);basefile=np.load(R/'results'/f'baseline_{region}_{rep:02d}.npz')
     arrays={name:pred[j]*amp+mu for name,pred in preds.items()};arrays['gaussian']=basefile[f'gaussian_{variant}_{tp}'];arrays['linear']=basefile[f'linear_{variant}_{tp}'];arrays['visible_mean']=np.full(z.shape,mu)
     for name,p in arrays.items():
      err=p[hidden]-z[hidden];mse=np.mean(err**2);rows.append(dict(region=region,variant=variant,rep=rep,tile_km=tp*.2,method=name,hidden_pixels=int(hidden.sum()),rmse_nt=float(np.sqrt(mse)),normalized_mse=float(mse/amp**2),skill=float(1-np.sum(err**2)/base),bias_nt=float(np.mean(err)),amplitude_nt=amp))
      if rep==0 and variant=='canonical' and region in ['train','test']:examples[f'{region}_{tp}_{name}']=np.where(hidden,p,z)
     if rep==0 and variant=='canonical' and region in ['train','test']:examples[f'{region}_{tp}_truth']=z;examples[f'{region}_{tp}_hidden']=hidden
 print('Scored',len(rows),'method/cases',flush=True);df=pd.DataFrame(rows);df.to_csv(R/'all_scores.csv',index=False);np.savez_compressed(R/'examples.npz',**examples)
 grouped=df.groupby(['region','variant','tile_km','method']).agg(n=('rep','size'),mean_normalized_mse=('normalized_mse','mean'),median_rmse_nt=('rmse_nt','median'),mean_skill=('skill','mean'),median_skill=('skill','median')).reset_index();grouped.to_csv(R/'summary.csv',index=False)
 audit={}
 for seed in SEEDS:
  logs=[json.loads(x) for x in (R/f'train_seed{seed}.jsonl').read_text().splitlines()];best=min(logs[1:],key=lambda x:x['val']);ck=torch.load(R/'models'/f'best_{seed}.pt',map_location='cpu',weights_only=False);assert ck['step']==best['step'];seen=np.load(R/f'presentations_{seed}.npy');assert (seen>0).all();rr=np.random.default_rng(seed);best_counts=np.zeros(len(seen),int)
  for _ in range(ck['step']):np.add.at(best_counts,rr.integers(len(seen),size=16),1)
  assert (best_counts>0).all()
  audit[seed]=dict(best_checkpoint_min_presentations=int(best_counts.min()),best_step=ck['step'],best_train=ck['train'],best_val=ck['val'],last=logs[-1],minimum_example_presentations=int(seen.min()),mean_example_presentations=float(seen.mean()),all_examples_seen=True,checkpoint_sha256=hashlib.sha256((R/'models'/f'best_{seed}.pt').read_bytes()).hexdigest())
 (R/'training_audit.json').write_text(json.dumps(audit,indent=2));print(json.dumps(audit,indent=2))
if __name__=='__main__':main()
