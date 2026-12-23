"""Data-derived 2D objective slice and a newly computed search replay; no model replacement."""
from pathlib import Path
import ast,json,hashlib
import numpy as np
import pandas as pd
from scipy import signal,linalg
from scipy.stats import qmc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
from matplotlib.colors import LinearSegmentedColormap,Normalize

OUT=Path(__file__).resolve().parent;ROOT=OUT.parent;O=ROOT/'results';FS=20.
def take(path,names):
 tree=ast.parse(path.read_text());exec(compile(ast.Module(body=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in names],type_ignores=[]),str(path),'exec'),globals())
take(ROOT.parent/'airborne_tl_study/analyze_airborne_tl.py',['features','fit','filter_band'])
take(ROOT.parent/'calibration_0038/analyze.py',['transform'])
take(ROOT/'calibrate_47.py',['prepare'])
static=json.loads((ROOT.parent/'calibration_0038/results/revised_calibration/model.json').read_text());W=np.array(static['parameters'])
info=json.loads((O/'flight47_calibration_assessment.json').read_text())
modelpath=O/'flight47_frozen_models.json';modelhash=hashlib.sha256(modelpath.read_bytes()).hexdigest()
e=json.loads(modelpath.read_text())['residual_TL_static47'];beta=np.array(e['coefficients']);lam=e['ridge'];ref=np.array(e['reference_feature_mean'])
source=prepare(47);train=np.zeros(len(source['t']),bool)
for lo,hi in info['fit_runs_s']:train|=(source['t']>=lo-1e-8)&(source['t']<hi-1e-8)
assert train.sum()==1468
X=source['bxc'][train,:8];y=source['byc'][train]
reproduced,scale=fit(X,y,lam);np.testing.assert_allclose(reproduced,beta,atol=1e-6)
Z=X/scale;theta=beta*scale;H=Z.T@Z/len(Z)+lam*np.eye(8);g=Z.T@y/len(Z)
# Equal coefficient-distance axes: the second is the weakest orthogonal direction.
R=linalg.null_space(theta[None,:]);evals,evecs=np.linalg.eigh(R.T@H@R)
weak=R@evecs[:,0];weak*=np.linalg.norm(theta)
D=np.column_stack([theta,weak]);C=D.T@H@D;b=D.T@g;c0=float(np.mean(y*y))
opt=np.linalg.solve(C,b);np.testing.assert_allclose(opt,[1,0],atol=1e-8)
def objective(c):
 c=np.asarray(c);return np.maximum(c0-2*(c@b)+np.einsum('...i,ij,...j->...',c,C,c),0)
def coeff(c):return (D@np.asarray(c))/scale

# Deterministic exploration, followed by actual gradient steps on this restricted objective.
probes=qmc.Sobol(2,scramble=True,seed=474445).random_base2(5)*[2.0,2.6]+[-.25,-1.3]
start=probes[np.argmin(objective(probes))].copy();trajectory=[start.copy()]
step=.95/np.linalg.eigvalsh(C).max()
for k in range(200000):
 current=trajectory[-1]-step*(C@trajectory[-1]-b);trajectory.append(current)
 if np.linalg.norm(current-opt)<1e-8:break
else:raise AssertionError('Search did not converge')
trajectory=np.array(trajectory);scores=objective(trajectory)
assert np.all(np.diff(scores)<=1e-7)
np.testing.assert_allclose(coeff(trajectory[-1]),beta,atol=1e-4)

# Fixed test masks and reference gauges from the existing held-out study.
tests={};testmetrics=[]
for n in [44,45]:
 d=prepare(n);m=d['test']&(d['h']>=10);baseline=d['yc'][m];A=d['xc'][m,:8]-ref
 pred=baseline-A@beta
 tests[n]=dict(baseline=baseline,A=A)
 previous=pd.read_csv(O/'transfer_metrics.csv');r=previous[(previous.flight==n)&(previous.phase=='height_ge10m')&(previous.method=='residual_TL_static47')].iloc[0]
 np.testing.assert_allclose(pred.std(ddof=1),r.sd_nt,atol=1e-7)
 testmetrics.append(dict(flight=n,baseline_sd_nt=float(baseline.std(ddof=1)),fitted_sd_nt=float(pred.std(ddof=1)),duration_s=float(m.sum()/20)))

gx=np.linspace(-.25,1.75,55);gy=np.linspace(-1.3,1.3,55);xx,yy=np.meshgrid(gx,gy)
surface=np.sqrt(objective(np.stack([xx,yy],axis=-1)))
scan_frames=48;descent_frames=112;hold_frames=48;total=scan_frames+descent_frames+hold_frames;fps=16
indices=np.rint(np.expm1(np.linspace(0,np.log1p(len(trajectory)-1),descent_frames))).astype(int)
states=[]
for i in range(total):
 if i<scan_frames:
  index=min(31,int(i/scan_frames*32));pos=probes[index];phase='EXPLORE';iteration=0
 elif i<scan_frames+descent_frames:
  index=indices[i-scan_frames];pos=trajectory[index];phase='REFINE';iteration=int(index)
 else:pos=opt;phase='HOLD-OUT CHECK';iteration=len(trajectory)-1
 states.append(dict(frame=i,phase=phase,iteration=iteration,scale=float(pos[0]),weak_mode=float(pos[1]),objective_nt=float(np.sqrt(objective(pos))),
  **{f'coefficient_{j}':float(v) for j,v in enumerate(coeff(pos))}))
pd.DataFrame(states).to_csv(OUT/'animation_states.csv',index=False)
pd.DataFrame(testmetrics).to_csv(OUT/'heldout_metrics.csv',index=False)
np.savez_compressed(OUT/'objective_slice.npz',x=gx,y=gy,objective_nt=surface,directions_standardized=D,
 feature_scales=scale,fitted_coefficients=beta,gradient_path=trajectory,exploration_points=probes)

BG='#0B0816';FG='#F6F1FC';MUTED='#B7A9CB';GOLD='#F2CF81';PURPLE='#AC82E5';GRID='#352545'
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],
 'figure.facecolor':BG,'savefig.facecolor':BG,'text.color':FG,'axes.labelcolor':MUTED,
 'xtick.color':MUTED,'ytick.color':MUTED,'axes.edgecolor':GRID,'font.size':10,
 'animation.ffmpeg_path':'/opt/homebrew/bin/ffmpeg'})
cmap=LinearSegmentedColormap.from_list('violet-gold',[GOLD,'#BE91EB','#7750A1','#342044','#1A102A'])
fig=plt.figure(figsize=(12.8,7.2),dpi=100)
fig.text(.05,.94,'TL  /  calibration landscape',fontsize=25,color=FG)
fig.text(.05,.895,'FIT: FLIGHT 47     /     UNSEEN CHECKS: FLIGHTS 44 + 45',fontsize=10.5,color=MUTED)
ax=fig.add_axes([.005,.14,.70,.70],projection='3d',facecolor=BG)
zmin=float(surface.min());zmax=float(surface.max())
ax.plot_surface(xx,yy,surface,cmap=cmap,norm=Normalize(zmin,zmax),linewidth=0,antialiased=True,alpha=.88,rcount=38,ccount=38)
ax.contour(xx,yy,surface,zdir='z',offset=0,levels=np.linspace(zmin,zmax,10),cmap=cmap,linewidths=.7,alpha=.55)
for axis in [ax.xaxis,ax.yaxis,ax.zaxis]:
 axis.set_pane_color((.045,.026,.075,1));axis._axinfo['grid'].update(color=GRID,linewidth=.5)
ax.set(xlim=(-.25,1.75),ylim=(-1.3,1.3),zlim=(0,zmax*1.07))
ax.set_xlabel('Correction scale  /  0 = none, 1 = fitted',labelpad=8,fontsize=9)
ax.set_ylabel('Weak coefficient direction',labelpad=8,fontsize=9)
ax.set_zlabel('Source objective (nT)',labelpad=5,fontsize=9)
ax.set_xticks([0,.5,1,1.5]);ax.set_yticks([-1,0,1]);ax.tick_params(labelsize=8,pad=1)
ax.set_box_aspect((1.35,1,.7));ax.view_init(elev=29,azim=-53)
ax.scatter([1],[0],[np.sqrt(objective(opt))],marker='*',s=95,c=GOLD,edgecolors=FG,linewidths=.5,depthshade=False,zorder=10)
point=ax.scatter([],[],[],s=52,c=FG,edgecolors=GOLD,linewidths=1.5,depthshade=False,zorder=12)
samples=ax.scatter([],[],[],s=9,c=PURPLE,alpha=.5,depthshade=False)
trail,=ax.plot([],[],[],color=GOLD,lw=1.8,alpha=.95,zorder=11)
phase_text=fig.text(.05,.825,'',fontsize=10,color=GOLD)
score_text=fig.text(.05,.115,'',fontsize=15,color=GOLD)

# Side panel: fitted coefficient targets are constant; current candidates change.
barax=fig.add_axes([.785,.21,.17,.28],facecolor=BG)
names=['x','y','z','xx−zz','yy−zz','xy','xz','yz'];ys=np.arange(8)
alltheta=np.array([D@np.array([s['scale'],s['weak_mode']]) for s in states]);bound=max(np.max(abs(alltheta)),np.max(abs(theta)))*1.08
barax.barh(ys,theta,color=PURPLE,alpha=.23,height=.64)
bars=barax.barh(ys,np.zeros(8),color=GOLD,height=.26)
barax.axvline(0,c=GRID,lw=.8);barax.set_xlim(-bound,bound);barax.set_ylim(7.7,-.7);barax.set_yticks(ys,names,fontsize=9)
barax.set_xticks([-round(bound/2/10)*10,0,round(bound/2/10)*10]);barax.tick_params(labelsize=8,length=0)
for spine in barax.spines.values():spine.set_visible(False)
fig.text(.735,.555,'8 RESIDUAL TL COEFFICIENTS',fontsize=10,color=MUTED)
fig.text(.735,.52,'Standardized contributions (nT)',fontsize=9,color=MUTED)
fig.text(.735,.83,'SCATTER ABOVE 10 m',fontsize=11,color=FG)
validation=[]
for j,r in enumerate(testmetrics):
 y0=.75-j*.105
 fig.text(.735,y0,f'FLIGHT {r["flight"]}',fontsize=9.5,color=MUTED)
 value=fig.text(.825,y0-.015,'—',fontsize=23,color=GOLD)
 baseline=fig.text(.735,y0-.045,f'baseline {r["baseline_sd_nt"]:.1f} nT',fontsize=9,color=MUTED)
 validation.append(value)
fig.text(.735,.145,'Gold: current candidate   ·   Violet: frozen fit',fontsize=8,color=MUTED)
fig.text(.05,.057,'2D slice of an 8-parameter fit · Search replay on measured data · 8 Hz analysis bandwidth',fontsize=9,color=MUTED)
fig.text(.05,.028,'Exploratory calibration · Flight 38 static baseline held fixed · Absolute accuracy unverified',fontsize=9,color=MUTED)

def update(i):
 s=states[i];pos=np.array([s['scale'],s['weak_mode']]);z=s['objective_nt']
 point._offsets3d=([pos[0]],[pos[1]],[z+.7])
 if i<scan_frames:
  upto=min(32,int(i/scan_frames*32)+1);q=probes[:upto];samples._offsets3d=(q[:,0],q[:,1],np.sqrt(objective(q)))
  trail.set_data([],[]);trail.set_3d_properties([])
 else:
  end=(indices[min(i-scan_frames,descent_frames-1)] if i<scan_frames+descent_frames else len(trajectory)-1)
  path=trajectory[np.unique(np.rint(np.linspace(0,end,min(180,end+1))).astype(int))]
  trail.set_data(path[:,0],path[:,1]);trail.set_3d_properties(np.sqrt(objective(path))+.4)
 phase_text.set_text('EXPLORE  /  measured candidate scores' if s['phase']=='EXPLORE' else
  f'REFINE  /  gradient iteration {s["iteration"]:,}' if s['phase']=='REFINE' else 'HOLD-OUT CHECK  /  no test-flight refitting')
 score_text.set_text(f'Source objective  {z:5.1f} nT')
 for rect,v in zip(bars,D@pos):rect.set_width(v)
 for txt,r in zip(validation,testmetrics):txt.set_text(f'{r["fitted_sd_nt"]:.1f} nT' if s['phase']=='HOLD-OUT CHECK' else 'held out')
 for txt in validation:txt.set_fontsize(21 if s['phase']=='HOLD-OUT CHECK' else 12)
 ax.view_init(elev=29,azim=-53+14*i/max(total-1,1))

writer=FFMpegWriter(fps=fps,codec='libx264',bitrate=3500,extra_args=['-pix_fmt','yuv420p','-movflags','+faststart'])
print('Rendering',total,'frames; gradient steps',len(trajectory)-1,'minimum source objective',np.sqrt(objective(opt)),flush=True)
with writer.saving(fig,str(OUT/'tl_parameter_space.mp4'),dpi=100):
 for i in range(total):
  update(i);writer.grab_frame()
  if i%40==0:print('frame',i,flush=True)
update(total-1);fig.savefig(OUT/'tl_parameter_space_still.png',dpi=150,facecolor=BG)
plt.close(fig)
metadata={'source_flight':47,'heldout_flights':[44,45],'source_seconds':float(train.sum()/20),'frozen_model_sha256':modelhash,
 'model':'Flight38 ellipsoid + eight static residual TL47 terms. Not full dynamic TL.',
 'space':'Two-dimensional affine slice of all8 standardized coefficients: fitted direction and weakest orthogonal Hessian direction, both equal Euclidean coefficient distance. Other directions are not explored.',
 'objective':'sqrt(mean((bandpassed F38 − bandpassed X beta)^2) + lambda*||standardized beta||^2). This is a fitting objective, not true-field error, posterior probability or physical accuracy.',
 'search':'New deterministic Sobol32-candidate exploration; gradient descent starts at its lowest source-objective candidate, converges to existing frozen fit. Log-spaced iterations are sampled for animation; camera movement is presentation only. Not original calibration history.',
 'heldout_metric':'Within-flight SD on identical powered height>=10m masks,20Hz after8Hz vector low-pass. No test mean alignment, offset fitting or candidate selection on test outcomes.',
 'heldout_results':testmetrics,'ridge':lam,'gradient_iterations':len(trajectory)-1,
 'limitations':['Source47required declared relaxed height stability and has no independent scalar reference.',
 'Baseline38was calibrated approximately2m above terrace; ambient uniformity unverified.',
 'All recordings were previously examined; no prospectively blind experiment claimed.',
 'Narrow fitting valleys do not establish absolute calibration confidence. Source/score noise and real-field variation are confounded.',
 'Known vector filtering transient risk: recent audit found1.17nT RMS effect in retained source fit samples; heldout high windows have small order effects. Animation reproduces frozen fitting convention.']}
(OUT/'METHOD.json').write_text(json.dumps(metadata,indent=2))
assert modelhash==hashlib.sha256(modelpath.read_bytes()).hexdigest()
print('PASS: frozen coefficients reproduced; restricted minimum equals original fit; gradient objective monotonic; held-out SDs reproduce exports; model unchanged.',flush=True)
