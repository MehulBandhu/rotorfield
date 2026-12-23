"""4K objective-surface replay with actual conditional-bootstrap projections and held-out SDs."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
from matplotlib.colors import LinearSegmentedColormap,to_rgb
from mpl_toolkits.mplot3d.art3d import Line3DCollection

ROOT=Path(__file__).resolve().parent;OUT=ROOT/'explained_4k';OUT.mkdir(exist_ok=True)
data=np.load(ROOT/'objective_slice.npz');bootstrap_file=ROOT.parent/'results/flight47_selected_bootstrap.npz'
boot=np.load(bootstrap_file);meta=json.loads((ROOT/'METHOD.json').read_text())
modelpath=ROOT.parent/'results/flight47_frozen_models.json';modelhash=hashlib.sha256(modelpath.read_bytes()).hexdigest()
assert modelhash==meta['frozen_model_sha256']
xx,yy=np.meshgrid(data['x'],data['y']);xy=np.stack([xx,yy],axis=-1)
Q=np.c_[np.ones(xx.size),xx.ravel(),yy.ravel(),(xx*xx).ravel(),(xx*yy).ravel(),(yy*yy).ravel()]
q=np.linalg.lstsq(Q,data['objective_nt'].ravel()**2,rcond=None)[0]
np.testing.assert_allclose(Q@q,data['objective_nt'].ravel()**2,atol=1e-7)
C=np.array([[q[3],q[4]/2],[q[4]/2,q[5]]]);b=-q[1:3]/2;opt=np.linalg.solve(C,b)
np.testing.assert_allclose(opt,[1,0],atol=1e-8)
def score(p):return np.sqrt(np.maximum(q[0]-2*(np.asarray(p)@b)+np.einsum('...i,ij,...j->...',p,C,p),0))
height_scale=float(data['objective_nt'].max())
def xyz(p):
 p=np.asarray(p);return np.concatenate([p,(score(p)/height_scale+.004)[...,None]],axis=-1)
starts=data['exploration_points'];current=starts.copy();history=[current.copy()]
step=.95/np.linalg.eigvalsh(C).max()
for _ in range(200000):
 current=current-step*(current@C.T-b);history.append(current.copy())
 if np.max(np.linalg.norm(current-opt,axis=1))<1e-8:break
else:raise AssertionError('Replay failed to converge')
history=np.array(history);assert np.max(np.diff(score(history)**2,axis=0))<1e-7
idx=np.expm1(np.linspace(0,np.log1p(len(history)-1),320))
paths=np.array([np.column_stack([np.interp(idx,np.arange(len(history)),history[:,i,k]) for k in [0,1]]) for i in range(len(starts))])

# These points are actual resampled fits, projected into the same displayed two directions.
D=data['directions_standardized'];scaled=boot['coefficients']*data['feature_scales']
projection=scaled@np.linalg.pinv(D).T
assert projection.shape==(160,2) and np.isfinite(projection).all()
np.testing.assert_allclose((data['fitted_coefficients']*data['feature_scales'])@np.linalg.pinv(D).T,opt,atol=1e-8)
pd.DataFrame({'fit_direction':projection[:,0],'weak_direction':projection[:,1],'block_seconds':boot['block_seconds']}).to_csv(OUT/'bootstrap_projection.csv',index=False)
span=np.ptp(projection,axis=0);low=projection.min(axis=0)-span*.13;high=projection.max(axis=0)+span*.13
cx,cy=np.meshgrid(np.linspace(low[0],high[0],100),np.linspace(low[1],high[1],100))
kde=gaussian_kde(projection.T);density=kde(np.vstack([cx.ravel(),cy.ravel()])).reshape(cx.shape)

BG='#090613';FG='#F5F0FC';MUTED='#B7A9CB';VIOLET='#AE85E5';GOLD='#F7CE7D';WHITE='#FFF6E1';GRID='#362245'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'text.color':FG,'axes.labelcolor':MUTED,
 'xtick.color':MUTED,'ytick.color':MUTED,'axes.edgecolor':GRID,'savefig.facecolor':BG,'animation.ffmpeg_path':'/opt/homebrew/bin/ffmpeg'})
fig=plt.figure(figsize=(19.2,10.8),dpi=200,facecolor=BG)
fig.text(.055,.94,'TL parameter fit',fontsize=27,color=FG)
fig.text(.055,.895,'Objective surface · 2D slice of 8 coefficients',fontsize=12.5,color=MUTED)
fig.text(.055,.84,'OPTIMIZATION REPLAY',fontsize=10.5,color=GOLD)
ax=fig.add_axes([-.09,.08,.82,.76],projection='3d',facecolor=BG,computed_zorder=False)
ax.set_axis_off();ax.set_proj_type('ortho');ax.set_box_aspect((1.4,1,.65))
ax.set(xlim=(-.35,1.85),ylim=(-1.45,1.45),zlim=(-.10,1.1))
cmap=LinearSegmentedColormap.from_list('surface',['#9770BE','#573477','#27163C','#100B1C'])
z=score(xy)/height_scale;rgba=cmap(z)
edge=np.sin(np.pi*np.linspace(0,1,xx.shape[1]))[None,:]*np.sin(np.pi*np.linspace(0,1,xx.shape[0]))[:,None]
rgba[...,3]=.85*np.sqrt(edge)
ax.plot_surface(xx,yy,z,facecolors=rgba,shade=False,linewidth=0,antialiased=True,rcount=42,ccount=42,zorder=1)
mesh=[];colors=[]
for dim in [0,1]:
 for k in range(1,54,2):
  points=np.stack([xx[k,:],yy[k,:]],axis=-1) if dim==0 else np.stack([xx[:,k],yy[:,k]],axis=-1)
  mesh.append(xyz(points));colors.append((.64,.44,.88,.33*np.sin(np.pi*k/54)**.7))
ax.add_collection3d(Line3DCollection(mesh,colors=colors,linewidths=.5,zorder=3))
ax.contour(xx,yy,z,zdir='z',offset=-.075,levels=[.04,.08,.15,.25,.4,.6,.85],colors=[GRID],linewidths=.65,alpha=.35)
tails=[]
for width,opacity in [(7,.04),(2.8,.16),(.85,.9)]:
 artist=Line3DCollection([],linewidths=width,colors=[GOLD],zorder=5);ax.add_collection3d(artist,autolim=False);tails.append((artist,opacity))
heads=[]
for size,opacity,color in [(420,.025,GOLD),(135,.13,GOLD),(20,.9,WHITE),(4,1,WHITE)]:
 artist=ax.scatter([],[],[],s=size,c=color,depthshade=False,zorder=8);heads.append((artist,opacity,color))
target=xyz(opt)
for size,opacity in [(1200,.02),(450,.06),(130,.18),(28,.9),(5,1)]:
 ax.scatter([target[0]],[target[1]],[target[2]],s=size,c=GOLD if size>28 else WHITE,alpha=opacity,depthshade=False,zorder=7)
fig.text(.075,.18,'Lower surface = lower fitting cost',fontsize=11.5,color=GOLD)
fig.text(.075,.145,'Gold paths replay gradient descent on the measured objective',fontsize=10,color=MUTED)

# A Bayesian-style contour treatment, explicitly labelled with the analysis actually performed.
fig.text(.72,.84,'Coefficient stability',fontsize=17,color=FG)
fig.text(.72,.797,'160 conditional bootstrap refits',fontsize=10.5,color=MUTED)
cloud=fig.add_axes([.745,.43,.205,.32],facecolor=BG)
dcmap=LinearSegmentedColormap.from_list('bootstrap',[BG,'#28143E','#5F3B80','#AF81D3'])
cloud.contourf(cx,cy,density,levels=np.linspace(0,density.max(),20),cmap=dcmap,alpha=.65)
cloud.contour(cx,cy,density,levels=density.max()*np.array([.1,.3,.6,.85]),colors=[VIOLET],linewidths=.65,alpha=.65)
cloud.scatter(projection[:,0],projection[:,1],s=8,c='#E7D7F8',alpha=.42,edgecolors='none',zorder=4)
cloud.scatter([1],[0],s=25,c=GOLD,edgecolors=WHITE,linewidths=.6,zorder=6)
highlight=cloud.scatter([],[],s=14,c=GOLD,alpha=.75,edgecolors='none',zorder=5)
cloud.set(xlim=(low[0],high[0]),ylim=(low[1],high[1]));cloud.set_xlabel('Fit direction',fontsize=10);cloud.set_ylabel('Weak direction',fontsize=10,labelpad=6)
cloud.tick_params(labelsize=9,length=3);cloud.spines[['top','right']].set_visible(False)
cloud.set_xticks([.85,.95,1.05]);cloud.set_yticks([-.10,-.05,0,.05])

metrics=meta['heldout_results']
fig.text(.72,.33,'HELD-OUT SCATTER',fontsize=11,color=FG)
for j,r in enumerate(metrics):
 y=.267-j*.066
 fig.text(.72,y,f'Flight {r["flight"]}',fontsize=11,color=MUTED)
 fig.text(.813,y,f'{r["baseline_sd_nt"]:.1f}',fontsize=16,color=MUTED)
 fig.text(.861,y,'→',fontsize=16,color=MUTED)
 fig.text(.89,y,f'{r["fitted_sd_nt"]:.1f} nT',fontsize=16,color=GOLD)
fig.text(.72,.14,'Within-flight SD above 10 m · 8 Hz bandwidth',fontsize=9.5,color=MUTED)
fig.text(.055,.075,'Fit: Flight 47    ·    Checks: Flights 44 + 45    ·    Flight 38 static baseline held fixed',fontsize=10.5,color=MUTED)
fig.text(.055,.037,'Ridge-regression fit; animated search replay    ·    Bootstrap spread is conditional    ·    Absolute accuracy unverified',fontsize=9.5,color=MUTED)

fps=20;duration=12;frames=fps*duration;phases=np.mod(np.arange(len(paths))*.61803398875,1)
def rgba_of(color,opacity):return np.column_stack([np.tile(to_rgb(color),(len(opacity),1)),opacity])
def update(frame):
 phase=frame/frames;local=(phase+phases)%1;alpha=np.minimum(np.clip(local/.08,0,1),np.clip((1-local)/.14,0,1))
 positions=[];segments=[]
 for i,t in enumerate(local):
  s=t*(paths.shape[1]-1);a=int(s);b=min(a+1,paths.shape[1]-1);f=s-a
  point=paths[i,a]*(1-f)+paths[i,b]*f;positions.append(xyz(point))
  segments.append(xyz(np.vstack([paths[i,max(0,a-16):a+1],point])))
 positions=np.array(positions)
 for artist,opacity in tails:artist.set_segments(segments);artist.set_colors(rgba_of(GOLD,alpha*opacity))
 for artist,opacity,color in heads:
  artist._offsets3d=(positions[:,0],positions[:,1],positions[:,2]);artist.set_facecolors(rgba_of(color,alpha*opacity));artist.set_edgecolors('none')
 # Highlight existing refits only; their positions and density do not move or change.
 first=int(phase*len(projection));subset=(first+np.arange(12)*13)%len(projection);highlight.set_offsets(projection[subset])
 ax.view_init(elev=35+2*np.sin(2*np.pi*phase),azim=-51+9*np.cos(2*np.pi*phase))

update(64)
fig.savefig(OUT/'tl-calibration-poster-4k.jpg',dpi=200,facecolor=BG,pil_kwargs={'quality':95})
fig.savefig(OUT/'tl-calibration-poster-4k.png',dpi=200,facecolor=BG)
writer=FFMpegWriter(fps=fps,codec='libx264',extra_args=['-crf','19','-preset','fast','-pix_fmt','yuv420p','-movflags','+faststart'])
print('Rendering4K:',frames,'frames;',len(projection),'real bootstrap refits;',len(history)-1,'verified gradient steps',flush=True)
with writer.saving(fig,str(OUT/'tl-calibration-explained-4k.mp4'),dpi=200):
 for i in range(frames):
  update(i);writer.grab_frame()
  if i%30==0:print('frame',i,flush=True)
plt.close(fig)
method={'source_model_sha256':modelhash,'bootstrap_source':bootstrap_file.relative_to(ROOT.parents[3]).as_posix(),'bootstrap_sha256':hashlib.sha256(bootstrap_file.read_bytes()).hexdigest(),
 'render':'3840x2160,12s,20fps. Objective-surface search replay plus actual resampled coefficient fits and existing held-out SDs.',
 'surface':'Original measured two-direction slice through an8-parameter regularized least-squares objective. Height is square root of penalized fitting objective divided by fixed display scale. It is neither a geographical surface nor a probability density.',
 'search':'The original calibration used ridge regression. Gold paths are newly computed illustrative gradient-descent replays on that actual objective, not original optimizer logs or Bayesian particles.',
 'bootstrap':'160 existing moving-block refits (80each6s/12s), conditional on fixed Flight38 baseline, model, regularisation and feature reference. All8 coefficients varied in those fits; shown coordinates are their least-squares projection onto the displayed two directions, not a joint8D confidence region.',
 'contours':'Scott-bandwidth Gaussian KDE of the projected bootstrap refits, for visualisation. No credible-level or probability-calibration claim. Points are not MCMC samples or Bayesian posterior draws.',
 'heldout_metric':meta['heldout_metric'],'heldout_results':metrics,'limitations':meta['limitations'],
 'bayesian_inference_performed':False,'original_data_or_parameters_modified':False}
(OUT/'METHOD.json').write_text(json.dumps(method,indent=2))
assert modelhash==hashlib.sha256(modelpath.read_bytes()).hexdigest()
print('PASS:4K export, original surface reproduced, actual160bootstrap projections, no Bayesian claim, unchanged frozen parameters.',flush=True)
