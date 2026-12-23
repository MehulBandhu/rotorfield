"""Text-free hero loop: real gradient paths on the saved TL fitting-objective slice."""
from pathlib import Path
import json,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
from matplotlib.colors import LinearSegmentedColormap
from mpl_toolkits.mplot3d.art3d import Line3DCollection

ROOT=Path(__file__).resolve().parent;OUT=ROOT/'website';OUT.mkdir(exist_ok=True)
data=np.load(ROOT/'objective_slice.npz');original_method=json.loads((ROOT/'METHOD.json').read_text())
model=ROOT.parent/'results/flight47_frozen_models.json';modelhash=hashlib.sha256(model.read_bytes()).hexdigest()
assert modelhash==original_method['frozen_model_sha256']
xx,yy=np.meshgrid(data['x'],data['y']);xy=np.stack([xx,yy],axis=-1)
# Recover and check the exact quadratic from the already exported measured objective.
Q=np.column_stack([np.ones(xx.size),xx.ravel(),yy.ravel(),(xx*xx).ravel(),(xx*yy).ravel(),(yy*yy).ravel()])
q=np.linalg.lstsq(Q,data['objective_nt'].ravel()**2,rcond=None)[0]
np.testing.assert_allclose(Q@q,data['objective_nt'].ravel()**2,atol=1e-7)
C=np.array([[q[3],q[4]/2],[q[4]/2,q[5]]]);b=-q[1:3]/2;opt=np.linalg.solve(C,b)
assert np.linalg.eigvalsh(C).min()>0
np.testing.assert_allclose(opt,[1,0],atol=1e-8)
def score(p):return np.sqrt(np.maximum(q[0]-2*(np.asarray(p)@b)+np.einsum('...i,ij,...j->...',p,C,p),0))
height_scale=float(data['objective_nt'].max());offset=.004
def xyz(p):
 p=np.asarray(p);return np.concatenate([p,(score(p)/height_scale+offset)[...,None]],axis=-1)

# Each tracer is an independent actual gradient-descent replay, not a posterior sample.
starts=data['exploration_points'];points=starts.copy();history=[points.copy()]
step=.95/np.linalg.eigvalsh(C).max()
for _ in range(200000):
 points=points-step*(points@C.T-b);history.append(points.copy())
 if np.max(np.linalg.norm(points-opt,axis=1))<1e-8:break
else:raise AssertionError('Gradient paths did not converge')
history=np.asarray(history);energy=score(history)**2
assert np.max(np.diff(energy,axis=0))<1e-7
indices=np.expm1(np.linspace(0,np.log1p(len(history)-1),320))
paths=np.stack([np.column_stack([np.interp(indices,np.arange(len(history)),history[:,i,k]) for k in [0,1]]) for i in range(len(starts))])
np.testing.assert_allclose(paths[:,-1],np.tile(opt,(len(starts),1)),atol=1e-7)

BG='#090613';VIOLET='#9870D8';GOLD='#F8CF7B';WHITE='#FFF4D7'
fig=plt.figure(figsize=(16,9),dpi=120,facecolor=BG)
ax=fig.add_axes([-.07,-.10,1.14,1.20],projection='3d',facecolor=BG,computed_zorder=False)
ax.set_axis_off();ax.set_proj_type('ortho');ax.set_box_aspect((1.4,1,.64))
ax.set(xlim=(-.35,1.85),ylim=(-1.45,1.45),zlim=(-.10,1.1))
cm=LinearSegmentedColormap.from_list('hero',['#8E67B7','#58357A','#28163D','#100B1C'])
z=score(xy)/height_scale
rgba=cm(z);edge=np.sin(np.pi*np.linspace(0,1,xx.shape[1]))[None,:]*np.sin(np.pi*np.linspace(0,1,xx.shape[0]))[:,None]
rgba[...,3]=.84*np.sqrt(edge)
ax.plot_surface(xx,yy,z,facecolors=rgba,shade=False,linewidth=0,antialiased=True,rcount=42,ccount=42,zorder=1)

# Fine violet lattice, with a soft underglow; the surface itself stays unchanged.
lines=[];linecolors=[]
for axis in [0,1]:
 for k in range(1,54,2):
  p=np.stack([xx[k,:],yy[k,:]],axis=-1) if axis==0 else np.stack([xx[:,k],yy[:,k]],axis=-1)
  lines.append(xyz(p));alpha=.32*np.sin(np.pi*k/54)**.7
  linecolors.append((.63,.43,.88,alpha))
ax.add_collection3d(Line3DCollection(lines,colors=[(r,g,b,a*.12) for r,g,b,a in linecolors],linewidths=3.5,zorder=2))
ax.add_collection3d(Line3DCollection(lines,colors=linecolors,linewidths=.47,zorder=3))
ax.contour(xx,yy,z,zdir='z',offset=-.075,levels=[.04,.08,.15,.25,.4,.6,.85],colors=['#42264F'],linewidths=.65,alpha=.28)

tails=[]
for width,alpha in [(7.5,.035),(3.1,.15),(.85,.85)]:
 col=Line3DCollection([],linewidths=width,colors=[GOLD],zorder=5);ax.add_collection3d(col,autolim=False);tails.append((col,alpha))
heads=[]
for size,alpha,color in [(480,.025,GOLD),(160,.10,GOLD),(25,.8,WHITE),(5,1,WHITE)]:
 artist=ax.scatter([],[],[],s=size,c=color,alpha=alpha,depthshade=False,zorder=8);heads.append((artist,size,alpha,color))
target_xyz=xyz(opt)
for size,alpha in [(1600,.015),(650,.035),(240,.10),(40,.65),(8,1)]:
 ax.scatter([target_xyz[0]],[target_xyz[1]],[target_xyz[2]],s=size,c=GOLD if size>40 else WHITE,alpha=alpha,depthshade=False,zorder=7)
rings=[]
for _ in range(3):
 line,=ax.plot([],[],[],c=GOLD,lw=.9,zorder=6);rings.append(line)

duration=12;fps=20;frames=duration*fps;count=len(paths)
golden=np.mod(np.arange(count)*.61803398875,1)
def rgba_of(color,alpha):
 from matplotlib.colors import to_rgb
 return np.column_stack([np.tile(to_rgb(color),(len(alpha),1)),alpha])
def update(frame):
 phase=frame/frames
 local=(phase+golden)%1
 alpha=np.minimum(np.clip(local/.08,0,1),np.clip((1-local)/.14,0,1))
 pos=[];segments=[]
 for i,t in enumerate(local):
  sample=t*(paths.shape[1]-1);id0=int(sample);id1=min(id0+1,paths.shape[1]-1);weight=sample-id0
  p=paths[i,id0]*(1-weight)+paths[i,id1]*weight;pos.append(xyz(p))
  first=max(0,id0-16);seg=np.vstack([paths[i,first:id0+1],p]);segments.append(xyz(seg))
 pos=np.array(pos)
 for col,base_alpha in tails:
  col.set_segments(segments);col.set_colors(rgba_of(GOLD,alpha*base_alpha))
 for artist,size,base_alpha,color in heads:
  artist._offsets3d=(pos[:,0],pos[:,1],pos[:,2]);artist.set_alpha(None);artist.set_facecolors(rgba_of(color,alpha*base_alpha));artist.set_edgecolors('none')
 angle=np.linspace(0,2*np.pi,100)
 for j,line in enumerate(rings):
  t=(3*phase+j/3)%1;r=.018+.13*t
  p=opt+np.column_stack([np.cos(angle)*r,np.sin(angle)*r]);points=xyz(p)
  line.set_data(points[:,0],points[:,1]);line.set_3d_properties(points[:,2]);line.set_alpha(.30*(1-t)**2)
 ax.view_init(elev=35+2*np.sin(2*np.pi*phase),azim=-51+9*np.cos(2*np.pi*phase))

writer=FFMpegWriter(fps=fps,codec='libx264',extra_args=['-crf','19','-preset','medium','-pix_fmt','yuv420p','-movflags','+faststart'])
update(64);fig.savefig(OUT/'tl-optimisation-poster.jpg',dpi=120,facecolor=BG,pil_kwargs={'quality':94})
fig.savefig(OUT/'tl-optimisation-poster.png',dpi=120,facecolor=BG)
print('Rendering text-free loop:',frames,'frames, actual gradient steps',len(history)-1,flush=True)
with writer.saving(fig,str(OUT/'tl-optimisation.mp4'),dpi=120):
 for i in range(frames):
  update(i);writer.grab_frame()
  if i%40==0:print('frame',i,flush=True)
assert not any(axis.get_visible() for axis in [ax.xaxis,ax.yaxis,ax.zaxis]) or not ax.axison
plt.close(fig)
metadata={'source':'../objective_slice.npz','source_model_sha256':modelhash,
 'render':'1920x1080,12s,20fps,no visible labels or text; dark violet/gold/ivory palette.',
 'geometry':'Original measured residualTL fitting-objective slice; vertical coordinate is source objective divided by a fixed display scale. No surface deformation.',
 'trajectories':'32 independent actual gradient-descent paths, from the original saved Sobol starting points. All objectives decrease monotonically and all paths converge to the frozen optimum.',
 'loop':'Each tracer repeats one optimization with staggered phases and endpoint fades. Log-spaced optimizer steps are interpolated for display. Tracer count, glow, rings, camera and timing are presentation, not posterior probabilities, sensor motion or uncertainty.',
 'limits':original_method['limitations'],'absolute_accuracy':'Unverified; this is an optimization visualization of an exploratory candidate, not physical accuracy evidence.'}
(OUT/'METHOD.json').write_text(json.dumps(metadata,indent=2))
assert modelhash==hashlib.sha256(model.read_bytes()).hexdigest()
print('PASS: source surface reproduced;32 genuine descending optimization paths; fixed model unchanged; zero visible text.',flush=True)
