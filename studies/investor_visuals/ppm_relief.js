// Orthographic PPM plot. Uses no external code in the browser.
// From the repository root with Node and sharp installed:
// node studies/investor_visuals/ppm_relief.js
// node studies/investor_visuals/ppm_relief.js docs/assets/ppm-detrended-3d.png -17 46 2 delta
(function () {
'use strict';
const W=1200,H=690, xs=[0,1,2,3,4,5,6,7,8,9], ys=[0,1,2,3.25,4.75];
const dark='#0d1117', fg='#e2e9f0', faint='#aabac9', pi=Math.PI;
const clamp=(v,a,b)=>Math.min(b,Math.max(a,v));
const radians=a=>a*pi/180;
const rr=v=>Math.round(100*v)/100;

// The same continuous scale drives the surface and the slim vertical axis.
// Match the survey's indigo and steel blues, with a soft grey centre and red high end.
const colours=['#273e82','#3e69ac','#709bd0','#a6bfdc','#d0d6e1',
               '#deb7b8','#d78480','#bd535a','#82334c'];
const ramp=colours.map(c=>[1,3,5].map(i=>parseInt(c.slice(i,i+2),16)));
const steps=2048;
function pigment(t){
  const end=ramp.length-1,f=clamp(t,0,1)*end,i=Math.min(end-1,Math.floor(f)),u=f-i;
  return ramp[i].map((a,j)=>{
    const b=ramp[i+1][j],m=(b-ramp[Math.max(0,i-1)][j])/2,n=(ramp[Math.min(end,i+2)][j]-a)/2;
    return a+u*(m+u*(3*(b-a)-2*m-n+u*(2*(a-b)+m+n)));
  });
}
const palette=Uint8ClampedArray.from(Array.from({length:steps+1},(_,i)=>pigment(i/steps)).flat());
const stops=Array.from({length:65},(_,i)=>{
  const rgb=pigment(i/64).map(Math.round);
  return '<stop offset="'+(100*i/64)+'%" stop-color="rgb('+rgb.join(',')+')"/>';
}).join('');

// Piecewise cubic Hermite interpolation with slope limiting, first along rows
// then between them. No support beyond the first and last sampling stations.
function sample(u,v,n) {
  const N=v.length-1, h=u.slice(1).map((x,i)=>x-u[i]);
  const sec=h.map((d,i)=>(v[i+1]-v[i])/d);
  const end=(a,b,c,d)=>{
    const m=((2*c+d)*a-c*b)/(c+d);
    return m*a<=0?0:Math.sign(a)*Math.min(Math.abs(m),3*Math.abs(a));
  };
  const m=[end(sec[0],sec[1],h[0],h[1])];
  for(let j=1;j<N;j++){
    const a=sec[j-1], b=sec[j], c=2*h[j]+h[j-1],d=h[j]+2*h[j-1];
    m.push(a*b<=0?0:(c+d)/(c/a+d/b));
  }
  m.push(end(sec[N-1],sec[N-2],h[N-1],h[N-2]));
  let k=0;
  return Float64Array.from({length:n+1},(_,i)=>{
    const x=i*u[N]/n;
    while(k+1<N && x>u[k+1])k++;
    const t=(x-u[k])/h[k],s=1-t;
    return (1+2*t)*s*s*v[k]+(1+2*s)*t*t*v[k+1]+h[k]*t*s*(m[k]*s-m[k+1]*t);
  });
}

function survey(raw) {
  const rows=raw.trim().split(/\r?\n/).slice(1).map(r=>r.split(',').map(Number));
  if(rows.length!==50 || rows.some(([r,x,n,z],i)=>r!==1+Math.floor(i/10)||x!==i%10+1||!Number.isFinite(z)))
    throw Error('Expected the 5 by 10 PPM station table in row order.');
  return rows.map(r=>r[3]);
}

// On this complete, equally weighted grid the centred x,y columns are orthogonal.
// This optional plane removes a spatial trend only. No source is attributed to a car.
function detrend(B){
  const mean=B.reduce((a,b)=>a+b,0)/B.length;
  const cy=ys.reduce((a,b)=>a+b,0)/ys.length;
  const x=B.map((_,k)=>k%10-4.5),y=B.map((_,k)=>ys[Math.floor(k/10)]-cy);
  const slope=u=>u.reduce((s,q,k)=>s+q*(B[k]-mean),0)/u.reduce((s,q)=>s+q*q,0);
  const a=slope(x), b=slope(y);
  return B.map((v,k)=>v-mean-a*x[k]-b*y[k]);
}
function mesh(raw,detail=5,delta=false) {
  const B=delta?detrend(raw):raw;
  const nx=36*detail,ny=19*detail,n=(nx+1)*(ny+1);
  const tab=ys.map((_,i)=>sample(xs,B.slice(10*i,10*i+10),nx));
  const Z=new Float64Array(n),L=new Float64Array(n),U=new Float64Array(n),V=new Float64Array(n);
  const z=delta?b=>(b+15)*.087:b=>(b-41860)*.045;
  for(let i=0;i<=nx;i++){
    const v=sample(ys,tab.map(r=>r[i]),ny);
    for(let j=0;j<=ny;j++){
      const k=i+(nx+1)*j;
      Z[k]=z(v[j]); U[k]=i*9/nx; V[k]=j*4.75/ny;
    }
  }
  for(let j=0;j<=ny;j++) for(let i=0;i<=nx;i++){
    const k=i+(nx+1)*j,d=nx+1;
    const dx=(Z[i<nx?k+1:k]-Z[i>0?k-1:k])*nx/9/(i>0&&i<nx?2:1);
    const dy=(Z[j<ny?k+d:k]-Z[j>0?k-d:k])*ny/4.75/(j>0&&j<ny?2:1);
    // Modest fixed lighting for relief. Only the field determines the hue.
    const inv=1/Math.sqrt(1+dx*dx+dy*dy);
    const diffuse=clamp((.49*dx-.68*dy+.55)*inv,0,1);
    L[k]=1+.27*(diffuse-.55);
  }
  const low=Math.min(...B),high=Math.max(...B);
  for(let k=0;k<n;k++) if(Z[k]<z(low)-1e-7||Z[k]>z(high)+1e-7)throw Error('interpolation out of range');
  const sites=B.map((b,k)=>{
    const i=xs[k%10]*detail*4, j=ys[Math.floor(k/10)]*detail*4;
    const p=i+j*(nx+1);
    if(Math.abs(Z[p]-z(b))>1e-7) throw Error('misplaced sample');
    return p;
  });
  const [lo,hi]=delta?[-15,15]:[41865,41925];
  const q=Z.map(h=>steps*clamp((h-z(lo))/(z(hi)-z(lo)),0,1));
  return {Z,L,U,V,z,nx,ny,n,sites,B,delta,lo,hi,q};
}

// Triangle rasterisation with a depth buffer. Light and position are interpolated
// across a triangle. The station lattice is drawn independently of the render mesh.
function raster(m,px,py,dep,s) {
  const w=Math.round(W*s),h=Math.round(H*s),bytes=new Uint8ClampedArray(4*w*h);
  const depth=new Float32Array(w*h).fill(-Infinity);
  const {nx,ny,L,q}=m;
  function face(a,b,c){
    const ax=s*px[a], ay=s*py[a], bx=s*px[b], by=s*py[b], cx=s*px[c],cy=s*py[c];
    const x0=Math.max(0,Math.ceil(Math.min(ax,bx,cx))),x1=Math.min(w-1,Math.max(ax,bx,cx));
    const y0=Math.max(0,Math.ceil(Math.min(ay,by,cy))),y1=Math.min(h-1,Math.max(ay,by,cy));
    const det=(by-cy)*(ax-cx)+(cx-bx)*(ay-cy);
    if(Math.abs(det)<1e-8)return;
    const du=(by-cy)/det, dv=(cy-ay)/det, eu=(cx-bx)/det,ev=(ax-cx)/det;
    for(let y=y0;y<=y1;++y){
      let u=du*(x0-cx)+eu*(y-cy),v=dv*(x0-cx)+ev*(y-cy);
      for(let x=x0;x<=x1;++x,u+=du,v+=dv){
        const t=1-u-v;
        if(u< -1e-7 || v< -1e-7 || t< -1e-7)continue;
        const d=dep[a]*u+dep[b]*v+dep[c]*t, pos=x+y*w;
        if(d<depth[pos])continue;
        depth[pos]=d;
        const shade=L[a]*u+L[b]*v+L[c]*t;
        const offset=pos*4;
        const index=3*Math.round(q[a]*u+q[b]*v+q[c]*t);
        bytes[offset]=palette[index]*shade;
        bytes[offset+1]=palette[index+1]*shade;
        bytes[offset+2]=palette[index+2]*shade;
        bytes[offset+3]=255;
      }
    }
  }
  for(let j=0;j<ny;j++) for(let i=0;i<nx;i++){
    const k=i+(nx+1)*j;
    face(k,k+1,k+nx+2);
    face(k,k+nx+2,k+nx+1);
  }
  return {w,h,bytes,depth};
}

function draw(m,az,el,scale) {
  const {n,nx,ny,Z,U,V,z,sites,delta}=m;
  const topField=m.hi;
  const A=radians(az),E=radians(el),ca=Math.cos(A),sa=Math.sin(A),ce=Math.cos(E),se=Math.sin(E);
  // Project first, then fit the actual data surface and its three axes.
  const coord=(x,y,h)=>[x*ca+y*sa,(x*sa-y*ca)*se-h*ce,(x*sa-y*ca)*ce+h*se];
  const px=new Float64Array(n),py=new Float64Array(n),dep=new Float64Array(n);
  const right=az>=0,side=right?9:0,other=9-side;
  let l=Infinity,r=-Infinity,t=Infinity,b=-Infinity;
  function bounds([x,y]){l=Math.min(l,x);r=Math.max(r,x);t=Math.min(t,y);b=Math.max(b,y)}
  for(let k=0;k<n;k++){
    const pt=coord(U[k],V[k],Z[k]);bounds(pt);
    px[k]=pt[0];py[k]=pt[1];dep[k]=pt[2];
  }
  for(const x of [0,9])for(const y of [0,4.75])bounds(coord(x,y,0));
  bounds(coord(side,4.75,z(topField)));
  const sc=Math.min((W-240)/(r-l),(H-175)/(b-t));
  const ox=W/2-(r+l)*sc/2-50*clamp(az/9,-1,1),oy=H/2-(b+t)*sc/2-15;
  const point=(x,y,h=0)=>{let [a,b]=coord(x,y,h);return [ox+a*sc,oy+b*sc]};
  for(let k=0;k<n;k++){px[k]=px[k]*sc+ox;py[k]=py[k]*sc+oy}
  let back='',front='';
  function ln([a,b],[x,y],col='#627586',wd=1,op=1,dash='') {
    return '<path d="M'+rr(a)+' '+rr(b)+' L'+rr(x)+' '+rr(y)+'" fill="none" stroke="'+col+'" stroke-width="'+wd+'" opacity="'+op+'" '+(dash?'stroke-dasharray="'+dash+'"':'')+'/>';
  }
  function label([x,y],txt,size=21,anchor='middle',col=faint,rot=0) {
    return '<text transform="translate('+rr(x)+' '+rr(y)+') rotate('+rr(rot)+')" y="'+rr(.34*size)+'" fill="'+col+'" text-anchor="'+anchor+'" font-size="'+size+'" font-family="Helvetica,Arial,sans-serif">'+txt+'</text>';
  }
  // Thin base grid with a vertical nanotesla scale.
  for(const x of xs) back+=ln(point(x,0),point(x,4.75),'#667f96',1,.32);
  for(const y of ys) back+=ln(point(0,y),point(9,y),'#667f96',1,.32);
  for(const x of xs){
    const [a,b]=point(x,0);
    front+=ln([a,b],[a,b+6],'#94a8ba')+label([a,b+24],x+1);
  }
  const sideSign=right?1:-1;
  ys.forEach((y,j)=>{
    const [a,b]=point(side,y);
    front+=ln([a,b],[a+sideSign*7,b],'#94a8ba')+label([a+sideSign*22,b+6],j+1);
  });
  const [ax,ay]=point(4.5,0);
  front+=label([ax,ay+63],'Station along the row',23,'middle',fg,Math.atan2(sa*se,ca)*180/pi);
  const [rx,ry]=point(side,2.375);
  front+=label([rx+sideSign*73,ry+20],'Row',23,'middle',fg);
  const [zx,zy]=point(side,4.75);
  const [tx,ty]=point(side,4.75,z(topField));
  back+=ln([zx,zy],[tx,ty],'#869eb1',1.3);
  front+=label([tx+sideSign*13,ty-15],delta?'ΔB (nT)':'B (nT)',22,right?'start':'end',fg);
  // Extend the field axis outwards so the colour key never hides a station.
  const edge=tx+sideSign*9, bottom=point(side,4.75,z(m.lo))[1];
  const keyId=delta?'ppm-delta-scale':'ppm-total-scale';
  front+='<defs><linearGradient id="'+keyId+'" x1="0" x2="0" y1="1" y2="0">'+stops+'</linearGradient></defs>'+
    '<rect x="'+rr(edge-4)+'" y="'+rr(ty)+'" width="8" height="'+rr(bottom-ty)+'" fill="url(#'+keyId+')"/>';
  const compact=(zy-ty)/(delta?6:6.5)<22;
  const ticks=delta?(compact?[-10,0,10]:[-10,-5,0,5,10]):
    (compact?[41880,41900,41920]:[41870,41880,41890,41900,41910,41920]);
  for(const field of ticks){
    const [a,b]=point(side,4.75,z(field));
    const ux=side+(other-side)*.065;
    back+=ln([a,b],point(ux,4.75,z(field)),'#8197ab',.95,.45,'4 6');
    front+=ln([edge+sideSign*4,b],[edge+sideSign*10,b],'#94a8ba')+
      label([a+sideSign*26,b],delta?(field>0?'+':'')+field.toString().replace('-','−'):field.toLocaleString('en-US'),20,right?'start':'end');
  }
  for(const k of sites) {
    if(V[k]===0 || U[k]===side) back+=ln(point(U[k],V[k]),[px[k],py[k]],'#7994aa',1,.45);
  }
  const rgba=raster(m,px,py,dep,scale);
  function visible(k){
    let x=Math.round(px[k]*scale),y=Math.round(py[k]*scale);
    return dep[k]>=rgba.depth[x+y*rgba.w]-.11;
  }
  function curve(runs,outer){
    let d='',open=false;
    for(const k of runs) {
      if(!visible(k)){open=false;continue}
      d+=(open?'L':'M')+rr(px[k])+' '+rr(py[k]);open=true;
    }
    return '<path d="'+d+'" fill="none" stroke="'+(outer?'#dae6f1':'#203549')+'" stroke-opacity="'+(outer?.62:.44)+'" stroke-width="'+(outer?1.45:1.05)+'" stroke-linejoin="round"/>';
  }
  for(const x of xs)front+=curve(Array.from({length:ny+1},(_,j)=>j*(nx+1)+x*(nx/9)),x===0||x===9);
  for(const y of ys)front+=curve(Array.from({length:nx+1},(_,i)=>Math.round(y*ny/4.75)*(nx+1)+i),y===0||y===4.75);
  const dots=[];
  sites.forEach((k,i)=>{
    if(!visible(k))return;
    dots.push([rr(px[k]),rr(py[k]),i]);
    front+='<circle cx="'+rr(px[k])+'" cy="'+rr(py[k])+'" r="3.95" stroke="#182635" stroke-width="1.5" fill="#f4f8fb"/>';
  });
  const svg=(src)=>'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="'+W+'" height="'+H+'" viewBox="0 0 '+W+' '+H+'"><rect width="100%" height="100%" fill="'+dark+'"/>'+back+'<image xlink:href="'+src+'" width="'+W+'" height="'+H+'"/>'+front+'</svg>';
  return {rgba,dots,svg,back,front};
}

function enhance(img,B) {
  const host=document.createElement('div');
  host.className='ppm-view';
  host.innerHTML=`
<style>
.ppm-view{margin:0 0 14px;border:1px solid var(--border,#303944);border-radius:6px;overflow:hidden;background:#0d1117;color:#c1ccd8}
.ppm-view .tray{display:flex;align-items:center;gap:6px;flex-wrap:wrap;padding:9px 12px;border-bottom:1px solid #303943;font-size:13px}
.ppm-view button{font:inherit;color:#b4bfce;border:1px solid transparent;background:none;cursor:pointer;padding:5px 10px;border-radius:5px}
.ppm-view button[aria-pressed=true]{color:#fff;border-color:#45515e;background:#243140}
.ppm-view button:hover{color:#fff;background:#1c2733}
.ppm-view .stage{position:relative;width:100%;aspect-ratio:1200/690;touch-action:none;cursor:grab;user-select:none}
.ppm-view .stage:active{cursor:grabbing}
.ppm-view .stage:focus-visible{outline:2px solid #9cbed7;outline-offset:-3px}
.ppm-view svg,.ppm-view canvas{position:absolute;inset:0;width:100%;height:100%;pointer-events:none}
.ppm-view .readout{display:flex;justify-content:space-between;gap:8px;flex-wrap:wrap;align-items:center;padding:8px 15px 11px;font-size:13px;color:#a7b4c3;font-variant-numeric:tabular-nums}
.ppm-view output{color:#e1eaf1}
.ppm-view .reset{margin-left:auto}
@media(max-width:480px){.ppm-view .tray{gap:2px;padding:6px 4px}.ppm-view button{padding:5px 6px}.ppm-view .readout{gap:2px;padding:5px 9px 9px}}
</style>
<div class="tray" role="group" aria-label="Ground survey views"><button type="button" aria-pressed="true">Measured field</button><button type="button" aria-pressed="false">Trend removed</button><button class="reset" type="button">Reset view</button></div>
<div tabindex="0" class="stage" aria-label="3D magnetic field. Drag or use the arrow keys to change the view. Use the bracket keys to inspect each survey point.">
<svg viewBox="0 0 1200 690" aria-hidden="true"></svg><canvas aria-hidden="true"></canvas><svg viewBox="0 0 1200 690" aria-hidden="true"></svg></div>
<div class="readout"><span>Drag to rotate · Select a point</span><output></output></div>`;
  const stage=host.querySelector('.stage'),out=host.querySelector('output');
  const [back,front]=host.querySelectorAll('svg'),canvas=host.querySelector('canvas');
  const ctx=canvas.getContext('2d');
  if(!ctx)return;
  const [total,delta,reset]=host.querySelectorAll('button');
  const alternative=document.querySelector('img[src$="ppm-detrended-3d.webp"]')?.closest('details');
  const caption=img.nextElementSibling;
  const original=caption?.textContent;
  const models=[mesh(B,5,false),mesh(B,5,true)];
  let mode=0,az=-19,el=40,drag=null,frame=0,dots=[],sel=null,focus=null,changed=false;
  const fmt=x=>x.toLocaleString('en-US',{minimumFractionDigits:3,maximumFractionDigits:3});
  function show(i) {
    sel=i;
    const pt=dots.find(d=>d[2]===sel);
    focus.style.display=pt?'':'none';
    if(pt){
      focus.setAttribute('cx',pt[0]);focus.setAttribute('cy',pt[1]);
      out.textContent='Row '+(Math.floor(sel/10)+1)+' · Station '+(sel%10+1)+' · '+
        (mode?'ΔB '+models[1].B[sel].toFixed(2).replace('-','−'):fmt(B[sel]))+' nT';
    } else out.textContent=mode?'ΔB · Difference from the fitted plane':'B · Total magnetic field';
  }
  function paint() {
    const result=draw(models[mode],az,el,drag?0.8:1.8);
    const {w,h,bytes}=result.rgba;
    canvas.width=w; canvas.height=h;
    ctx.putImageData(new ImageData(bytes,w,h),0,0);
    back.innerHTML=result.back;
    front.innerHTML=result.front+'<circle r="10" fill="none" stroke="#e9f8ff" stroke-width="2.5"/>';
    focus=front.lastElementChild;dots=result.dots;show(sel);frame=0;
  }
  function refresh(){if(!frame)frame=requestAnimationFrame(paint)}
  function angle(a,e){az=clamp(a,-54,54);el=clamp(e,21,52);refresh()}
  function home(){changed=false;sel=null;angle(mode?-17:-19,mode?46:40)}
  function switchMode(n){
    mode=n;
    if(caption?.tagName==='P' && alternative)caption.textContent=n?alternative.querySelector('p').textContent:original;
    total.setAttribute('aria-pressed',String(n===0));
    delta.setAttribute('aria-pressed',String(n===1));
    if(!changed)angle(n?-17:-19,n?46:40);else refresh();
  }
  total.onclick=()=>switchMode(0);delta.onclick=()=>switchMode(1);reset.onclick=home;
  function nearest(ev) {
    const rect=stage.getBoundingClientRect();
    const x=(ev.clientX-rect.left)*W/rect.width, y=(ev.clientY-rect.top)*H/rect.height;
    let best=null,r=Math.max(18,11*W/rect.width);
    for(const [u,v,i] of dots){const d=Math.hypot(u-x,v-y);if(d<r){r=d;best=i}}
    return best;
  }
  stage.onpointerdown=e=>{
    if(e.button!==0||drag)return;
    stage.setPointerCapture(e.pointerId);
    drag={x:e.clientX,y:e.clientY,a:az,e:el,id:e.pointerId,moved:false};
  };
  stage.onpointermove=e=>{
    if(!drag){if(e.pointerType==='mouse') show(nearest(e));return}
    if(e.pointerId!==drag.id)return;
    const x=e.clientX-drag.x,y=e.clientY-drag.y;
    if(Math.abs(x)+Math.abs(y)>3)drag.moved=true;
    if(drag.moved){changed=true;sel=null;angle(drag.a+x*130/stage.clientWidth,drag.e-y*60/stage.clientHeight)}
  };
  stage.onpointerup=stage.onpointercancel=stage.onlostpointercapture=e=>{
    if(!drag||drag.id!==e.pointerId)return;
    if(!drag.moved&&e.type==='pointerup')sel=nearest(e);
    drag=null;refresh();
  };
  stage.onpointerleave=()=>{if(!drag)show(null)};
  stage.ondblclick=home;
  stage.onkeydown=e=>{
    const keys={ArrowRight:[4,0],ArrowLeft:[-4,0],ArrowUp:[0,3],ArrowDown:[0,-3]};
    if(keys[e.key]){e.preventDefault();changed=true;angle(az+keys[e.key][0],el+keys[e.key][1])}
    if(e.key==='Home'){e.preventDefault();home()}
    if(e.key==='[' || e.key===']'){
      e.preventDefault();
      const ids=dots.map(p=>p[2]),at=ids.indexOf(sel);
      show(ids[at<0?0:(at+ids.length+(e.key===']'?1:-1))%ids.length]);
    }
  };
  paint();img.replaceWith(host);
  if(alternative)alternative.hidden=true;
}
if(typeof document!=='undefined'){
  const target=document.querySelector('img[data-ppm-grid]');
  if(target){
    const display=()=>enhance(target,survey(target.getAttribute('data-ppm-grid')));
    if(typeof whenNear==='function')whenNear(target,display,650);
    else display();
  }
}

if(typeof module!=='undefined' && module.exports) {
  module.exports={mesh,survey,draw,detrend};
  if(require.main===module) {
    const fs=require('node:fs'),sharp=require('sharp');
    const B=survey(fs.readFileSync('docs/evidence/ppm-ground-grid.csv','utf8'));
    const m=mesh(B,7,process.argv[6]==='delta');
    const [out='docs/assets/ppm-field-3d.png',a=-19,e=40,scale=2]=process.argv.slice(2);
    const {rgba,dots,svg}=draw(m,+a,+e,+scale*1.5);
    console.log('visible markers:',dots.length);
    const {bytes,w,h}=rgba;
    sharp(Buffer.from(bytes.buffer),{raw:{width:w,height:h,channels:4}}).png().toBuffer()
      .then(img=>sharp(Buffer.from(svg('data:image/png;base64,'+img.toString('base64'))),{density:72*scale*2})
          .resize(W*scale,H*scale).png().toFile(out)).catch(e=>{console.error(e);process.exitCode=1});
  }
}
})();
