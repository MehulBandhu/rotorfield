// Schematic proton spin packets. Geometry and timing are independent of screen resolution.
(() => {
  'use strict';
  const {abs,cos,sin,exp,PI,sqrt,max,min,pow}=Math, tau=PI*2;
  const clamp=x=>max(0,min(x,1));
  function smooth(a,b,x){const u=clamp((x-a)/(b-a));return u*u*(3-2*u)}
  function layer(c,w){
    const b=typeof document==='undefined'?new c.canvas.constructor(w,w):document.createElement('canvas');
    b.width=b.height=w;return b;
  }

  // Orthographic rays through a homogeneous dielectric sphere in a virtual studio.
  // All packets share one material, so shade once, then use the result as a billboard.
  const eta=1.42;
  function studio(x,y,z,rgb,weight){
    const sweep=exp(-20*(x+.43)*(x+.43)-10*(y-.63)*(y-.63))*smooth(-.2,.5,z);
    const edge=exp(-20*(x+.5)*(x+.5)-75*(y-.55)*(y-.55))*smooth(.3,-.4,z);
    const soft=exp(-13*(x+.78)*(x+.78)-290*(y+.19*x-.18)*(y+.19*x-.18))*smooth(-.3,.7,z);
    const overhead=smooth(.66,.95,y)*smooth(.70,.17,abs(x+.27));
    const side=exp(-230*(x-.73+.07*y)*(x-.73+.07*y))*smooth(-1,.1,y)*smooth(-.2,.5,z);
    const back=smooth(-.2,-.75,z)*(smooth(-.2,-.9,x)+smooth(.4,1,y))*.72;
    const under=exp(-260*(y+.68-.07*x)*(y+.68-.07*x))*smooth(-.1,.7,x)*smooth(.55,-.1,z);
    const strip=exp(-230*(x+.73-.19*y)**2)*smooth(-.56,-.88,y)*smooth(-.4,.62,z);
    const ring=exp(-116*(y-.87-.09*x)**2)*smooth(.46,-.31,z);
    // A broad overhead diffuser, one warm bounce and a pale grazing highlight.
    const key=sweep*1.4+soft*29+overhead*5+strip*.5+ring*.56;
    const silver=side*2.1+edge*1.85;
    const reflected=under*7.4+back*.26;
    rgb[0]+=weight*(.007+key*1.19+silver*.93+reflected*1.45);
    rgb[1]+=weight*(.009+key*1.04+silver+reflected*.82);
    rgb[2]+=weight*(.011+key*.88+silver*1.14+reflected*.38);
  }
  function trace(x,y,r2,rgb){
    const z=sqrt(1-r2),ct=sqrt(1-r2/(eta*eta));
    const rs=(z-eta*ct)/(z+eta*ct), rp=(eta*z-ct)/(eta*z+ct);
    const F=.5*(rs*rs+rp*rp);
    rgb.fill(0);
    studio(2*z*x,2*z*y,2*z*z-1,rgb,F);
    // Snell transmission, another pass for the internal reflection.
    const k=z/eta-ct;
    let dx=k*x,dy=k*y,dz=k*z-1/eta;
    let weight=(1-F)*(1-F),travel=0,exitZ=z;
    const length=2*ct;
    for(let pass=0;pass<2;pass++){
      x+=length*dx;y+=length*dy;
      travel+=length;
      const nz=exitZ+length*dz;
      const a=z-eta*ct;
      const destX=dx*eta+x*a,destY=dy*eta+y*a,destZ=dz*eta+nz*a;
      const tint=[0,0,0];
      studio(destX,destY,destZ,tint,weight);
      rgb[0]+=tint[0]*exp(-.58*travel);
      rgb[1]+=tint[1]*exp(-.53*travel);
      rgb[2]+=tint[2]*exp(-.49*travel);
      dx-=length*x;dy-=length*y;dz-=length*nz;exitZ=nz;
      weight*=F;
    }
  }
  const textureSize=256, radius=textureSize*.31;
  function glass(c){
    const side=textureSize,b=layer(c,side),g=b.getContext('2d');
    const im=g.createImageData(side,side),p=im.data,rgb=[0,0,0];
    for(let j=0,i=0;j<side;j++)for(let k=0;k<side;k++,i+=4){
      const x=(k+.5-side/2)/radius,y=(side/2-j-.5)/radius,r2=x*x+y*y;
      if(r2>=1)continue;
      trace(x,y,r2,rgb);
      const rim=exp(-26*(1-r2)),pearl=pow(r2,1.5)*(.10+.04*x-.065*y);
      const sparkle=exp(-450*((x+.31)**2+(y-.48)**2));
      const salt=sin(i*.763+5*sin(j*3.23))*cos(i*1.77);
      const caustic=(.44+.17*salt)*exp(-150*(r2-.79)**2)*exp(-3*((x-.47)**2+(y+.72)**2));
      const scatter=.47+.31*salt;
      const cross=exp(-66*(1-r2))*(.45-.38*x);
      const edge=exp(-42*(1-r2))*(.28+.22*y);
      const sky=exp(-5.2*((x+.2)**2+(y-.69)**2));
      const filaments=.042*(1+salt)*exp(-22*(r2-.68)**2)*exp(-4*((x+.56)**2+(y-.61)**2));
      const body=.003+.21*sky+.49*pearl+.19*rim+1.32*sparkle+.85*cross+.4*edge+filaments;
      rgb[0]+=body*.93+caustic*1.25;
      rgb[1]+=body*.96+caustic*.62;
      rgb[2]+=body+caustic*.29;
      for(let ch=0;ch<3;ch++)p[i+ch]=255*sqrt(1-exp(-rgb[ch]*(1.15+.45*scatter)));
      p[i+3]=255*clamp((1-sqrt(r2))*radius);
    }
    g.putImageData(im,0,0);return b;
  }

  let levels;
  function prepare(c){
    if(levels)return;
    const clear=glass(c);
    levels=[clear];
    for(const distance of [2,5,10,17,26,39]){
      const pic=layer(c,textureSize),p=pic.getContext('2d');
      p.filter='blur('+distance+'px)';
      p.drawImage(clear,0,0);levels.push(pic);
    }
  }

  let state=218105;
  function random(){state=(Math.imul(state,1664525)+1013904223)>>>0;return state/4294967296}
  const points=[];
  // A sparse layer through the focal plane with surrounding packets in the liquid.
  function layerOfPackets(count,depth,variation,separation){
    const first=points.length;
    for(let n=0;n<4000&&points.length<first+count;n++){
      const hero=points.length===0, r=hero?0:sqrt(random());
      const angle=random()*tau,x=r*5.7*cos(angle),y=r*3.62*sin(angle);
      if(points.slice(first).some(p=>(x-p.x)**2+(y-p.y)**2<separation**2))continue;
      const z=hero?0:depth+(random()-.5)*variation;
      if(!hero && Math.hypot(x,y)<(z>0?1.08:.65))continue;
      points.push({x,y,z,phase:(random()-.5)*tau,tilt:random()-.5,
        phi:random()*tau,drift:random()*.45+.30});
    }
  }
  layerOfPackets(50,0,1.1,.85);
  layerOfPackets(65,-1.56,1.6,.68);
  layerOfPackets(42,1.7,.94,.89);
  // Cauchy-distributed differences have an exponentially decaying characteristic function.
  // Use deterministic quantiles so sparse packet drawings don't flicker between frames.
  const indices=Array.from(points.keys());
  for(let i=indices.length-1;i>0;i--){
    const j=Math.floor(random()*(i+1));
    [indices[i],indices[j]]=[indices[j],indices[i]];
  }
  const middle=indices.indexOf((points.length-1)>>1);
  [indices[0],indices[middle]]=[indices[middle],indices[0]];
  for(const [i,p] of points.entries())p.spread=Math.tan(PI*((indices[i]+.5)/points.length-.5));
  function glow(c,x,y,r,color){
    const g=c.createRadialGradient(x,y,0,x,y,r);g.addColorStop(0,color);g.addColorStop(1,'#19191400');
    c.fillStyle=g;c.fillRect(x-r,y-r,r*2,r*2);
  }

  function draw(c,W,H,t,v){
    const fade=smooth(4.28,5.13,t);
    if(fade===0)return;
    prepare(c);
    const {T1,T2,polarise}=RFMatch.receiver;
    // The tiny net transverse component is deliberately enlarged here.
    // The pulse and receiver run on the physical clock, the carrier is slowed for display.
    const align=smooth(0,.95,v.A/(1-exp(-polarise/T1)));
    const charge=smooth(5.8,6.64,t)*smooth(8.48,8.04,t);
    const decay=smooth(8.42,8.78,t);
    const elapsed=t-5;
    const u=smooth(4.14,7.4,t),pull=smooth(8.3,9.71,t),open=smooth(9.71,12.5,t);
    const D=1.37+4.57*u-1.53*pull+2.21*open;
    const pitch=.48+.064*cos(.9*elapsed),yaw=-.31+.086*elapsed;
    const roll=-.082+.08*u+.047*pull-.10*open;
    const cp=cos(pitch),sp=sin(pitch),ca=cos(yaw),sa=sin(yaw),cr=cos(roll),sr=sin(roll);
    const focal=min(H,W*1.12)*1.54;
    const ox=W*(.46+.042*sin(.82*elapsed)),oy=H*(.50+.047*cos(.96*elapsed+.66));
    // Rotate world vectors, keeping the net polarising field along +x.
    function camera(x,y,z){
      const xx=ca*x+sa*z,zz=ca*z-sa*x,yy=cp*y+sp*zz;
      return [xx*cr-yy*sr,xx*sr+yy*cr,cp*zz-sp*y];
    }
    function centre(x,y,z) {
      // Initial scattering planes were selected in an untilted basis.
      return camera(x,.89157*y-.45289*z,.45289*y+.89157*z);
    }
    function project([x,y,z]){
      const k=focal/(D-z);
      return [ox+x*k,oy-y*k,k];
    }
    c.save();c.globalAlpha=fade;c.fillStyle='#0c0e0f';c.fillRect(0,0,W,H);
    glow(c,W*(.15+.16*u),H*(.07+.09*open),W*.71,'#72624c54');
    glow(c,W*(.76-.04*open),H*.84,H*.80,'#62646130');
    c.save();
    c.translate(W*(.21+.39*u),H*(.25+.08*open));c.rotate(-.85);
    // A soft cone of light through the liquid drifts as the camera pulls back.
    c.scale(1,.25);
    glow(c,0,0,max(W,H)*.86,'#eed7aa0f');
    for(let j=0;j<6;j++){
      c.save();
      c.translate(0,H*.9*cos(j*7.28+elapsed*.1));
      c.rotate(.2*sin(j*.77+elapsed*.06));
      c.scale(1,.047+.14*(1+.95*cos(j)));
      glow(c,0,0,max(W,H)*.86,'#d8b98808');
      c.restore();
    }
    c.restore();
    // Sparse streaks indicate the direction of the local polarising field.
    if(charge>0){
      const [ax,ay]=camera(1,0,0);
      c.save();c.translate(ox,oy);c.rotate(Math.atan2(-ay,ax));
      c.globalAlpha=charge*fade*.54;
      glow(c,-W*.59,H*.12,W*.77,'#7b40263a');
      for(let i=-10;i<=10;i++){
        const y=H*((i+.18*sin(17*i))*.061);
        const nx=(t*.68+i*.408+.11*sin(i*2.48))%1;
        const px=W*((nx+1)%1-0.5)*1.8;
        const linear=c.createLinearGradient(px-.39*W,0,px+.09*W,0);
        linear.addColorStop(0,'#c37d4d00');linear.addColorStop(.54,'#ffc1872b');
        linear.addColorStop(.77,'#ffdcab70');linear.addColorStop(1,'#fff0e100');
        c.strokeStyle=linear;c.lineWidth=max(.7,H*.00135);
        c.beginPath();c.moveTo(px-.39*W,y);c.lineTo(px+.09*W,y);c.stroke();
      }
      c.restore();
    }
    const stack=[];
    for(const p of points){
      const q=centre(p.x+.060*sin(p.drift*elapsed+p.phi),
        p.y+.047*cos(.76*elapsed+p.phi),p.z+.093*sin(.54*elapsed+p.phase));
      if(q[2]>D-.79)continue;
      const [x,y,k]=project(q),pad=k*.71;
      if(x< -pad||x>W+pad||y< -pad||y>H+pad)continue;
      stack.push({x,y,k,p,z:q[2]});
    }
    stack.sort((a,b)=>a.z-b.z);

    for(const {x,y,k,p,z} of stack){
      const focus=Math.exp(-1.6*z*z), depth=Math.abs(z);
      const strength=fade*min(1,.20+.80*focus+.049*max(0,-z))*smooth(.8,1.54,D-z);
      const r=k*.161, scale=k*.49;
      const tumble=1.58*sin(2.52*elapsed+p.phi)+.88*cos(1.87*elapsed+p.phase);
      const angle=(p.phase+tumble)*(1-align)+v.phase+v.read*p.spread/T2;
      const tilt=(p.tilt*1.46+.73*sin(2.20*elapsed+2*p.phi))*(1-align);
      const [u,h,f]=camera(cos(tilt)*cos(angle),sin(tilt),cos(tilt)*sin(angle));
      const tx=x+scale*u,ty=y-scale*h;
      const theta=Math.atan2(-h,u),dist=Math.hypot(tx-x,ty-y);
      c.globalAlpha=strength*(.58+.20*charge);
      glow(c,x+.25*r,y+.65*r,r*2.28,'#03030194');
      if(decay>0 && v.read>0 && focus>.09){
        // Trail of the projected tip in the plane normal to the ambient field.
        c.beginPath();
        const rate=-v.phase/v.read-p.spread/T2;
        const trailAngle=max(-2.67,min(2.67,min(v.read,.115)*rate));
        for(let i=0;i<=30;i++){
          const a=angle+trailAngle*i/30;
          const g=camera(cos(a),0,sin(a));
          c.lineTo(x+scale*g[0],y-scale*g[1]);
        }
        c.globalAlpha=strength*decay*.70;
        const trail=c.createLinearGradient(tx,ty,2*x-tx,2*y-ty);
        trail.addColorStop(0,'#f9f0df');trail.addColorStop(1,'#a0958800');
        c.lineWidth=max(1,r*.044);c.strokeStyle=trail;c.stroke();
      }
      function arrow(vis){
        if(!vis||focus<.035 || dist<.32*r)return;
        c.save();c.translate(x,y);c.rotate(theta);
        c.globalAlpha=strength*focus*vis*.31;c.lineWidth=max(.8,r*.044);c.strokeStyle='#ebe5d9';
        c.beginPath();c.moveTo(-dist*.62,0);c.lineTo(0,0);c.stroke();
        const width=max(1.3,r*.068),head=min(r*.52,dist*.44);
        const shaft=c.createLinearGradient(0,0,dist,0);
        shaft.addColorStop(0,'#e0dac588');shaft.addColorStop(.64,'rgb(247,'+Math.round(244-29*charge)+','+Math.round(239-73*charge)+')');shaft.addColorStop(1,'#fffcf3');
        c.globalAlpha=strength*focus*vis*.92;
        c.fillStyle=shaft;c.beginPath();
        c.moveTo(0,-width/2);c.lineTo(dist-head*.74,-width/2);c.lineTo(dist-head,-head*.51);
        c.lineTo(dist,0);c.lineTo(dist-head,head*.51);c.lineTo(dist-head*.74,width/2);c.lineTo(0,width/2);c.closePath();c.fill();
        c.globalAlpha*=.54;c.fillStyle='rgb(163,152,'+Math.round(137-49*charge)+')';c.beginPath();c.moveTo(dist,0);c.lineTo(dist-head,head*.51);c.lineTo(dist-head*.74,0);c.fill();
        c.restore();
      }
      const front=smooth(-.35,.35,f);
      arrow(1-front);
      const blur=smooth(.08,1.37,depth)*6,lo=Math.floor(blur),frac=blur-lo;
      const s=r*textureSize/radius;
      c.save();c.translate(x,y);c.rotate(.125*sin(p.phi+elapsed*.81)+.60*(x-ox)/W+.42*yaw);
      c.globalAlpha=strength*(1-frac)/(1-.78*strength*frac);
      c.drawImage(levels[lo],-s/2,-s/2,s,s);
      if(frac>0){c.globalAlpha=strength*frac;c.drawImage(levels[lo+1],-s/2,-s/2,s,s)}
      c.restore();
      if(charge*focus>.02){
        c.save();c.globalCompositeOperation='lighter';
        const beam=c.createLinearGradient(x-r*1.1,y,x+r*.85,y);
        beam.addColorStop(0,'#ff9f56');beam.addColorStop(.31,'#ff9f561a');beam.addColorStop(1,'#fb7e4500');
        c.globalAlpha=strength*focus*charge*.44;c.fillStyle=beam;
        c.beginPath();c.arc(x,y,r,0,tau);c.fill();c.restore();
      }
      arrow(front);
    }
    // A gentle optical falloff keeps the attention on the focal plane.
    c.globalAlpha=fade;
    c.translate(W/2,H/2);c.scale(W,H);
    const falloff=c.createRadialGradient(0,0,.32,0,0,.73);
    falloff.addColorStop(0,'#04040300');falloff.addColorStop(1,'#020201a1');
    c.fillStyle=falloff;c.fillRect(-.5,-.5,1,1);
    c.restore();
  }
  globalThis.RFSpins={draw,prepare};
})();
