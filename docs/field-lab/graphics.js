// All screen positions in the survey view are fractions of the same 20 km square.
(() => {
  'use strict';
  const {map:{values,w,h}}=globalThis.RFMatch;
  const TAU=Math.PI*2, cos=Math.cos, sin=Math.sin, exp=Math.exp;
  const clip=(v,a=0,b=1)=>Math.max(a,Math.min(v,b));
  const mix=(a,b,k)=>a+(b-a)*k;
  function ramp(a,b,t) { const k=clip((t-a)/(b-a));return k*k*(3-2*k) }
  function line(c,x,y,u,v,color,width=1) {
    c.strokeStyle=color;c.lineWidth=width;c.beginPath();c.moveTo(x,y);c.lineTo(u,v);c.stroke();
  }
  function circle(c,x,y,r,color,width=0) {
    c.beginPath();c.arc(x,y,r,0,TAU);
    if(width){c.strokeStyle=color;c.lineWidth=width;c.stroke()}
    else {c.fillStyle=color;c.fill()}
  }
  function halo(c,x,y,r,color) {
    const g=c.createRadialGradient(x,y,0,x,y,r);
    g.addColorStop(0,color);g.addColorStop(1,'rgba(3,19,32,0)');
    c.fillStyle=g;c.fillRect(x-r,y-r,2*r,2*r);
  }
  // Use the same bilinear grid as the receiver and moving view.
  const height=RFMatch.sample;
  // One continuous scale for the survey, the terrain and the north-up inset.
  const blues=[[9,20,42],[16,38,61],[26,58,81],[40,87,110],[74,128,148],[147,185,191]];
  function tint(b,channel){
    const u=clip((b+300)/120,0,4.999999),i=u|0;
    return mix(blues[i][channel],blues[i+1][channel],u-i);
  }
  function relief(canvas) {
    const c=canvas.getContext('2d'),S=canvas.width,n=S*S;
    const I=c.createImageData(S,S),z=new Float32Array(n);
    for(let j=0,p=0;j<S;j++)for(let i=0;i<S;i++,p++)z[p]=height(i*(w-1)/(S-1),j*(h-1)/(S-1));
    for(let p=0;p<n;p++){
      const b=z[p];
      const dx=(z[p+1]??b)-(z[p-1]??b),dy=(z[p+S]??b)-(z[p-S]??b);
      const gradient=Math.sqrt(dx*dx+dy*dy)+.015;
      const dot=(.72*dx+.69*dy)/Math.sqrt(gradient*gradient+8);
      const shade=1+.19*dot-.12*ramp(2,16,gradient);
      const shadeLine=(gap,px)=>1-ramp(0,px,Math.abs(b-gap*Math.round(b/gap))/(gradient*.5));
      const contour=.16*shadeLine(100,2.3);
      for(let j=0;j<3;j++)I.data[p*4+j]=tint(b,j)*shade+contour*134;
      I.data[4*p+3]=255;
    }
    c.putImageData(I,0,0);
    const edge=c.createLinearGradient(0,0,0,S);
    edge.addColorStop(0,'#10100f24');edge.addColorStop(.18,'#10100f00');
    edge.addColorStop(.84,'#10100f00');edge.addColorStop(1,'#10100f91');
    c.fillStyle=edge;c.fillRect(0,0,S,S);
    return canvas;
  }
  function field(canvas,terrain,route,run,frameIndex=-1,progress=1,drawTo=1) {
    const c=canvas.getContext('2d'),s=1200,dx=s/(w-1),dy=s/(h-1);
    c.save();c.scale(canvas.width/s,canvas.height/s);c.drawImage(terrain,0,0,s,s);
    c.lineCap='round';c.lineJoin='round';
    const {offsets,points,n}=route;
    function trace(p,color,width,last=n-1,dotted=false) {
      c.beginPath();c.moveTo(p.x*dx,p.y*dy);
      for(let i=1;i<=Math.floor(last);i++)c.lineTo((p.x+offsets[i].x)*dx,(p.y+offsets[i].y)*dy);
      const i=last|0,k=last-i;
      if(k>0 && i<n-1)c.lineTo(dx*(p.x+mix(offsets[i].x,offsets[i+1].x,k)),dy*(p.y+mix(offsets[i].y,offsets[i+1].y,k)));
      c.lineWidth=width;c.strokeStyle=color;
      if(dotted)c.setLineDash([10,11]);c.stroke();if(dotted)c.setLineDash([]);
    }
    function marker(p,color,bold=false) {
      const x=clip(p.x*dx,6,s-6),y=clip(p.y*dy,6,s-6);
      circle(c,x,y,27,color,2.3);circle(c,x,y,13,'#22221f');
      circle(c,x,y,8.2,color);
      if(bold)for(let j=0;j<4;j++) {
        const a=j*TAU/4;
        line(c,x+19*cos(a),y+19*sin(a),x+37*cos(a),y+37*sin(a),color,2.6);
      }
    }
    if(frameIndex<0) {
      const last=drawTo*(n-1);
      trace(points[0],'#1e1c18ce',12,last);
      trace(points[0],'#f8f8f5',4.4,last);
      for(let j=0;j<=last;j++) {
        const {x,y}=points[j];
        circle(c,x*dx,y*dy,6.9,'#1f1f1c');circle(c,x*dx,y*dy,4.25,'#fafaf7');
      }
      marker(points[0],'#fffdf3',true);
      if(drawTo>=1) {
        const tail=points[n-2],end=points[n-1];
        c.save();c.translate(end.x*dx,end.y*dy);c.rotate(Math.atan2(end.y-tail.y,end.x-tail.x));
        c.beginPath();c.moveTo(20,0);c.lineTo(-12,-13);c.lineTo(-7,0);c.lineTo(-12,13);c.closePath();
        c.strokeStyle='#1f1f1c';c.lineWidth=5;c.stroke();c.fillStyle='#fff3c7';c.fill();c.restore();
      }
    } else {
      const {starts,frames}=run, f=frames[frameIndex],last=frameIndex===n-1;
      c.fillStyle='#0c0b0a5b';c.fillRect(0,0,s,s);
      const possibles=[];
      if(!last)for(let i=0;i<starts.length;i++){
        if(f.probs[i]<f.cutoff)continue;
        possibles.push(i);
        const {x,y}=starts[i],p=f.probs[i]/f.top;
        const radius=f.count95>800?1.85:2.55+3.2*Math.sqrt(p);
        c.globalAlpha=.42+.58*p;
        circle(c,x*dx,y*dy,radius,'#fffcf6');
      }
      c.globalAlpha=1;
      // Subsample only the displayed traces. Every translation is scored.
      if(possibles.length>1){
        const count=Math.min(possibles.length,72);
        for(let j=0;j<count;j++){
          const i=possibles[Math.floor((j+.5)*possibles.length/count)];
          const a=.12+.35*Math.sqrt(f.probs[i]/f.top);
          c.globalAlpha=a;
          trace(starts[i],'#f8f5ee',1.9,(n-1)*(.12+.88*progress));
        }
        c.globalAlpha=1;
      }
      if(frameIndex>0) {
        const p=starts[f.best];
        if(last){
          trace(points[0],'#161613',16);trace(points[0],'#fffdf3',11);
          if(f.error>0)marker(points[0],'#fffdf3',true);
        }
        trace(p,'#1b1b18',last?6:10);
        trace(p,'#ffcd83',last?4.6:5.6,n-1,f.error>0&&last);
        marker(p,'#ffda9d',true);
        const o=offsets[frameIndex];
        circle(c,(p.x+o.x)*dx,(p.y+o.y)*dy,10,'#ffe9ba');
      }
    }
    c.restore();
  }
  function plot(canvas,run,i) {
    const c=canvas.getContext('2d'),{width:W,height:H}=canvas;
    c.clearRect(0,0,W,H);
    const f=run.frames[i],a=run.observed.slice(0,i+1);
    const seq=i>0?[...a,...f.fitted.slice(0,i+1)]:a;
    const low=Math.floor((Math.min(...seq)-12)/25)*25;
    const high=Math.ceil((Math.max(...seq)+12)/25)*25;
    const xx=k=>9+(W-18)*k/(run.frames.length-1);
    const yy=v=>H-6-(H-12)*(v-low)/(high-low);
    for(let j=0;j<5;j++)line(c,0,6+j*(H-12)/4,W,6+j*(H-12)/4,'#3f3f3c',2);
    for(let j=0;j<=4;j++)line(c,xx(0)+j*(W-18)/4,6,xx(0)+j*(W-18)/4,H-6,'#373734',1);
    line(c,xx(i),8,xx(i),H-8,'#c0c0bd66',2);
    for(let j=1;j<a.length;j++){
      line(c,xx(j-1),yy(f.fitted[j-1]),xx(j),yy(f.fitted[j]),'#ffc780',4);
      line(c,xx(j-1),yy(a[j-1]),xx(j),yy(a[j]),'#fffdf399',2.4);
    }
    for(let j=0;j<a.length;j++) {
      circle(c,xx(j),yy(a[j]),7.4,'#22221f');circle(c,xx(j),yy(a[j]),5.3,'#fffdf3');
    }
    return {low,high};
  }
// North-up overview and recorded series. Both use the position clock,
  // including while dragging the slider backwards through a flight.
  function recording(canvas,terrain,route,run,pos){
    const {width:W,height:H}=canvas,c=canvas.getContext('2d');
    const i=pos.index;
    c.clearRect(0,0,W,H);
    const size=H,g=size/100;
    c.drawImage(terrain,0,0,size,size);
    c.save();c.beginPath();c.rect(0,0,size,size);c.clip();
    c.lineCap='round';c.lineJoin='round';c.beginPath();
    for(const p of route.points)c.lineTo(p.x*g,p.y*g);
    c.strokeStyle='#171717ba';c.lineWidth=10;c.stroke();
    c.strokeStyle='#ebe7db9c';c.lineWidth=4.5;c.stroke();
    c.beginPath();
    for(let k=0;k<=i;k++)c.lineTo(route.points[k].x*g,route.points[k].y*g);
    c.lineTo(pos.x*g,pos.y*g);c.strokeStyle='#fffdf3';c.lineWidth=5;c.stroke();
    c.translate(pos.x*g,pos.y*g);c.rotate(pos.course);
    c.beginPath();c.moveTo(18,0);c.lineTo(-11,-10);c.lineTo(-6,0);c.lineTo(-11,10);c.closePath();
    c.strokeStyle='#231d17';c.lineWidth=4.5;c.stroke();c.fillStyle='#fff3d5';c.fill();
    c.restore();
    const high=Math.max(...run.observed,...run.clean)+12;
    const low=Math.min(...run.observed,...run.clean)-12;
    const xx=j=>size+40+(W-54-size)*j/(route.n-1);
    const yy=b=>10+(H-20)*(high-b)/(high-low);
    for(let j=0;j<4;j++)line(c,xx(0),7+(H-14)*j/3,W,7+(H-14)*j/3,'#ccccbf2e',2);
    for(const [points,color] of [[run.clean,'#edb769'],[run.observed,'#fffdf3']]){
      c.beginPath();
      for(let k=0;k<=i;k++)c.lineTo(xx(k),yy(points[k]));
      c.strokeStyle=color;c.lineWidth=4;c.stroke();
      circle(c,xx(i),yy(points[i]),7,color);
    }
  }
  globalThis.RFArt={tint,relief,field,recording,plot,ramp,clip,mix,halo,circle,line};
})();
