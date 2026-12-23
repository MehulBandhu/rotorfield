// Survey, receiver and camera all use the north-up grid in survey.js.
// One grid unit is 200 m. World +x is east, +y is south. Angles are clockwise.
(() => {
  'use strict';
  const {clip,mix,ramp}=RFArt;
  const {sin,cos,atan2,hypot,PI,floor,min,max}=Math;
  const dx=RFMatch.map.dx, count=151;
  const hold=.38, interval=.36;
  const signed=v=>(v>0?'+':'')+v.toFixed(1).replace('-','−');
  // The stations and straight segments are identical to the survey display.
  // Interpolate bearing through turns without cutting across the sampling points.
  function make(route) {
    const {n,points}=route,heading=[];
    for(let i=1;i<n;i++){
      const p=points[i],q=points[i-1];
      let a=atan2(p.y-q.y,p.x-q.x);
      if(i>1){
        const last=heading[i-2];
        a=last+atan2(sin(a-last),cos(a-last));
      }
      heading.push(a);
    }
    const finish=hold+(n-1)*interval;
    return {route,heading,finish,shift:finish-3.98};
  }
  function at(plan,time){
    const {route:{points,n},heading,finish}=plan;
    const s=clip((time-hold)/interval,0,n-1);
    const index=min(n-1,floor(s+1e-8)),p=points[index],q=points[min(index+1,n-1)];
    const f=max(0,s-index);
    const j=clip(floor(s-.5),0,n-2);
    const course=mix(heading[j],heading[min(j+1,n-2)],clip(s-.5-j));
    return {x:mix(p.x,q.x,f),y:mix(p.y,q.y,f),course,index,s,
            metres:s*RFMatch.pitch,done:time>=finish};
  }
  function field(x,y){
    x=clip(x+25,0,count-1);y=clip(y+25,0,count-1);
    const i=min(x|0,count-2),j=min(y|0,count-2),k=i+count*j,a=x-i,b=y-j;
    const g=RFMargin;
    return (1-b)*((1-a)*g[k]+a*g[k+1])+b*((1-a)*g[k+count]+a*g[k+count+1]);
  }
  const n=3001,m=501;
  // Precompute a shaded, georeferenced 10 m texture. Only the colour is
  // compressed. The field value for the receiver always comes from RFMatch.
  function landscape(land,height,canvas){
    const read=(im,size)=>{
      const c=canvas(size,size).getContext('2d',{willReadFrequently:true});
      c.drawImage(im,0,0,size,size);
      return c.getImageData(0,0,size,size).data;
    };
    const base=read(land,n),z=read(height,m);
    const lut=new Float32Array(1601*3);
    for(let k=0;k<=1600;k++){
      const b=k-800,t=Math.pow(Math.abs(Math.tanh(b/170)),.84);
      lut[k*3]=mix(137,b<0?33:190,t);
      lut[k*3+1]=mix(132,b<0?86:56,t);
      lut[k*3+2]=mix(119,b<0?153:38,t);
    }
    // 20 texture intervals per survey cell. Increment within each strip so
    // even the border exactly shares the interpolant of the survey.
    for(let y=0;y<n;y++)for(let i=0;i<150;i++){
      const a=field(i-25,y/20-25),d=(field(i-24,y/20-25)-a)/20;
      for(let j=0,jMax=i===149?21:20;j<jMax;j++){
        const k=(y*n+i*20+j)*4,light=base[k+1]-93;
        const p=3*(800+Math.round(a+j*d)),gain=.93+.0048*light;
        base[k]=lut[p]*gain+.48*light;
        base[k+1]=lut[p+1]*gain+.48*light;
        base[k+2]=lut[p+2]*gain+.48*light;
      }
    }
    function altitude(x,y){
      const a=clip((x+25)*10/3,0,499.9999),b=clip((y+25)*10/3,0,499.9999);
      const i=a|0,j=b|0,k=(i+j*m)*4;
      return (325+mix(mix(z[k],z[k+4],a-i),mix(z[k+4*m],z[k+4*m+4],a-i),b-j))/dx;
    }
    return {base,altitude,canvas};
  }
  // Project points and camera rays around precisely the same sub-aircraft
  // ground point. The overview uses the full 20 km square even at its edges.
  function camera(surface,plan,time,W,H){
    const p=at(plan,time),end=time-plan.finish;
    const u=ramp(0,1,clip((time-.42)/3.98));
    const frame=Math.round(95*clip((time-.42)/3.98)),f=frame/95;
    // Same orthographic orbit as field_lab_airframe.cpp.
    const e=(1-f)**2*(1+1.25*f),az=-.75*e,el=PI/2-1.18*e;
    const s=sin(el),c=cos(el);
    const follow=(1-ramp(1.4,4.65,time))*.78+.22;
    const view=mix(mix(plan.heading[0],p.course,follow),p.course,ramp(-1.2,.8,end));
    const a=view-az,R=cos(a),D=sin(a);
    const scale=max(W,H*1.5)/1.72;
    const camH=mix(6.6,15,u)*(1-.28*ramp(.11,1.51,end));
    const z0=surface.altitude(p.x,p.y);
    const cx=W*(.5-.044*(1-u)),cy=H*(.5+.065*(1-u));
    // Project to screen after perspective divide. All height units are grid cells.
    function project(q){
      const x=q.x-p.x,y=q.y-p.y,z=surface.altitude(q.x,q.y)-z0;
      const right=x*R+y*D,down=y*R-x*D,d=camH/s-down*c-z*s;
      return {x:cx+scale*right/d,y:cy+scale*(down*s-z*c)/d,d};
    }
    function ray(x,y){
      const rx=(x-cx)/scale,ry=(y-cy)/scale;
      const denom=max(.052,s+c*ry),ex=(R*rx-D*(ry*s-c))/denom,ey=(D*rx+R*(ry*s-c))/denom;
      const ox=p.x-D*camH*c/s,oy=p.y+R*camH*c/s;
      let h=camH;
      for(let k=0;k<3;k++)h=camH+z0-surface.altitude(ox+ex*h,oy+ey*h);
      const xg=ox+ex*h,yg=oy+ey*h;
      // Blend out grazingly oblique rays before the limit of measured coverage.
      const distance=hypot(xg-p.x,yg-p.y);
      const clear=(1-ramp(7,29,distance)*(1-u))*
        ramp(0,4.5,min(xg+25,yg+25,125-xg,125-yg));
      return {x:xg,y:yg,clear};
    }
    return {p,frame,turn:p.course-view,u,end,cx,cy,project,ray};
  }
  // Interpolate the ray/surface intersections across small screen patches.
  // The CPU path runs in both the offline file and the text-free video encoder.
  function raster(surface,cam,W,H){
    let out=surface.output;
    if(!out||out.width!==W||out.height!==H){
      out=surface.output=surface.canvas(W,H);
      surface.ctx=out.getContext('2d',{alpha:false});
      surface.pixels=surface.ctx.createImageData(W,H);
    }
    const dst=surface.pixels.data,src=surface.base;
    const chunk=12,cols=Math.ceil(W/chunk);
    function row(y){
      const knots=new Float32Array(3*(cols+1));
      for(let i=0;i<=cols;i++){
        const g=cam.ray(i*chunk+.5,y+.5);
        knots[3*i]=clip(500+20*g.x,0,2999.99);
        knots[3*i+1]=clip(500+20*g.y,0,2999.99);
        knots[3*i+2]=g.clear;
      }
      return knots;
    }
    let top=row(0);
    for(let j=0;j<H;j+=chunk){
      const bottom=row(j+chunk);
      for(let y=j;y<min(j+chunk,H);y++){
        const frac=(y-j)/chunk;
        const haze=1-.00017*(y-H/2)**2/H;
        const edgeY=.998-.39*(y/H-.5)**2;
        let a=mix(top[0],bottom[0],frac),b=mix(top[1],bottom[1],frac),g=mix(top[2],bottom[2],frac);
        for(let i=0;i<cols;i++){
          const l=3*(i+1),aa=mix(top[l],bottom[l],frac),bb=mix(top[l+1],bottom[l+1],frac),gg=mix(top[l+2],bottom[l+2],frac);
          const da=(aa-a)/chunk,db=(bb-b)/chunk,dg=(gg-g)/chunk;
          for(let x=i*chunk,limit=min(W,x+chunk);x<limit;x++,a+=da,b+=db,g+=dg){
            const col=a|0,line=b|0,k=(line*n+col)*4,p=4*(y*W+x);
            const v=a-col,w=b-line,fx=x/W-.5;
            const edge=edgeY-.50*fx*fx,vf=g*edge;
            const light=(1-g)*edge*haze;
            for(let c=0;c<3;c++){
              const h=k+c,lo=src[h]+(src[h+4]-src[h])*v,hi=src[h+n*4]+(src[h+n*4+4]-src[h+n*4])*v;
              dst[p+c]=(lo+(hi-lo)*w)*vf+(232-12*c+23*fx)*light;
            }
            dst[p+3]=255;
          }
          a=aa;b=bb;g=gg;
        }
      }
      top=bottom;
    }
    surface.ctx.putImageData(surface.pixels,0,0);
    return out;
  }
  function ground(c,surface,plan,time,W,H){
    const ratio=min(1,1040/W,690/H);
    const w=Math.round(W*ratio),h=Math.round(H*ratio);
    const cam=camera(surface,plan,time,w,h);
    const layer=raster(surface,cam,w,h);
    c.drawImage(layer,0,0,W,H);
    // The line only grows behind the receiver. No future measurements appear.
    const {p,project}=cam;
    if(time>.5 && cam.end<1.33){
      c.save();c.scale(W/w,H/h);
      c.globalAlpha*=ramp(.50,1.9,time)*(1-ramp(.10,1.33,cam.end));
      const dots=plan.route.points.slice(0,p.index+1).map(project);
      const tail=project(p);
      c.beginPath();
      let move=true;
      for(const q of [...dots,tail]){
        if(q.d<.3){move=true;continue}
        if(move)c.moveTo(q.x,q.y);else c.lineTo(q.x,q.y);
        move=false;
      }
      c.lineCap='round';c.lineJoin='round';
      const unit=max(.6,min(w,h)/510);
      c.lineWidth=4*unit;c.strokeStyle='#14131379';c.stroke();
      c.lineWidth=1.65*unit;c.strokeStyle='#fffaf0ea';c.stroke();
      for(const q of dots){
        if(q.d<.3)continue;
        RFArt.circle(c,q.x,q.y,4.4*unit,'#282219b8');
        RFArt.circle(c,q.x,q.y,2.65*unit,'#fffaf0');
      }
      c.restore();
    }
    return {...cam,cx:cam.cx*W/w,cy:cam.cy*H/h};
  }
  globalThis.RFFlight={make,at,field,camera,landscape,ground,signed};
})();
