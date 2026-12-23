// The signal clock is independent of the animation clock. See the accompanying method.
(() => {
  'use strict';
  const {clip,ramp,mix,circle,line}=RFArt;
  const {cos,sin,exp,PI}=Math,tau=2*PI;
  // Slow the view of the liquid without changing the physical pulse duration.
  const spinClock=t=>4.28+(t-10.72)/1.21;
  const filmClock=t=>10.72+(t-4.28)*1.21;
  const length=filmClock(12.2),release=filmClock(8.1),on=filmClock(5.8),record=filmClock(8.42);
  const {T1,T2,gamma,base,polarise,capture}=RFMatch.receiver;
  const f2=n=>n.toLocaleString('en-US',{maximumFractionDigits:2,minimumFractionDigits:2});
  function pulse(t,observed) {
    const field=base+observed, f=field*gamma;
    const charge=clip((t-on)/(release-on))*polarise;
    const read=clip((t-record)/(length-record-.32*1.21))*capture;
    const A=1-exp(-charge/T1), envelope=exp(-read/T2);
    // Slow only the common rotation. Relative phases and the envelope
    // follow the actual receiver time, as does the voltage inset.
    const phase=-tau*f*read/442;
    return {f,field,charge,read,A,envelope,phase};
  }
  function telemetry(t,v){

    if(t<6.46)return ['01  /  04','Airframe','1.5 m','Wingspan','The proposed mount places the sensor behind the tail.'];
    if(t<10.95)return ['02  /  04','Sensor','51.2 mm','Outer diameter','The copper coil wraps around a hollow ring filled with a hydrogen-rich liquid.'];
    if(t<on)return ['03  /  04','Spin packets','0 ms','Coil off','Each white arrow represents the magnetisation of a group of protons.'];
    if(t<release)return ['03  /  04','Polarise',Math.round(1000*v.charge)+' ms','Coil on','The current polarises the liquid. The gold arrow shows the net magnetisation.'];
    if(t<record)return ['04  /  04','Switch off','420 ms','Switching','The protons begin to precess in the local field.'];
    return ['04  /  04','Measure',f2(v.f)+' Hz',Math.round(v.read*1000)+' / 500 ms','As the spins fall out of step, the signal fades. Its frequency gives us the field.'];
  }
  function renderWave(canvas,t,v){
    const c=canvas.getContext('2d'),{width:W,height:H}=canvas;
    c.clearRect(0,0,W,H);
    for(let i=0;i<=12;i++)line(c,i*W/12,0,i*W/12,H,'#afa69429',1.45);
    for(let i=0;i<=4;i++)line(c,0,i*H/4,W,i*H/4,'#afa69429',1.4);
    const reading=t>=release;
    const stop=reading?W:W*v.charge/polarise;
    // Trigger on a whole cycle. The moving window follows the envelope
    // without strobing at an arbitrary browser refresh rate.
    const start=Math.floor(clip(v.read-.0015,0,.497)*v.f)/v.f;
    const y=x=>{
      if(!reading)return H*(.91-1.31*(1-exp(-polarise*x/W/T1)));
      const a=start+.003*x/W;
      return H*(.50-.45*exp(-a/T2)*cos(tau*v.f*a));
    };
    c.beginPath();c.moveTo(0,y(0));
    for(let x=1;x<=stop;x++)c.lineTo(x,y(x));
    c.lineWidth=3.7;c.strokeStyle='#f4d49d';c.stroke();
    if(!reading)circle(c,stop,y(stop),6,'#f9f1de');
    if(reading){
      for(const dir of [-1,1]){
        c.setLineDash([7,7]);line(c,0,H*(.50+dir*.45*v.envelope),W,H*(.50+dir*.45*v.envelope),'#fff7e877',1.6);c.setLineDash([]);
      }
    }
  }
  // The image sheets use four rows and four columns apiece.
  // The lens plates have twice the width of their height.
  function tile(c,sheets,i,x,y,width,height=width){
    const sheet=sheets[i>>4];
    if(!sheet || !sheet.width || sheet.complete===false)return false;
    const w=(sheet.naturalWidth||sheet.width)/4,h=(sheet.naturalHeight||sheet.height)/4;
    c.drawImage(sheet,i%4*w,(i>>2)%4*h,w,h,x-width/2,y-height/2,width,height);
    return true;
  }
  // Body and ground share the same azimuth and elevation curves. The aircraft
  // remains a separate layer so portrait screens can frame the entire wingspan.
  function fly(c,images,W,H,seconds,flight,poster=false){
    const x=W/2,y=H/2,t=seconds-2.7;
    const actual=seconds+flight.shift;
    const u=clip((actual-.42)/3.98),air=Math.round(95*u);
    const push=ramp(2.82,4.53,t),focus=ramp(1.74,3.82,t);
    c.save();
    const under=1-ramp(2.34,3.65,t);
    let cam={cx:x,cy:y,turn:0};
    if(under>0&&images.surface){
      c.globalAlpha=under;
      cam=RFFlight.ground(c,images.surface,flight,actual,W,H);
    }
    // Lift clear of the wings so the route and its station markers are visible.
    // The orbit returns to the boom at the final observation only.
    const reach=ramp(1.76,3.1,t);
    const wide=mix(Math.min(.275*W,.56*H),Math.min(.18*W,.32*H),ramp(0,1,u));
    const baseSize=Math.min(.92*W,H*.98);
    const size=(poster?Math.min(W*.40,H*.8):mix(wide,baseSize,reach))*Math.exp(3.39*push);
    const off=size*(800/1760)*focus;
    c.translate(cam.cx,cam.cy);c.rotate(cam.turn);c.translate(off,0);
    const blend=ramp(3.84,4.33,t);
    const plan=ramp(3.13,3.62,t);
    let rendered=false;
    if(plan<1){
      c.globalAlpha=1-plan;
      const still=images.detail?.[air];
      if(still&&(poster||air===95)){
        c.drawImage(still,-size/2,-size/2,size,size);
        rendered=true;
      } else rendered=tile(c,images.air,air,0,0,size);
    }
    if((images.plane?.naturalWidth||images.plane?.width) && (!rendered||plan>0)){
      c.globalAlpha=(rendered?plan:1)*(1-blend);
      const crop=Math.min(1760,Math.ceil((W+H)*1760/size)+220);
      const height=Math.min(1600,crop);
      c.drawImage(images.plane,0,800-height/2,crop,height,
                  -size/2,-size*height/3520,size*crop/1760,size*height/1760);
    }
    c.restore();
  }
  function hero(canvas,images,flight){
    fly(canvas.getContext('2d'),images,canvas.width,canvas.height,1.44-flight.shift,flight,true);
  }
  function studio(c,W,H,t){
    const x=W*(.43+.14*sin(.65*t)),y=H*(.43+.08*sin(.77*t));
    const light=c.createRadialGradient(x,y,0,x,y,Math.max(W*.61,H*.86));
    light.addColorStop(0,'#263644');light.addColorStop(.64,'#101921');light.addColorStop(1,'#070a0f');
    c.fillStyle=light;c.fillRect(0,0,W,H);
  }
  // A small monochrome film stock texture. Shift the tile on the same
  // clock as the frames, so pause and seek reproduce the identical grain.
  function grain(c,images,W,H,t){
    if(!images.surface)return;
    if(!images.grain){
      const tile=images.surface.canvas(256,256),g=tile.getContext('2d');
      const pixels=g.createImageData(256,256),d=pixels.data;
      let seed=74213;
      function random(){
        seed=(Math.imul(seed,1664525)+1013904223)>>>0;
        return seed>>>24;
      }
      for(let p=0;p<d.length;p+=4){
        d[p]=d[p+1]=d[p+2]=(random()+random()+random()-384)*.49+128;
        d[p+3]=255;
      }
      g.putImageData(pixels,0,0);
      images.grain=tile;
    }
    const frame=Math.floor(t*25),x=(frame*79)&255,y=(frame*137)&255;
    c.save();
    c.globalCompositeOperation='overlay';
    c.globalAlpha=.13;
    c.translate(-x,-y);
    c.fillStyle=c.createPattern(images.grain,'repeat');
    c.fillRect(x,y,W,H);
    c.restore();
  }
  function scene(canvas,images,time,v,flight){
    const t=time-2.7;
    const c=canvas.getContext('2d'),{width:W,height:H}=canvas,x=W/2,y=H/2;
    c.save();
    c.imageSmoothingEnabled=true;
    if(t<8.98)studio(c,W,H,t);
    if(t<4.33)fly(c,images,W,H,time,flight);
    if(t>3.84&&t<7.12){
      const fade=ramp(3.84,4.33,t),u=clip((t-4.4)/2.18);
      const size=Math.min(W*.98,H*1.02)*(1.04*Math.exp(3.39*(ramp(2.82,4.53,t)-1)))*(1+u*.06);
      const move=ramp(6.25,7.12,t);
      c.globalAlpha=fade;
      const s=size*Math.exp(.72*move);
      const px=x+s*.13*move,py=y-s*.156*move;
      if(!tile(c,images.tiles,Math.round(u*47),px,py,s)&&images.ring?.width)
        c.drawImage(images.ring,px-s/2,py-s/2,s,s);
      c.globalAlpha=1;
    }
    if(t>=6.68 && t<8.98){
      const u=clip((t-6.72)/1.53),opacity=ramp(6.68,7.08,t);
      const size=Math.max(W,H*2)*(1+.012*u+.19*ramp(8,8.95,t));
      c.globalAlpha=opacity;
      c.fillStyle='#100f0e';c.fillRect(0,0,W,H);
      tile(c,images.lens,Math.round(u*31),x,y,size,size/2);
      c.globalAlpha=1;
      const mask=c.createRadialGradient(x,y,H*.19,x,y,Math.max(H*.79,W*.56));
      mask.addColorStop(0,'#0a0a0900');mask.addColorStop(1,'#070706bd');
      c.fillStyle=mask;c.fillRect(0,0,W,H);
    }
    if(t>=6.68)RFSpins.draw(c,W,H,spinClock(time),v);
    c.restore();
    grain(c,images,W,H,time+flight.shift);
  }
  globalThis.RFFilm={pulse,telemetry,scene,hero,renderWave,length,release,on,record,gamma,T1,T2};
})();
