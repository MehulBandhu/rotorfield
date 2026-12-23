// The signal clock is independent of the animation clock. See the accompanying method.
(() => {
  'use strict';
  const {clip,ramp,mix}=RFArt;
  const {sin,exp,PI}=Math,tau=2*PI;
  // Slow the view of the liquid without changing the physical pulse duration.
  const spinClock=t=>4.28+(t-10.72)/1.21;
  const filmClock=t=>10.72+(t-4.28)*1.21;
  const length=filmClock(12.2),release=filmClock(8.1),on=filmClock(5.8),record=filmClock(8.42);
  const {T1,T2,gamma,base,polarise,capture}=RFMatch.receiver;
  function pulse(t,observed) {
    const field=base+observed, f=field*gamma;
    const charge=clip((t-on)/(release-on))*polarise;
    const read=clip((t-record)/(length-record-.32*1.21))*capture;
    const A=1-exp(-charge/T1), envelope=exp(-read/T2);
    // Slow only the common rotation. Relative phases and the envelope
    // follow the actual receiver time.
    const phase=-tau*f*read/442;
    return {f,field,charge,read,A,envelope,phase};
  }
  function telemetry(t,v){

    if(t<6.46)return ['01  /  04','Airframe','1.5 m','Wingspan','The proposed mount places the sensor behind the tail.'];
    if(t<10.95)return ['02  /  04','Sensor','51.2 mm','Outer diameter','The copper coil wraps around a hollow ring filled with a hydrogen-rich liquid.'];
    if(t<on)return ['03  /  04','Protons','Coil off','','The spins point in different directions.'];
    if(t<release)return ['03  /  04','Polarise','Coil on','','The coil lines up a small fraction of the spins.'];
    if(t<record)return ['04  /  04','Switch off','Coil off','','The spins begin to turn together.'];
    return ['04  /  04','Measure',v.field.toFixed(1)+' nT','Field strength','Faster precession means a stronger field. The signal fades as the spins drift apart.'];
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
  }
  globalThis.RFFilm={pulse,telemetry,scene,hero,length,release,on,record,gamma,T1,T2};
})();
