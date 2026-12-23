// A schematic of transverse spin packets and their collective magnetisation.
// The physical clock, field and relaxation constants come from the same pulse
// as the voltage trace. No pre-rendered frames, accumulated phase or time steps.
(() => {
  'use strict';
  const {PI, cos, sin, exp, min, max, hypot} = Math;
  const tau = 2 * PI;
  function ease(a,b,t){
    const k = min(1,max(0,(t-a)/(b-a)));
    return k*k*(3-2*k);
  }

  // Sample the Lorentzian line shape at evenly spaced quantiles. Its Fourier
  // transform gives the exact ensemble envelope exp(-read/T2*) used below.
  const packets = [];
  function prepare(){
    if(packets.length) return;
    let seed = 370127;
    const random = () => (seed = (Math.imul(seed,1664525)+1013904223)>>>0)/4294967296;
    const n = 49;
    for(let i=0; i<n; ++i){
      packets.push({
        offset:Math.tan(PI*((i+.5)/n-.5)),
        phase:tau*((i+.5)/n-.5), depth:random()-.5,
      });
    }
    // Shuffle packet positions so nearby arrows do not have similar frequencies.
    for(let i=n-1; i>0; i--){
      const j = Math.floor((i+1)*random());
      [packets[i],packets[j]]=[packets[j],packets[i]];
    }
    const phases = packets.map(p=>p.phase);
    for(let i=n-1; i>0; --i){
      const j = Math.floor((i+1)*random());
      [phases[i],phases[j]]=[phases[j],phases[i]];
    }
    packets.forEach((p,i)=>{
      p.phase=phases[i];
      p.x=(i%7-3)+(random()-.5)*.092;
      p.y=(Math.floor(i/7)-3)+(random()-.5)*.092;
    });
  }

  function dot(c,x,y,r,colour){
    c.beginPath(); c.arc(x,y,r,0,tau); c.fillStyle=colour; c.fill();
  }

  // During polarisation, compress the initial phase distribution towards
  // +x. For n odd equally spaced phases z, the mean of (z+b)/(1+b*z)
  // is (b+b^(n-1))/(1+b^n). Choose b to give the requested relative moment.
  // This is a schematic of the polarised fraction, not microscopic dynamics.
  function focus(A){
    if(A<=0 || A>=1) return A;
    const n=packets.length;
    let lo=0, hi=A;
    for(let i=0; i<22; ++i){
      const b=(lo+hi)*.5, u=b**(n-1);
      if((b+u)/(1+b*u)<A) lo=b;
      else hi=b;
    }
    return (lo+hi)*.5;
  }

  // Draw a vector directly in the projection plane. Scale the arrowhead when
  // foreshortened, so no tip projects beyond the actual end of the vector.
  function vector(c,x,y,dx,dy,width,colour,tip){
    const size=hypot(dx,dy);
    if(size<.8) return;
    const a=dx/size, b=dy/size;
    const head=min(.53*size,tip), half=min(width*.5,head*.18);
    const hx=x+dx, hy=y+dy, px=hx-head*a, py=hy-head*b;
    c.fillStyle=colour; c.beginPath();
    c.moveTo(x-half*b,y+half*a);
    c.lineTo(px-half*b,py+half*a);
    c.lineTo(px-head*.31*b,py+head*.31*a);
    c.lineTo(hx,hy);
    c.lineTo(px+head*.31*b,py-head*.31*a);
    c.lineTo(px+half*b,py-half*a);
    c.lineTo(x+half*b,y-half*a); c.closePath(); c.fill();
  }

  // x and z span the transverse plane. The local field is along +y. Viewed
  // from slightly above, a positive gyromagnetic ratio turns +x towards +z.
  function draw(c,W,H,t,v){
    const alpha=ease(4.28,5.045,t);
    if(!alpha) return;
    prepare();
    const {T1,T2,polarise}=RFMatch.receiver;
    const A0=1-exp(-polarise/T1);
    const A=v.A/A0;
    const open=ease(4.35,6.53,t);
    const settle=ease(8.18,11.98,t);
    const inclination=.49+.15*open+.186*settle;
    const sy=sin(inclination);
    const az=-.33+.18*open+.29*settle;
    const portrait=H>W;
    const S=portrait ? min(H/2,W) : min(W/2,H);

    const slate='#bdd4e4', white='#e7f4fa', gold='#ffcb82';
    const stroke=max(.82,S*.00197);
    const phase=v.phase+az;
    const reveal=ease(4.92,5.79,t);
    const measure=ease(0,.064,v.read);
    c.save();
    c.globalAlpha=alpha;
    const light=c.createRadialGradient(.32*W,.14*H,0,.40*W,.32*H,Math.max(W*.69,H));
    light.addColorStop(0,'#1b2c3a');
    light.addColorStop(.48,'#101c27');
    light.addColorStop(1,'#060b11');
    c.fillStyle=light;
    c.fillRect(0,0,W,H);

    // A short dolly out from the sample brings the macroscopic diagram into view.
    const scale=1+1.51*(1-open);
    const x0=portrait ? W/2 : W/2-.474*S*open;
    const y0=portrait ? H/2-.474*S*open : H/2;
    const cx=portrait ? W/2 : x0+.956*S*scale;
    const cy0=portrait ? y0+.956*S*scale : H/2;
    const r=S*scale*(.382+.037*settle);
    const focusFactor=focus(A);
    const initial=2.44*min(0,t-5.8);
    const angles=[];
    for(const p of packets){
      const q=p.phase+initial;
      const angle=phase + (A<1? Math.atan2((1-focusFactor**2)*sin(q),
        (1+focusFactor**2)*cos(q)+2*focusFactor):0) + v.read*p.offset/T2;
      angles.push(angle);
      const z=p.depth;
      const zoom=scale*(1+.045*z);
      const x=x0+S*zoom*(p.x*.135+z*.017*az);
      const y=y0+S*zoom*(p.y*.127+.011*z+.012*az*p.x);
      const L=S*zoom*.061;
      const a=cos(angle), b=-sin(angle)*sy;
      const strength=alpha*(.985-.30*z*z*4)*ease(5.65,2.4,hypot(p.x,p.y));
      const width=stroke*zoom*1.45;
      if(v.read>0){
        // Project a short history of each tip, including its frequency offset.
        const turn=min(2.2,max(-2.2,-(v.phase+v.read*p.offset/T2)*min(1,.065/v.read)));
        c.beginPath();
        for(let k=0;k<=18;k++){
          const q=angle+turn*k/18;
          c.lineTo(x+L*cos(q),y-L*sy*sin(q));
        }
        c.globalAlpha=strength*measure*.49;
        c.lineWidth=stroke*zoom*.95; c.strokeStyle=slate; c.stroke();
      }
      c.globalAlpha=strength;
      dot(c,x,y,width*1.06,slate);
      vector(c,x,y,L*a,L*b,width,white,L*.315);
    }

    // All packets share the same origin in the ensemble diagram. A fine
    // ring is the fully charged transverse amplitude, shown at display scale.
    const show=alpha*reveal;
    if(show>0){
      c.translate(cx,cy0);
      c.globalAlpha=show*.64; c.strokeStyle=slate; c.lineWidth=stroke*.92;
      c.beginPath(); c.ellipse(0,0,r,r*sy,0,0,tau); c.stroke();
      c.globalAlpha=show*.34;
      c.beginPath(); c.moveTo(-1.09*r,0); c.lineTo(1.09*r,0);
      c.moveTo(0,1.03*r); c.lineTo(0,-1.064*r);
      c.stroke();
      c.globalAlpha=show*.92;
      vector(c,0,0,0,-1.064*r,stroke*1.48,white,.075*r);

      // Transverse packet projections make dephasing visible independently
      // of the carrier. The gold vector follows the continuous distribution.
      for(const q of angles){
        const x=r*cos(q), y=-r*sy*sin(q);
        c.globalAlpha=show*.104;
        c.beginPath(); c.moveTo(0,0); c.lineTo(x,y);
        c.strokeStyle=slate; c.lineWidth=stroke*.85; c.stroke();
        c.globalAlpha=show*.87; dot(c,x,y,stroke*1.8,white);
      }
      if(v.read>0){
        const steps=Math.ceil(v.read*400);
        c.beginPath();
        for(let i=0;i<=steps;i++){
          const k=i/steps, q=az+v.phase*k, amp=r*exp(-v.read*k/T2);
          c.lineTo(amp*cos(q),-amp*sin(q)*sy);
        }
        c.lineWidth=stroke*1.68;
        c.strokeStyle=gold; c.globalAlpha=show*.77; c.stroke();
      }
      if(A>0){
        c.globalAlpha=show;
        const len=A*r*v.envelope;
        const x=len*cos(phase), y=-len*sin(phase)*sy;
        const fill=c.createLinearGradient(0,0,x,y);
        fill.addColorStop(0,'#f1af60');
        fill.addColorStop(.8,gold);
        fill.addColorStop(1,'#ffe7bd');
        vector(c,0,0,x,y,stroke*5.2,fill,r*.135);
      }
      c.globalAlpha=show;
      dot(c,0,0,stroke*3.4,A>0 ? gold : white);
    }
    c.restore();
  }
  globalThis.RFSpins={draw,prepare};
})();
