// A schematic of transverse spin directions.
// The physical clock, field and relaxation constants come from the same pulse
// as the receiver. No pre-rendered frames, accumulated phase or time steps.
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
    const n = 27;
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
    let row=0, col=0;
    packets.forEach((p,i)=>{
      p.phase=phases[i];
      const count=row%2?6:5;
      p.x=col-(count-1)/2+(random()-.5)*.21;
      p.y=row-2+(random()-.5)*.18;
      if(++col===count){row++;col=0}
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

  // Each sphere anchors one spin group. Show only its direction, so the
  // initial alignment and subsequent loss of coherence are one continuous shot.
  function draw(c,W,H,t,v){
    const alpha=ease(4.28,5.045,t);
    if(!alpha)return;
    prepare();
    const {T1,T2,polarise}=RFMatch.receiver;
    const A=v.A/(1-exp(-polarise/T1)),b=focus(A);
    const open=ease(4.35,6.53,t);
    const drift=ease(5.1,12.2,t);
    const sy=.71+.10*drift;
    const az=-.24+.13*open+.12*drift;
    const initial=2.44*min(0,t-5.8);
    const portrait=H>W;
    const width=min(max(W,H),min(W,H)*2.12),height=min(W,H);
    const zoom=1+1.27*(1-open)-.042*drift;
    const unit=min(width/1.59,height)*zoom;
    const align=A*v.envelope;
    const colour='rgb('+[222+33*align,235-26*align,246-103*align].map(Math.round).join(',')+')';
    c.save();
    const bg=c.createRadialGradient(.46*W,.34*H,0,.5*W,.46*H,.62*max(W,H));
    bg.addColorStop(0,'#1a2d3c');bg.addColorStop(.63,'#101d29');bg.addColorStop(1,'#080f17');
    c.globalAlpha=alpha;c.fillStyle=bg;c.fillRect(0,0,W,H);
    for(const p of packets){
      const q=p.phase+initial;
      const angle=az+v.phase+v.read*p.offset/T2+
        (A<1?Math.atan2((1-b*b)*sin(q),(1+b*b)*cos(q)+2*b):0);
      const z=p.depth;
      const along=width*zoom*(.154*p.x+z*.026*(drift-.5));
      const across=height*zoom*(.175*p.y+.012*az*p.x);
      const x=.5*W+(portrait?across:along);
      const y=.5*H+(portrait?along:across);
      const size=unit*(1+.31*z);
      const L=.091*size,r=.0175*size;
      c.globalAlpha=alpha*(.88+.22*z);
      vector(c,x,y,L*cos(angle),-L*sy*sin(angle),size*.0057,colour,L*.315);
      const pearl=c.createRadialGradient(x-.34*r,y-.43*r,0,x,y,r);
      pearl.addColorStop(0,'#ffffff');pearl.addColorStop(.45,'#dae5ec');
      pearl.addColorStop(.84,'#92a8bb');pearl.addColorStop(1,'#5c7689');
      dot(c,x,y,r,pearl);
    }
    c.restore();
  }
  globalThis.RFSpins={draw,prepare};
})();
