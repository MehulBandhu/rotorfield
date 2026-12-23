// Scroll through five illustrative steps with the same set of points. The
// surface samples come from the GSI map used by the interactive experiment.
// Routes here only illustrate the test plan. They are not reported results.
(function () {
  'use strict';
  const {sin,cos,PI,min,max,abs,exp,pow}=Math,TAU=2*PI;
  const clamp=x=>max(0,min(1,x));
  function ease(a,b,x){const t=clamp((x-a)/(b-a));return t*t*(3-2*t)}
  function drawing(map,exterior){
    let seed=793187;
    const rand=()=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)/4294967296;
    const bytes=Uint8Array.from(atob(exterior),ch=>ch.charCodeAt(0));
    const view=new DataView(bytes.buffer),count=bytes.length/5;
    const shape=()=>new Float32Array(count*4);
    const survey=shape(),servers=shape(),distance=shape(),test=shape(),wing=shape(),scatter=shape();
    const stages=[survey,servers,distance,test,wing,survey];
    function sample(x,z){
      const u=clamp(x)*(map.w-1),v=clamp(z)*(map.h-1);
      const i=min(map.w-2,u|0),j=min(map.h-2,v|0),k=i+map.w*j;
      const f=u-i,g=v-j,h=map.values;
      return (1-g)*((1-f)*h[k]+f*h[k+1])+g*((1-f)*h[k+map.w]+f*h[k+map.w+1]);
    }
    // Three adjacent server cabinets. Weight the front rails and status
    // lights more heavily than vents so the bays stay legible on small screens.
    let length=0;
    const segments=[];
    function line(x,y,z,u,v,w,L=1,density=1){
      length+=Math.hypot(u-x,v-y,w-z)*density;
      segments.push([length,x,y,z,u-x,v-y,w-z,L]);
    }
    const top=.321,front=.173;
    for(let rack=-1;rack<=1;rack++){
      const x=rack*.252-.117,end=x+.234;
      const across=(y,z,L,n)=>line(x,y,z,end,y,z,L,n);
      const rail=(a,L,n)=>line(a,-top,front,a,top,front,L,n);
      const back=(a,y,L,n)=>line(a,y,-front,a,y,front,L,n);
      for(const side of [x,end]){
        rail(side,1.85,2.5);
        back(side,top,1.32,2.1);
      }
      rail(x+.013,.88,1.34);rail(end-.013,.88,1.34);
      across(top,front,1.9,2.7);across(-top,front,1.7,2.3);
      across(top,-front,1.18,1.85);
      across(top-.029,front,1.14,1.4);across(-top+.024,front,.9,1.4);
      for(let k=0;k<17;k++)back(x+.014+k*.0128,top,.43,.52);
      // Rack-mounted compute nodes, in two banks of five.
      for(let k=0;k<10;k++){
        const y=top-.038-.055*k-(k>=5?.013:0),z=front+.002;
        const a=x+.019,b=end-.019;
        const strip=(offset,L,n)=>line(a,y-offset,z,b,y-offset,z,L,n);
        strip(0,1.67,2.1);strip(.043,.95,1.34);
        for(const edge of [a,b])line(edge,y,z,edge,y-.043,z,1.2,2);
        for(let m=0;m<3;m++){
          const h=y-.012-.009*m;
          line(a+.01,h,z,b-.058,h,z,.47,.86);
        }
        for(let m=0;m<4;m++){
          const xx=a+.011+m*.032;
          line(xx,y-.009,z,xx,y-.035,z,.95,1.16);
        }
        // The short bright strokes read as individual LEDs without text.
        for(let m=0;m<3;m++){
          const a1=b-.012-m*.014;
          const lit=(k+2*rack+m+4)%4!==0;
          line(a1,y-.021,z,a1+.003,y-.021,z,lit?3.6:.6,lit?12:3);
        }
      }
      // Only the outer right-hand panel is exposed to the camera.
      if(rack===1){
        line(end,-top,-front,end,top,-front,1.48,2.3);
        back(end,-top,1.48,2.1);
        for(let k=0;k<28;k++){
          const z=front-.016-.0117*k;
          line(end,-top+.016,z,end,top-.016,z,k%9===0?.71:.29,k%9===0?1.1:.52);
        }
        for(const y of [-.266,.212])for(let k=0;k<7;k++)
          line(end,y+k*.008,-.12,end,y+k*.008,.12,.86,1.23);
      }
    }
    const put=(array,j,x,y,z,L)=>{
      array[j]=x;array[j+1]=y;array[j+2]=z;array[j+3]=L;
    };
    const ca=cos(.31),sa=sin(.31);
    const elevation=(x,z)=>sample(x,z)/1590;
    for(let i=0;i<count;i++){
      const j=i*4,f=rand(),g=rand(),r=rand();
      const intensity=.21+1.31*rand()**3;
      const dust=r>.982?rand()**2:0;
      const noise=(d=.15)=>d*dust*(rand()-.5);
      // Survey lines run across one continuous relief.
      const z=r<.76?Math.round(g*85)/85:g;
      const h=elevation(f,z),x=f-.5,y=z-.5;
      const X=x*ca-y*sa,Y=x*sa+y*ca;
      const width=.751/(1-Y*.34);
      const lineInk=r<.76?1:.43;
      const sun=.66+clamp((h-elevation(f-.005,z+.008))*91+.04);
      put(survey,j,X*width+.045+noise(.32),(.53*Y-h)*width+.012+noise(.55),Y,
          intensity*sun*lineInk*(.8+clamp(h*4)));
      // A shallow three-quarter view with real depth for the scroll parallax.
      const k=rand()*length;
      let lo=0,hi=segments.length-1;
      while(lo<hi){let m=(lo+hi)>>1;if(k<segments[m][0])hi=m;else lo=m+1}
      const [,sx,sy,sz,dx,dy,dz,light]=segments[lo];
      const d=rand(),lx=sx+dx*d,ly=sy+dy*d,lz=sz+dz*d;
      const px=lx*.898-lz*.44,pz=lx*.44+lz*.898;
      const q=.99/(1-.21*pz);
      const mist=rand()**5*.011+.0016;
      put(servers,j,px*q+mist*(rand()-.5)+noise(.42),(.289*pz-.957*ly-.025)*q+mist*(rand()-.5)+noise(.39),pz,
        light*intensity*.88);
      // Look down a longer strip, with the same ridges running into the distance.
      const trace=r>.89&&r<.98;
      const v=trace?.5+.197*sin(6.3*g):r<.71?Math.round(f*66)/66:f;
      const edge=g**.8,Z=edge-.55,ang=edge*5.5+.37;
      const diamond=.79/(1.12-Z*.85);
      const depth=elevation(.19+v*.55,edge);
      const axis=.178*sin(ang)+.048;
      put(distance,j,(axis+(v-.46)*.62)*diamond+noise(.51),.72*Z*diamond-depth*.75-.01+noise(.41),Z,
        intensity*(trace?2:r<.71?.77:.39)*(.47+edge)*(1.14+depth*2));
      // An illustrative circuit inside a bounded rectangular patch.
      let u=f,b=g,height=0,ink=.53;
      if(r<.59){
        b=Math.round(b*65)/65;
        height=elevation(.22+u*.43,.19+b*.43)*.53;
        ink=.51+height*1.85;
      }else if(r<.79){
        const top=rand()<.50;
        if(r<.69)u=g<.5?0:1;else b=f<.5?0:1;
        if(r<.69)b=f;else u=g;
        height=.021+(top?.21:0);ink=top?1.35:.62;
      }else if(r<.89){
        if(r<.86){
          u=f<.5?0:1;b=g<.5?0:1;height=.021+rand()*.21;ink=.91;
        }else{
          b=f<.5?0:1;u=g;height=.021+rand()*.21;ink=.26;
        }
      }else{
        u=.5+.345*cos(f*TAU);b=.5+.279*sin(f*TAU);
        height=.195+.012*sin(f*TAU);ink=1.9;
      }
      const xx=(u-.5)*.82,zz=(b-.5)*.62,depth4=.52*xx+.854*zz;
      const scale=.91/(1-.195*depth4);
      put(test,j,(xx*.854-zz*.52)*scale+noise(.13),
        (depth4*.545-height*.82+.081)*scale+noise(.32),depth4,ink*intensity);
      // The last drawing is the visible exterior of the assembled survey plane.
      const word=view.getUint32(5*i,true),ink5=bytes[5*i+4]/128;
      const x5=((word&2047)-875)/1610,y5=(((word>>>11)&2047)-875)/1610;
      put(wing,j,x5-.031+noise(.42),y5+.041+noise(.45),((word>>>22)*2-960)/1610,ink5*intensity*.70);
      // A small independent displacement and delay for each grain. No
      // intermediate silhouette. Reverse scrolling retraces the same path.
      const angle=TAU*rand(),rho=.097*Math.sqrt(-2*Math.log(1-rand()));
      put(scatter,j,rho*cos(angle),rho*sin(angle),rand(),intensity);
    }
    // Sub-pixel splatting onto a light buffer avoids hard, square particles.
    const table=new Uint8Array(4096);
    for(let i=0;i<table.length;i++)table[i]=Math.round(255*(1-exp(-i/215)));
    let data,light,W,H;
    return function render(ctx,progress,night=false,wide=false){
      const {width:w,height:h}=ctx.canvas;
      if(W!==w||H!==h){
        W=w;H=h;data=ctx.createImageData(w,h);light=new Float32Array(w*h);
      }else light.fill(0);
      const index=Math.min(4,Math.max(0,progress|0));
      const first=stages[index],second=stages[index+1];
      const m=ease(.13,.87,progress-index);
      const drift=sin(progress*1.59+.15)*.083;
      const unit=wide?min(w*.709,h*1.012):min(w*.921,h*1.01);
      const lum=212*pow(unit*unit/158000,.76);
      const count=first.length;
      for(let j=0;j<count;j+=4){
        const delay=.62*scatter[j+2];
        const t=ease(delay,delay+.38,m);
        const dx=first[j]*(1-t)+second[j]*t;
        const dy=first[j+1]*(1-t)+second[j+1]*t;
        const dz=first[j+2]*(1-t)+second[j+2]*t;
        const spread=4*t*(1-t);
        const x=dx+dz*drift+scatter[j]*spread;
        const y=dy+.36*dz*drift+scatter[j+1]*spread;
        const X=w*.5+unit*x,Y=h*.5+unit*y;
        if(X<0||Y<0||X>=w-1||Y>=h-1)continue;
        const L=lum*(first[j+3]*(1-t)+second[j+3]*t)*(1-.76*spread);
        const ix=X|0,iy=Y|0,p=iy*w+ix,f=X-ix,g=Y-iy;
        light[p]+=(1-f)*(1-g)*L;light[p+1]+=f*(1-g)*L;
        light[p+w]+=(1-f)*g*L;light[p+w+1]+=f*g*L;
      }
      const pixels=data.data;
      for(let i=0,j=0;i<light.length;i++,j+=4){
        const a=table[min(4095,light[i]|0)];
        if(wide){
          pixels[j]=13+a*.948;pixels[j+1]=17+a*.916;pixels[j+2]=23+a*.837;pixels[j+3]=255;
        }else{
          pixels[j]=night?255:16;pixels[j+1]=night?251:21;pixels[j+2]=night?239:27;pixels[j+3]=a;
        }
      }
      ctx.putImageData(data,0,0);
    };
  }
  if(typeof module==='object'&&module.exports){module.exports=drawing;return}
  const list=document.querySelector('ol.timeline');
  const map=window.RFMatch?.map;
  if(!list||list.children.length!==5||!map)return;
  const canvas=document.createElement('canvas'),ctx=canvas.getContext('2d');
  if(!ctx||typeof IntersectionObserver==='undefined')return;
  const wrap=document.createElement('div'),plate=document.createElement('div');
  wrap.className='rf-journey';plate.className='rf-grains';
  plate.setAttribute('aria-hidden','true');plate.append(canvas);
  list.before(wrap);wrap.append(plate,list);
  const rows=Array.from(list.children);
  const still=matchMedia('(prefers-reduced-motion:reduce), (max-height:395px)');
  const narrow=matchMedia('(max-width:630px)');
  const light=matchMedia('(prefers-color-scheme:light)');
  let draw=null,id=0,shown=false,prev=null,last=0,active=-1;
  let exterior=window.RotorFieldExterior;
  if(!exterior)whenNear(wrap,()=>{
    aircraftReady().then(()=>{exterior=window.RotorFieldExterior;reset()}).catch(()=>{});
  },1200);
  function schedule(){
    if(shown&&!id&&!document.hidden)id=requestAnimationFrame(paint);
  }
  function reset(){prev=null;active=-1;schedule()}
  function paint(now){
    id=0;
    if(!shown||document.hidden||!exterior)return;
    const {width,height}=plate.getBoundingClientRect();
    if(!width||!height)return;
    const dpr=min(2.3,window.devicePixelRatio||1,Math.sqrt(640000/(width*height)));
    const w=Math.round(width*dpr),h=Math.round(height*dpr);
    if(canvas.width!==w||canvas.height!==h){
      canvas.width=w;canvas.height=h;prev=null;
    }
    if(!draw)draw=drawing(map,exterior);
    const box=list.getBoundingClientRect();
    // The last step must be reachable even when the list ends the document.
    const centre=narrow.matches?(innerHeight+height+48)*.5:innerHeight*.5;
    const first=centre-rows[0].offsetHeight*.5;
    const below=max(0,document.documentElement.scrollHeight-(box.bottom+window.scrollY));
    const end=max(centre-box.height+rows[4].offsetHeight*.5,
                  innerHeight-box.height-below+26);
    const target=still.matches?4:4*clamp((first-box.top)/max(1,first-end));
    const dt=min(64,max(1,now-last));last=now;
    let p=target;
    // A short damping filter smooths wheel steps. Anchors and large jumps settle immediately.
    if(prev!==null&&!still.matches&&abs(target-prev)<1.6&&abs(target-prev)>.001){
      p=prev+(target-prev)*(1-exp(-dt/54));schedule();
    }
    if(p===prev)return;
    prev=p;
    const current=Math.round(p);
    rows.forEach((row,i)=>{
      const a=i===0?0:i-.5,b=i===4?4:i+.5;
      row.style.setProperty('--phase',String(clamp((p-a)/(b-a))));
      row.style.setProperty('--strength',String(1-ease(.10,.95,abs(p-i))));
      if(current!==active){
        row.toggleAttribute('data-current',current===i);
        row.toggleAttribute('data-passed',current>i);
      }
    });
    active=current;draw(ctx,p,!light.matches);
  }
  new IntersectionObserver(([entry])=>{
    shown=entry.isIntersecting;
    if(shown)reset();
  },{rootMargin:'220px 0px'}).observe(wrap);
  if(typeof ResizeObserver!=='undefined'){
    const resizer=new ResizeObserver(reset);
    resizer.observe(wrap);resizer.observe(plate);
  }
  addEventListener('scroll',schedule,{passive:true});
  addEventListener('resize',reset,{passive:true});
  addEventListener('pageshow',reset);
  document.addEventListener('visibilitychange',reset);
  for(const condition of [light,narrow,still])condition.addEventListener('change',reset);
})();
