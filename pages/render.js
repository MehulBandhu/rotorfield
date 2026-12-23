function cloudRenderer(ctx) {
  const cache=[], rnd=rng(217), size=N*4;
  const from=new Float32Array(size), pose=from.slice(), dust=from.slice();
  const alpha=Uint8Array.from({length:4096},(_,i)=>round(255*(1-Math.exp(-i/225))));
  for(let j=0;j<size;j+=4) {
    const a=TAU*rnd(),r=.10*sqrt(-2*Math.log(1-rnd()));
    dust[j]=r*cos(a);dust[j+1]=r*sin(a);dust[j+2]=rnd();dust[j+3]=rnd()**9;
  }
  function shape(index) {
    if(cache[index])return cache[index];
    const s=cache[index]=new Float32Array(size);
    const random=rng(7157+index*121);
    let cursor=0;
    figures[index]((x,y,z,l)=>{
      const j=cursor*4, grain=random()**12*.085;
      s[j]=x+grain*(random()-.5);s[j+1]=y+grain*(random()-.5);s[j+2]=z;
      s[j+3]=l*(1-grain*9);cursor++;
    },random,N);
    return s;
  }
  let to, light, frame;
  function select(index) {
    from.set(pose);
    if(!to)for(let j=0;j<size;j+=4){
      from[j]=dust[j]*2.15;from[j+1]=dust[j+1]*1.58;
      from[j+2]=dust[j+2]-.5;from[j+3]=.07;
    }
    to=shape(index);
  }
  function draw(t,clock,day) {
    const w=ctx.canvas.width;
    if(frame?.width!==w) {
      frame=ctx.createImageData(w,w);light=new Float32Array(w*w);
    }else light.fill(0);
    const power=255*(w*w/158000)**.765;
    const yaw=.081*sin(clock*.53),pitch=.029*sin(clock*.72+.23);
    const s=sin(yaw),c=cos(yaw),p=sin(pitch),h=cos(pitch);
    const sway=.012*sin(clock*.96), haze=.016*cos(clock*.78);
    for(let j=0;j<size;j+=4) {
      const f=clamp((t-.48*dust[j+2])/.52);
      const a=f*f*(3-2*f),b=1-a,k=4*a*b;
      const x=pose[j]=b*from[j]+a*to[j]+k*dust[j];
      const y=pose[j+1]=b*from[j+1]+a*to[j+1]+k*dust[j+1];
      const z=pose[j+2]=b*from[j+2]+a*to[j+2];
      const intensity=pose[j+3]=(b*from[j+3]+a*to[j+3])*(1-.46*k);
      const X=(.5+c*x+s*z+dust[j+3]*sway)*w;
      const Y=(.5+h*y-p*(c*z-s*x)+dust[j+3]*haze)*w;
      if(X<0||Y<0||X>=w-1||Y>=w-1)continue;
      const ix=X|0,iy=Y|0,u=X-ix,v=Y-iy,pos=iy*w+ix;
      const L=power*intensity;
      light[pos]+=(1-u)*(1-v)*L;light[pos+1]+=u*(1-v)*L;
      light[pos+w]+=(1-u)*v*L;light[pos+w+1]+=u*v*L;
    }
    const pix=frame.data,r=day?30:255,g=day?34:250,b=day?38:238;
    for(let i=0,j=0;i<light.length;i++,j+=4) {
      pix[j]=r;pix[j+1]=g;pix[j+2]=b;pix[j+3]=alpha[min(4095,light[i]|0)];
    }
    ctx.putImageData(frame,0,0);
  }
  return {draw,select};
}
