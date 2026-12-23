// F450 sketch, dimensions in mm. The outboard probe sits on the centreline.
function quadCloud(put, random, count) {
  const {sin, cos, PI}=Math, sign=()=>random()<.5?-1:1;
  const yaw=.43, c=cos(yaw), s=sin(yaw);
  function particle(x,z,h,light) {
    const u=c*x+s*z, v=c*z-s*x, y=.79*v-.613*h, d=.613*v+.79*h;
    const k=1/(1-d/1850), mist=1.5+7*random()**4;
    put((u*k-39+mist*(random()-.5))/834, (y*k-2+mist*(random()-.5))/834,
        d/834,light*(.25+1.3*random()**2));
  }
  for(let i=0;i<count;i++){
    const group=random(), t=random(), side=sign(), turn=2*PI*random();
    if(group<.10){
      // Probe, mast, and the cable winding down its length.
      if(group<.012)particle(458+t*20,8*cos(turn),16+8*sin(turn),1.2);
      else{
        const x=55+410*t, a=group<.04?x*.077:turn, r=group<.04?5:2;
        particle(x,r*cos(a),16+r*sin(a),group<.04?.29:.62);
      }
    }else if(group<.22){
      // Two frame plates, battery and tie bands.
      if(group<.16){
        const a=t*PI*2, r=80-8*cos(4*a);
        particle(r*cos(a),r*sin(a),side*16,.62);
      }else{
        const x=group<.175?side*35:124*t-62;
        particle(x,34*Math.max(-1,Math.min(1,1.5*sin(turn))),41+21*Math.max(-1,Math.min(1,1.5*cos(turn))),group<.175?.84:.5);
      }
    }else{
      const a=sign(), b=sign(), X=a*159, Z=b*159;
      if(group<.32){
        const r=group<.3?14:22;
        particle(X+r*cos(turn), Z+r*sin(turn), group<.3?5+29*t:0, .72);
      }else if(group<.54){
        // Tapered truss arms, with undercarriage curving out below.
        const leg=group<.37, r=leg?65+t*(140-33*t):64+154*t;
        const w=(leg?6:(18-7*t))*(group>.478?2*Math.abs((t*6%1)*2-1)-1:side);
        const h=leg?-15-132*t**1.75:(group>.478?11:random()<.64?13:-13);
        particle(a*(r+w)*.707,b*(r-w)*.707,h,leg?.59:.75);
      }else{
        const rim=group<.67;
        const angle=rim?turn:(a>0?(b>0?1.05:-.38):(b>0?.37:1.36));
        const r=rim?126-13*random()**3:side*(6+120*t);
        const chord=rim?0:side*((3+13.6*sin(PI*(t**.74))**.7)*Math.min(1,9*(1-t)**.55))*(group<.77?sign():2*random()-1);
        particle(X+r*cos(angle+yaw)-chord*sin(angle+yaw),Z+r*sin(angle+yaw)+chord*cos(angle+yaw),
                 42+chord*.17*side,rim?.36:1.02);
      }
    }
  }
}
