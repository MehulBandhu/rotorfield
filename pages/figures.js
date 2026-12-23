// The seven links have separate silhouettes. Positions are in fractions of the drawing width.
const {PI,cos,sin,abs,sqrt,pow,min,max,round}=Math, TAU=2*PI;
const N=32768, clamp=x=>max(0,min(1,x));
function rng(seed) {
  return ()=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)/4294967296;
}
function earth(put,rnd,n) {
  // A tilted, centred dipole. In magnetic latitude b, the field lines have r = L cos²(b).
  const R=.225,tilt=-.34,ct=cos(tilt),st=sin(tilt);
  const tip=(x,y,z,l)=>put(x*ct-y*st,x*st+y*ct,z,l);
  for(let i=0;i<n;i++){
    if(i<n*.49) {
      const lng=rnd()*PI-PI/2,lat=Math.asin(2*rnd()-1);
      const x=sin(lng)*cos(lat),y=-sin(lat),z=cos(lng)*cos(lat);
      const latitude=Math.asin(-y*.97+z*.2431);
      const longitude=Math.atan2(x,z*.97+y*.2431);
      const k=(360+Math.floor(62+longitude*180/PI))%360+360*Math.floor(90-latitude*180/PI);
      const isLand=land.charCodeAt(k>>3)&(128>>(k&7));
      const diffuse=clamp(.63-.45*x-.32*y+.2*z);
      const rad=R*(1+.01*(rnd()-.5));
      const ink=isLand?.69+diffuse:.013+.017*diffuse;
      tip(rad*x,rad*y,rad*z,ink*(.35+rnd()**2*1.84)+.45*(1-z)**6);
    }else if(i<n*.53){
      const u=TAU*rnd(),r=R*(1+.03*(rnd()-.5));
      tip(r*cos(u),r*sin(u),0,.9*rnd());
    }else{
      const j=Math.floor(rnd()*6),L=R+.036+j*.042;
      const pole=Math.acos(sqrt(R/L)),b=(2*rnd()-1)*pole;
      const a=PI*(rnd()>.5?1:0)+round((rnd()-.5)*4)*.34+.006*(rnd()-.5);
      const r=L*cos(b)**2+(rnd()-.5)*(.001+.039*rnd()**5);
      const x=r*cos(b)*cos(a),y=-r*sin(b),z=r*cos(b)*sin(a);
      const yy=y*.908-z*.419,zz=y*.419+z*.908;
      const light=zz<0&&x*x+yy*yy<R*R?0:pow(abs(cos(a)),6)*(.76+.94*rnd());
      tip(x,yy,zz,light);
    }
  }
}
function prototype(put,rnd,n) {
  // Paired sensor bottles and the enclosure on the PPM-Lite bench unit.
  function plot(x,y,z,l) {
    const u=.911*x-.412*z,v=.412*x+.911*z;
    put(u+.009,.475*v-.88*y+.014,v*.88+y*.475,l*(.33+1.36*rnd()**2));
  }
  for(let i=0;i<n;i++){
    const p=rnd(),ang=TAU*rnd(),t=rnd(),side=rnd()<.5?-1:1;
    if(p<.57){
      let r=.101,h=.332*t-.21,ink=.85;
      if(p<.32) {
        h=round(24*t)/24*.332-.21;
        r+=.003*rnd();
        ink=sin(ang-.42)>0?.97:.19;
      }else if(p<.43) {
        h=(rnd()<.5?-1:1)*.166-.044;
        r=.116-.009*rnd();
      }else if(p<.53) {
        h=.122+.085*t;r=.097-.065*t;ink=.47;
      }else {
        h=.207+.015*rnd();r=.032*rnd()**.25;
      }
      plot(-.219+r*cos(ang),h,side*.164+r*sin(ang),ink);
    }else {
      const cx=.166,a=.196,b=.176,c=.132,cy=-.078;
      const x=(2*rnd()-1)*a,z=(2*rnd()-1)*b,y=(2*t-1)*c;
      if(p<.71){
        const e=rnd()<.5?1:-1;
        if(p<.615)plot(cx+x,cy+c*side,b*e,1.04);
        else if(p<.667)plot(cx+side*a,cy+c*e,z,1.04);
        else plot(cx+side*a,cy+y,b*e,1.04);
      }else if(p<.852){
        const front=p<.8;
        plot(cx+x,cy+(front?y:c),front?b:z,front?.12:.27);
      }else if(p<.898)plot(cx+side*a,cy-.026,z,.5);
      else if(p<.942){
        const v=round(rnd());
        plot(cx+(v?x*.25:.051*side),cy+c+.005,(v?.047*side:z*.266)-.034,1.7);
      }else if(p<.972)plot(cx-.135+.014*cos(ang),cy+c+.071*t,.014*sin(ang),1.4);
      else plot(cx+.097+.018*cos(ang),cy+c+.01,.095+.018*sin(ang),1.2);
    }
  }
}
function toroid(put,rnd,n){
  // Rounded former in the proportions of the miniature design, with illustrative winding.
  for(let i=0;i<n;i++){
    const v=rnd()*TAU, u=TAU*((rnd()*72|0)+v/TAU)/72;
    const rounded=q=>Math.sign(q)*abs(q)**.48;
    const wire=rnd()<.82, t=wire?u:TAU*rnd();
    const r=.307+rounded(cos(v))*(wire?.123:.113);
    const x=r*cos(t),z=r*sin(t),y=rounded(sin(v))*(wire?.18:.17);
    const dy=.63*z-.777*y;
    const light=clamp(.46+.54*(.77*sin(v)+.63*cos(v)*sin(t)));
    const rim=clamp(1-abs(.77*sin(v)+.63*cos(v)*sin(t)));
    put(.917*x+.399*dy,.917*dy-.399*x,.777*z+.63*y,(wire?1:.19)*(.1+light**3+rim**5*.69)*(.4+rnd()));
  }
}
function survey(put,rnd,n) {
  const {values,w,h}=RFMatch.map;
  function sample(x,y) {
    const u=clamp(x)*(w-1),v=clamp(y)*(h-1);
    const i=min(w-2,u|0),j=min(h-2,v|0),k=i+w*j, f=u-i,g=v-j;
    return ((1-g)*((1-f)*values[k]+f*values[k+1])+g*((1-f)*values[k+w]+f*values[k+w+1]))/2180;
  }
  for(let i=0;i<n;i++){
    const track=rnd()<.081,x=track?.06+.88*rnd():rnd();
    const y=track?.50+.20*sin(TAU*x+.8):round(rnd()*61)/61;
    const height=sample(x,y),z=.454*(x-.5)+.891*(y-.5);
    const scale=.685/(1-.25*z);
    const slope=(height-sample(x+.006,y+.006))*47;
    const brightness=track?2.48:.15+clamp(slope+.33+height)*1.24;
    put(((x-.5)*.891-(y-.5)*.454)*scale+.02,(.63*z-height-(track?.11:0))*scale-.014,z,brightness*(.18+1.48*rnd()**2));
  }
}
function network(put,rnd,n) {
  // Abstract network, layers in perspective.
  const rows=[4,7,9,7,3], layers=rows.map((size,k)=>Array.from({length:size},(_,i)=>{
    const x=(k-2)*.189,y=(i-(size-1)/2)*.081,z=(k-2)*.065;
    return [x+.24*y,y-.14*x,z+.09*y];
  }));
  for(let i=0;i<n;i++){
    const node=rnd()<.47;
    const layer=rnd()*(node?5:4)|0;
    const pick=k=>layers[k][rnd()*rows[k]|0];
    const [x,y,z]=pick(layer);
    if(node){
      const a=rnd()*TAU,r=.018*(1-rnd()**3*.91);
      put(x+r*cos(a),y+r*sin(a),z,.45+rnd());
    }else{
      const [u,v,w]=pick(layer+1),t=rnd();
      put(x+(u-x)*t,y+(v-y)*t,z+(w-z)*t,.13+.49*rnd()**3);
    }
  }
}
function plane(put,rnd,n) {
  const src=atob(RotorFieldExterior);
  const view=new DataView(Uint8Array.from(src,a=>a.charCodeAt(0)).buffer);
  for(let i=0;i<n;i++){
    const d=view.getUint32(i*5,true);
    put(((d&2047)-875)/1780-.046,(((d>>>11)&2047)-875)/1780+.041,
        ((d>>>22)*2-960)/1780,view.getUint8(i*5+4)/128*(.27+1.45*rnd()**3));
  }
}
const figures=[earth,prototype,quadCloud,toroid,survey,network,plane];
