// Offline establishing shot for the RotorField demo. Shared BVH, STL former,
// copper wire and ray code live in field_lab_ray.cpp.
// clang++ -std=c++17 -O3 -ffast-math -mcpu=native field_lab_airframe.cpp $(pkg-config --libs --cflags libwebp) -o air
// ./air stl_aircraft toroid_former_v7.stl output_dir 960 16 0 96
// Camera ends in the orthographic coordinate system of aircraft.svg. CAD parts
// are in mm. The boom, propellers, sensor attachment and finishes are illustrative.
#define main macro_cli
#include "field_lab_ray.cpp"
#undef main
#include <string>
#include <numeric>
enum Material {sensor, carbon, wing, panel, simple, hardware, prop, pod, aluminum, copper};
vector<Material> mats;
void face(V a,V b,V c, Material m){
 V ab=b-a,ac=c-a,N=cross(ab,ac);
 if(dot(N,N)<1e-16f)return;
 N=norm(N);Box box;box.take(a);box.take(b);box.take(c);
 objects.push_back({box,(box.a+box.b)*.5f,int(triangles.size())});
 triangles.push_back({a,ab,ac,N,N,N});mats.push_back(m);
}
uint64_t quant(V a){
 auto enc=[](float q)->uint64_t{return lroundf((q+1200.f)*512.f);};
 return enc(a.x) | enc(a.y)<<21 | enc(a.z)<<42;
}
void finishpiece(int start){
 unordered_map<uint64_t,vector<pair<V,float>>> adj;
 for(int k=start;k<triangles.size();k++){
  auto &t=triangles[k];V P[]={t.a,t.a+t.ab,t.a+t.ac};
  for(int j=0;j<3;j++){
   V x=norm(P[(j+1)%3]-P[j]),y=norm(P[(j+2)%3]-P[j]);
   adj[quant(P[j])].push_back({t.na,acosf(clamp(dot(x,y),-1.f,1.f))});
  }
 }
 for(int k=start;k<triangles.size();k++){
  auto &t=triangles[k];V n=t.na;
  auto smoothNormal=[&](V p){
   V s{};for(auto &e:adj[quant(p)])if(dot(e.first,n)>.816f)s+=e.first*e.second;
   return dot(s,s)>1.e-10f?norm(s):n;
  };
  t.na=smoothNormal(t.a);t.nb=smoothNormal(t.a+t.ab);t.nc=smoothNormal(t.a+t.ac);
 }
}
void loadPart(filesystem::path file){
 auto name=file.stem().string();
 Material m=carbon;
 auto starts=[&](const char* prefix){return name.find(prefix)==0;};
 if(starts("wing_")||starts("vtail_"))m=wing;
 if(starts("nacelle_"))m=pod;
 if(starts("aileron")||starts("ruddervator"))m=panel;
 if(starts("hatch")||starts("tail_hatch")||starts("nose_ring")||starts("nose_bumper"))m=hardware;
 FILE *fp=fopen(file.c_str(),"rb");if(!fp){perror(file.c_str());exit(1);}
 uint32_t count;fseek(fp,80,SEEK_SET);if(!fread(&count,4,1,fp))abort();
 int start=triangles.size();
 for(unsigned i=0;i<count;i++){
  float f[12];unsigned short attr;
  if(!fread(f,48,1,fp)||!fread(&attr,2,1,fp))abort();
  V p[3];for(int j=0;j<3;j++)p[j]=v(820-f[3+j*3],-f[4+j*3],f[5+j*3]);
  face(p[0],p[1],p[2],m);
 }
 fclose(fp);finishpiece(start);
}
// Lathe profiles of the boom, collars and motor hardware.
void shaft(float x1,float x2,float y,float z,float r0,float r1, Material m,int N=40){
 int start=triangles.size();
 auto p=[&](float x,int j,float r){float a=j*2*PI/N;return v(820-x,y+r*cosf(a),z+r*sinf(a));};
 for(int i=0;i<N;i++){
  V a=p(x1,i,r0),b=p(x2,i,r1),c=p(x2,i+1,r1),d=p(x1,i+1,r0);
  face(a,b,c,m);face(c,d,a,m);face(p(x1,i,0),a,d,m);face(p(x2,i,0),c,b,m);
 }
 finishpiece(start);
}
void prepareAirframe(const char *folder,const char *former){
 prepare(former);mats.resize(triangles.size(),sensor);
 const float z=-30;V delta=v(-800,0,z);
 for(auto &t:triangles)t.a+=delta;
 for(auto &w:wires){w.a+=delta;w.b+=delta;}
 for(auto &o:objects){o.box.a+=delta;o.box.b+=delta;o.c+=delta;}
 nodes.clear();
 vector<filesystem::path> stls;
 for(auto &f:filesystem::directory_iterator(folder))if(f.path().extension()==".stl")stls.push_back(f.path());
 sort(stls.begin(),stls.end());if(stls.empty()){fprintf(stderr,"No STL files in %s\n",folder);exit(1);}
 for(auto &s:stls)loadPart(s);
 shaft(1101,1168,0,z,8,8,carbon);
 shaft(1168,1179,0,z,8,5.5,aluminum);
 shaft(1179,1598,0,z,5.5,5.5,aluminum);
 for(float x:{1124,1136,1160,1194,1206,1552,1566,1580}){
  float r=x<1168?10:7;shaft(x,x+6,0,z,r,r,hardware);
 }
 for(float sign:{-1.f,1.f}){
  float y=sign*235;
  shaft(178,220,y,41,14.5,14.5,hardware);
  shaft(186,190,y,41,15,15,aluminum);shaft(199,201,y,41,15,15,aluminum);
  for(int i=0;i<9;i++){
   float x0=i*PI/18,x1=(i+1)*PI/18;
   shaft(178-13*cosf(x0),178-13*cosf(x1),y,41,14.5*sinf(x0),14.5*sinf(x1),pod);
  }
 }
 build(0,objects.size());fprintf(stderr,"%zu meshes, %zu triangles, %zu BVH nodes\n",stls.size(),triangles.size(),nodes.size());
}
// Ortho air-to-air view. The small field of view keeps distant ground perspective
// separate from the short aircraft pass. Direction to the sun is fixed in world space.
V sun;
V airLight(V dir){
  // A broad, overcast sky, with a bright low cloud bank on the far side.
  // Reflections pick out the rounded wing edges even on the black finish.
  const V ground=v(.126,.136,.15),zenith=v(.24,.29,.35),haze=v(1.3,1.4,1.48);
  const float sky=smooth(-.19f,.10f,dir.z);
  const float bank=expf(-sqr((dir.z-.16f)/.18f))*smooth(-.48f,.91f,dir.y);
  const V clouds=v(1.04,1.08,1.11)*smooth(.08f,.61f,dir.x)*smooth(.04f,.56f,dir.z)*smooth(.72f,.06f,dir.y);
  return ground+sky*(haze+(zenith-haze)*sqrtf(max(0.f,dir.z))-ground)+bank*v(1.36,1.47,1.58)+clouds;
}
inline float noise(V p){
  uint32_t i=int(floorf(p.x*.78f))*0xa24baed5u ^ int(floorf(p.y*.78f))*0x9fb21c65u ^ int(floorf(p.z*.78f))*0x2c1b3c6du;
  i ^= i>>16;i*=0x7feb352du;i^=i>>15;
  return (i&65535)/65535.f-.5f;
}
template<int d> V shade(const Ray &r, const Hit &h){
 V p=r.o+r.d*h.t,n=normal(h,p,r.d);
 auto mat=h.id<0?copper:mats[h.id];
 float y=fabsf(p.y),x=820-p.x;
 V base=v(.047,.049,.051),f0=v(.041,.042,.044);
 float gloss=.016f;
 if(mat==wing||mat==panel){
  base=mat==wing?v(.081,.084,.087):v(.023,.025,.028);
  if(y>664)base=v(.014,.015,.017);
  if(y>658&&y<664)base=v(.137,.142,.145);
  if(y>742)base=v(.033,.035,.038);
  if(fabsf(y-273)<1.15||fabsf(y-458)<1.15||fabsf(y-622)<1.15)base*=.44f;
 }
 if(mat==carbon){
  if(x>1099)base=v(.011,.012,.014);
  if(fabsf(x-439)<1||fabsf(x-657)<1||fabsf(x-873)<1)base*=.27;
 }
 if(mat==hardware||mat==pod||mat==sensor){base=v(.008,.009,.011);f0=v(.032,.035,.038);gloss=.006f;}
 if(mat==aluminum){base=v(.18,.178,.17);f0=v(.32,.31,.3);gloss=.002f;}
 if(mat==copper){base=v(.4,.17,.047);f0=v(.72,.35,.126);gloss=.002f;}
 base*=1+.085f*noise(p);
 V surf=p+n*.035f;
 V refl=r.d-2.f*dot(n,r.d)*n,env=airLight(refl);
 float facing=sat(dot(sun,n));
 float energy=1;
 V envLight=v(.17,.188,.225)*(.66f+.34f*n.z)+v(.035,.039,.042)*(.57f-.39f*n.z);
 if constexpr(d==0){
  if(facing>0){Hit q;if(trace<true>(Ray(surf,sun),q))energy=.016f;}
  Hit q;Ray b(surf,refl);
  if(trace(b,q)){
    env=.52f*shade<1>(b,q);
    envLight*=.44f+.56f*smooth(.3f,29.f,q.t);
  }
 }
 V key=v(1.16f,1.105f,1.04f)*energy;
 float fresnel=pow5(1-sat(-dot(n,r.d)));
 float glossSun=expf(-max(0.f,1-dot(refl,sun))/gloss);
 V spec=f0+(1-f0)*fresnel;
 return base*(envLight+key*facing)+spec*(env+key*glossSun*(.048f/gloss));
}
// Analytical shutter integral of a pair of counter-rotating propellers. The disc
// opacity is the local blade duty cycle over the shutter angle. The propeller
// vanishes into its hub where the ray strikes the spinner or body first.
float rotor(const Ray &r,float maxT,int frame,V &light){
 if(fabsf(r.d.x)<.006f)return 0;
 float t=(636-r.o.x)/r.d.x;
 if(t<0||t>maxT)return 0;
 V p=r.o+t*r.d;
 float sign=p.y<0?-1.f:1.f;
 float y=p.y-sign*235,z=p.z-41,rad=sqrtf(y*y+z*z);
 if(rad<11.f||rad>129.f)return 0;
 float u=(rad-11.f)/118.f,taper=smooth(1.f,.92f,u);
 float chord=(.63f+.48f*sinf(PI*powf(u,.65f)))*15.f*taper;
 float angle=atan2f(z,y)+.16f*u;
 // Sample a fraction of a revolution at 24 fps, accounting for motion blur.
 float cycles=(sign>0?89.32f:83.47f);
 float theta=angle-sign*(2*PI*cycles*frame/24.f)-sign*.37f;
 float blur=.5f*2*PI*cycles/242.f,width=.5f*chord/rad;
 float dist=acosf(sat(fabsf(cosf(theta))));
 float alpha=sat((blur+width-dist)/(2*width+1.e-5f))*width/blur;
 float tip=smooth(106.f,109.f,rad)*(1-smooth(115.f,118.f,rad));
 light=v(.012,.014,.016)+v(.38,.39,.4)*tip;
 return sat(alpha);
}
void render(int idx,int width,int samples,uint8_t *pix,int stride){
 const float t=idx/95.f, ease=(1-t)*(1-t)*(1+1.25*t);
 const float az=-ease*.75f,el=PI/2-ease*1.18f;
 V eye=v(sinf(az)*cosf(el),-cosf(az)*cosf(el),sinf(el));
 V right=v(cosf(az),sinf(az),0),up=cross(eye,right);
 const float bank=-.115f*sinf(2*PI*t-.3f)*(1-t);
 auto rolled=[&](V a){return v(a.x,a.y*cosf(bank)+a.z*sinf(bank),-a.y*sinf(bank)+a.z*cosf(bank));};
 eye=rolled(eye);right=rolled(right);up=rolled(up);
 V center=rolled(v(65.f*ease,0,20*ease));
 sun=rolled(norm(v(.26f,-.72f,.74f)));
 float px=1760.f/width;
 int nt=min(8,max(3,int(thread::hardware_concurrency())-2));
 // Reject empty tiles in the orthographic projection before traversing the BVH.
 int side=(width+7)/8;
 vector<bool> mask(side*side,false);
 for(auto &node:nodes)if(node.n){
  V mid=(node.box.a+node.box.b)*.5f-center,rad=(node.box.b-node.box.a)*.5f;
  float x=.5f*width+dot(mid,right)/px,y=.5f*width-dot(mid,up)/px;
  float rx=dot(rad,high(right,-right))/px+1,ry=dot(rad,high(up,-up))/px+1;
  for(int i=max(0,int((x-rx)/8));i<=min(side-1,int((x+rx)/8));i++)
   for(int j=max(0,int((y-ry)/8));j<=min(side-1,int((y+ry)/8));j++)mask[j*side+i]=true;
 }
 for(float sign:{-1.f,1.f}){
  V mid=v(636,sign*235,41.f)-center;
  float x=.5f*width+dot(mid,right)/px,y=.5f*width-dot(mid,up)/px;
  float rx=130*sqrtf(max(0.f,1-right.x*right.x))/px+1,ry=130*sqrtf(max(0.f,1-up.x*up.x))/px+1;
  for(int a=max(0,int((x-rx)/8));a<=min(side-1,int((x+rx)/8));a++)
   for(int b=max(0,int((y-ry)/8));b<=min(side-1,int((y+ry)/8));b++)mask[b*side+a]=true;
 }
 atomic<int> row(0);vector<thread> workers;
 for(int k=0;k<nt;k++)workers.emplace_back([&](){
  for(int y;(y=row.fetch_add(1))<width;)for(int x=0;x<width;x++){
   if(!mask[(y/8)*side+(x/8)])continue;
   V sum{};float cov=0;
   for(int j=0;j<samples;j++){
    float a=(j+.5f)/samples,b=((j*(samples==16?7:(samples==9?4:3)))%samples+.5f)/samples;
    V o=center+eye*1800.f+right*((x+a-width*.5f)*px)+up*((width*.5f-y-b)*px);
    Ray ray(o,-eye);Hit h;
    bool opaque=trace(ray,h);
    V light{};float a0=rotor(ray,h.t,idx,light);
    if(opaque){sum+=shade<0>(ray,h)*(1-a0)+light*a0;cov+=1;}
    else if(a0>0){sum+=light*a0;cov+=a0;}
   }
   uint8_t *dst=pix+4*(y*stride+x);
   if(cov){sum/=float(cov);dst[0]=film(sum.x);dst[1]=film(sum.y);dst[2]=film(sum.z);dst[3]=(cov*255+samples/2)/samples;}
  }
 });
 for(auto &t:workers)t.join();
}
int main(int argc,char **argv){
 if(argc<4)return 2;
 int w=argc>4?atoi(argv[4]):896,samples=argc>5?atoi(argv[5]):16;
 int start=argc>6?atoi(argv[6]):0,count=argc>7?atoi(argv[7]):96;
 if(count!=1&&(start%16||count%16))return 3;
 auto t=chrono::steady_clock::now();prepareAirframe(argv[1],argv[2]);filesystem::create_directories(argv[3]);
 int size=count==1?w:4*w;
 vector<uint8_t> pixels(4*size*size);
 for(int i=start;i<start+count;i++){
  int tile=count==1?0:i%16;
  render(i,w,samples,pixels.data()+4*w*((tile/4)*size+tile%4),size);
  fprintf(stderr,"frame %d at %.2fs\n",i,chrono::duration<double>(chrono::steady_clock::now()-t).count());
  if(tile==15||count==1){
   char dest[1024];snprintf(dest,sizeof(dest),count==1?"%s/frame%02d.webp":"%s/air%d.webp",argv[3],count==1?i:i/16);
   uint8_t *encoded;size_t n=WebPEncodeRGBA(pixels.data(),size,size,4*size,94,&encoded);if(!n)return 4;
   FILE *fp=fopen(dest,"wb");if(!fp)return 5;
   fwrite(encoded,1,n,fp);fclose(fp);WebPFree(encoded);
   fill(pixels.begin(),pixels.end(),uint8_t(0));
  }
 }
}
