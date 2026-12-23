// V7 macro shot. The part comes from the original CAD in millimetres.
// The partial enamel winding is illustrative, leaving one sector exposed.
// clang++ -std=c++17 -O3 -ffast-math -mcpu=native field_lab_ray.cpp $(pkg-config --libs --cflags libwebp) -o ray
// Published frames (640 px tiles, 24 samples per pixel, first frame 0, 48 frames)
// ./ray /path/to/toroid_former_v7.stl output-directory 640 24 0 48
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <thread>
#include <atomic>
#include <unordered_map>
#include <vector>
#include <webp/encode.h>
#include <chrono>
using namespace std;
using V = float __attribute__((ext_vector_type(3)));
constexpr float PI=3.141592654f, huge=1e20f, eps=.002f;
inline V v(float x,float y,float z){return V{x,y,z};}
inline V low(V a,V b){return __builtin_elementwise_min(a,b);}
inline V high(V a,V b){return __builtin_elementwise_max(a,b);}
inline float dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline V cross(V a,V b){return a.yzx*b.zxy-b.yzx*a.zxy;}
inline V norm(V a){return a/sqrtf(max(1e-25f,dot(a,a)));}
inline float sat(float a){return clamp(a,0.f,1.f);}
inline float smooth(float a,float b,float x){float u=sat((x-a)/(b-a));return u*u*(3-2*u);}
inline float pow5(float x){return x*x*x*x*x;}
inline float sqr(float x){return x*x;}
struct Ray{V o,d,inv;Ray(V p,V dir):o(p),d(dir),inv(1.f/(dir+1.e-18f)){}};
struct Box{
 V a=huge,b=-huge;
 void take(V p){a=low(a,p);b=high(b,p);}
 void take(Box c){a=low(a,c.a);b=high(b,c.b);}
 float area() const {V d=high(b-a,V{});return dot(d,d.yzx);}
 inline float hit(const Ray &r,float maxt) const {
   V t=(a-r.o)*r.inv,u=(b-r.o)*r.inv, l=low(t,u),h=high(t,u);
   float near=max(max(l.x,l.y),max(l.z,0.f)),far=min(min(h.x,h.y),min(h.z,maxt));
   return near<=far?near:huge;
 }
};
struct Tri{V a,ab,ac,na,nb,nc;};
struct Wire{V a,b,ax;float len;};
struct Primitive{Box box;V c;int id;};
struct Node{Box box;int left,right,n;};
struct Hit{float t=huge;int id=0;float u=0,v=0;};
vector<Tri> triangles;
vector<Wire> wires;
vector<Primitive> objects;
vector<Node> nodes;
constexpr float radius=.239f;
int build(int lo,int hi){
 int me=nodes.size();nodes.emplace_back();
 Box bound,centers;
 for(int j=lo;j<hi;j++){bound.take(objects[j].box);centers.take(objects[j].c);}
 nodes[me]={bound,lo,hi,hi-lo};
 if(hi-lo<=4)return me;
 // Binned surface-area heuristic with centroid partitioning.
 int axis=-1;float cutoff=0,best=huge;constexpr int N=12;
 for(int k=0;k<3;k++){
   float mn=centers.a[k],width=centers.b[k]-mn;
   if(width<1e-5f)continue;
   float scale=N/width;int count[N]={};Box bins[N];
   for(int j=lo;j<hi;j++){
     int b=clamp(int((objects[j].c[k]-mn)*scale),0,N-1);
     bins[b].take(objects[j].box);count[b]++;
   }
   float costs[N];Box box;int cnt=0;
   for(int j=0;j<N-1;j++){box.take(bins[j]);cnt+=count[j];costs[j]=box.area()*cnt;}
   cnt=0;box=Box{};
   for(int j=N-1;j>0;j--){
     box.take(bins[j]);cnt+=count[j];float cost=costs[j-1]+box.area()*cnt;
     if(cost<best && cnt>0 && cnt<hi-lo){best=cost;axis=k;cutoff=mn+j/scale;}
   }
 }
 if(axis<0)return me;
 int mid=partition(objects.begin()+lo,objects.begin()+hi,[&](auto &obj){return obj.c[axis]<cutoff;})-objects.begin();
 if(mid==lo||mid==hi)mid=(lo+hi)/2;
 int l=build(lo,mid),r=build(mid,hi);
 nodes[me]={bound,l,r,0};return me;
}
inline bool intersect(const Ray &r,int id,Hit &h){
 if(id>=0){
   auto &tri=triangles[id];
   V k=cross(r.d,tri.ac);
   float det=dot(tri.ab,k);
   if(fabsf(det)<1e-12f)return false;
   V s=r.o-tri.a;
   float u=dot(s,k)/det;if(u<0||u>1)return false;
   V q=cross(s,tri.ab);
   float w=dot(r.d,q)/det;if(w<0||u+w>1)return false;
   float t=dot(tri.ac,q)/det;
   if(t<=eps||t>=h.t)return false;
   h={t,id,u,w};return true;
 }
 const auto &e=wires[~id];
 V a=r.o-e.a;
 float ar=dot(a,e.ax),dr=dot(r.d,e.ax);
 V T=cross(e.ax,a),D=cross(e.ax,r.d);
 float A=dot(D,D), B=dot(T,D), C=dot(T,T)-radius*radius;
 float disc=B*B-A*C;
 if(disc<0||A<1e-11f)return false;
 float t=(-B-sqrtf(disc))/A;
 float l=ar+t*dr;
 if(l<0||l>e.len){
   V s=l<0?a:r.o-e.b;
   float k=dot(s,r.d);
   V off=s-r.d*k;float q=radius*radius-dot(off,off);
   if(q<0)return false;
   t=-k-sqrtf(q);
 }
 if(t<=eps||t>=h.t)return false;
 h={t,id,0,0};return true;
}
template<bool shadow=false> bool trace(const Ray &r,Hit &h){
 int stack[80];float dist[80];int top=0,cur=0;
 while(1){
   const Node &n=nodes[cur];
   if(n.n){
     for(int i=n.left;i<n.right;i++)if(intersect(r,objects[i].id,h) && shadow)return true;
   }else{
     int l=n.left,q=n.right;
     float x=nodes[l].box.hit(r,h.t),y=nodes[q].box.hit(r,h.t);
     if(x>y){swap(l,q);swap(x,y);}
     if(y<huge){stack[top]=q;dist[top++]=y;}
     if(x<huge){cur=l;continue;}
   }
   do{if(!top)return h.t<huge;--top;}while(dist[top]>=h.t);
   cur=stack[top];
 }
}
uint64_t key(V p){return (uint64_t((p.x+32)*13000)<<40)|(uint64_t((p.y+32)*13000)<<20)|uint64_t((p.z+32)*13000);}
void prepare(const char *file){
 FILE *fp=fopen(file,"rb");if(!fp){perror(file);exit(1);}
 uint32_t count;fseek(fp,80,SEEK_SET);fread(&count,4,1,fp);if(count!=85596)abort();
 unordered_map<uint64_t,vector<pair<V,float>>> adj;
 for(unsigned i=0;i<count;i++){
   float f[12];unsigned short attrib;if(!fread(f,48,1,fp)||!fread(&attrib,2,1,fp))abort();
   V P[3];Box b;
   for(int j=0;j<3;j++){P[j]=v(f[3+3*j],f[4+3*j],f[5+3*j]-12.2f);b.take(P[j]);}
   V a=P[0],ab=P[1]-a,ac=P[2]-a,n=norm(cross(ab,ac));
   for(int j=0;j<3;j++){
     V x=norm(P[(j+1)%3]-P[j]),y=norm(P[(j+2)%3]-P[j]);
     adj[key(P[j])].push_back({n,acosf(clamp(dot(x,y),-1.f,1.f))});
   }
   triangles.push_back({a,ab,ac,n,n,n});objects.push_back({b,(b.a+b.b)*.5f,int(i)});
 }
 fclose(fp);
 for(auto &t:triangles){
   V n=t.na;
   auto smoothNormal=[&](V p){
     V s{};for(auto &e:adj[key(p)])if(dot(e.first,n)>.907f)s+=e.first*e.second;
     return dot(s,s)>1.e-10f?norm(s):n;
   };
   t.na=smoothNormal(t.a);t.nb=smoothNormal(t.a+t.ab);t.nc=smoothNormal(t.a+t.ac);
 }
 const float section[][2]={{25.93,-7.8},{25.93,5.3},{25.85,5.65},{19.87,12.20},
 {19.43,12.53},{17.38,12.53},{16.84,12.27},{11.17,5.87},
 {10.88,5.23},{10.88,-7.77},{10.96,-8.1},{15.16,-12.35},
 {15.57,-12.55},{21.25,-12.55},{21.72,-12.32},{25.79,-8.27}};
 // Sweep analytic capsule segments around the V7 envelope, with one
 // pitch advance per circuit and a free end at each end of the pack.
 V last{};int turns=104;
 for(int j=0;j<=turns*16;j++){
   auto &rz=section[j%16];float theta=.88f+(j/16.f)*(2*PI/132);
   V p=v(rz[0]*cosf(theta),rz[0]*sinf(theta),rz[1]);
   if(j){
     Box b;b.take(p);b.take(last);b.a-=radius;b.b+=radius;
     objects.push_back({b,.5f*(p+last),~int(wires.size())});
     wires.push_back({last,p,norm(p-last),sqrtf(dot(p-last,p-last))});
   }
   last=p;
 }
 build(0,objects.size());fprintf(stderr,"%u STL triangles, %zu winding segments, %zu BVH nodes\n",count,wires.size(),nodes.size());
}
// Smooth rectangular soft boxes in an otherwise dark studio.
struct Panel{
 V w,u,vv,rgb;float width,height;
 Panel(V d,V up,float a,float b,V color):w(norm(d)),u(norm(cross(w,up))),vv(cross(u,w)),rgb(color),width(a),height(b){}
 V shade(V r) const{
  float d=dot(w,r);if(d<=0)return {};
  float x=fabsf(dot(u,r)),y=fabsf(dot(vv,r));
  float z=max(x/(width*d),y/(height*d));
  return rgb*(1-smooth(.36f,1.34f,z));
 }
};
const V Z={0,0,1};
const V keylight=norm(v(-.57f,-.71f,.81f)),rimlight=norm(v(.22f,1.f,.41f));
// A broad sunlit opening with the weaker return from the horizon and ground.
const Panel boxes[]={
 {v(-.42,-.85,1),Z,1.05,.29,v(2.85,2.63,2.24)},
 {v(.22,1,.35),Z,1.42,.18,v(1.7,1.47,1.21)},
 {v(.9,-.54,.15),Z,.13,.86,v(1.11,1.07,.99)},
 {v(-1,-.15,-.2),Z,.25,1.34,v(.28,.25,.22)},
 {v(.4,-1,-.87),Z,.86,.13,v(.21,.19,.16)},
 {v(.45,.04,1),Z,.61,.63,v(.45,.43,.41)},
 {v(-1,.38,.22),Z,.051,1.33,v(.78,.74,.71)}
};
inline V studio(V r){
 V c=v(.017,.016,.014)+v(.075,.072,.068)*max(0.f,r.z);
 for(auto &p:boxes)c+=p.shade(r);
 return c;
}
// Stationary grain on the printed surface, independent of the camera samples.
inline float formerGrain(V p){
 using I3 = int __attribute__((ext_vector_type(3)));
 auto g=__builtin_convertvector(__builtin_elementwise_floor(p*22.f),I3);
 uint32_t h=(g.x*131071u ^ g.y*0x1b873593u ^ g.z*0x9e3779b9u);
 h=(h^(h>>16))*0x7feb352du;
 return (h^(h>>15))*2.32830644e-10f-.5f;
}
V normal(const Hit &h,V point,V dir){
 V n;
 if(h.id<0){
   const auto &e=wires[~h.id];V a=point-e.a;
   n=norm(a-e.ax*clamp(dot(a,e.ax),0.f,e.len));
 }else{
   const auto &t=triangles[h.id];n=norm(t.na*(1-h.u-h.v)+t.nb*h.u+t.nc*h.v);
 }
 return dot(n,dir)<0?n:-n;
}
template<int depth> V radiance(const Ray &r,const Hit &h){
 V p=r.o+r.d*h.t,n=normal(h,p,r.d);
 bool cu=h.id<0;
 V base=cu?v(.192,.047,.014):v(.0158,.016,.0154);
 V f0=cu?v(.72,.228,.072):v(.024,.024,.024);
 float grain=0;
 if(!cu && depth==0){
   // A matte black PETG-CF print with faint 0.2 mm layer lines.
   float g=formerGrain(p);
   V slope=Z-n*n.z;
   float line=sinf(31.4159265f*p.z);
   n=norm(n+slope*(.037f*line+.081f*g));
   grain=.23f*g+.042f*line*(1-n.z*n.z);
 }
 V surf=p+n*.006f;
 V lit=v(.12,.12,.118)*(n.z*.38f+.76f);
 const V lights[]={keylight,rimlight};
 const V energies[]={v(1.17,1.085,.936),v(.78,.76,.72)};
 for(int i=0;i<2;i++){
  float cosine=dot(n,lights[i]);
  if(cosine<=0)continue;
  bool blocked=false;
  if(depth==0){Hit test;blocked=trace<true>(Ray(surf,lights[i]),test);}
  lit+=energies[i]*(cosine*(blocked?.09f:1.f));
 }
 V refl=r.d-2.f*dot(n,r.d)*n;
 V env;
 if constexpr(depth==0){
    Ray bounce(surf,refl);Hit h2;
    if(trace(bounce,h2))env=.69f*radiance<1>(bounce,h2);
    else env=studio(refl);
 }else env=studio(refl)*.62f;
 float fresnel=pow5(1.f-sat(-dot(n,r.d)));
 V spec=f0+(1.f-f0)*fresnel;
 // Broaden the reflection on the printed shell. A thin enamel layer
 // returns a neutral glint over the red copper conductor.
 if(!cu)env=.39f*env+.12f*(n.z+.92f);
 else {
   float turn=float((~h.id)/16);
   base*=1.f+.041f*sinf(turn*2.117f)+.019f*cosf(turn*.23f);
   spec+=v(.021f,.021f,.021f);
 }
 V c=(base*lit+env*spec)*(1.f+grain);
 if(!cu)c+=v(.105,.104,.099)*fresnel;
 return c;
}
uint8_t film(float c){
 float z=max(0.f,c*1.15f);
 z=(z*(2.51f*z+.03f))/(z*(2.43f*z+.59f)+.14f);
 return uint8_t(255.f*sqrtf(sat(z))+.5f);
}
void frame(int idx,int width,int samples,uint8_t *pix,int stride){
 const float q=idx/47.f,az=1.1f*(1-q)-.15f, el=1.548f-.935f*(1-sqr(1-q));
 V eye=v(sinf(az)*cosf(el),-cosf(az)*cosf(el),sinf(el));
 V right=v(cosf(az),sinf(az),0),up=cross(eye,right);
 float px=62.f/width;
 const int nt=min(5,max(3,int(thread::hardware_concurrency())-3));
 atomic<int> row(0);
 vector<thread> workers;
 for(int k=0;k<nt;k++)workers.emplace_back([&](){
   for(int y;(y=row.fetch_add(1))<width;){
    for(int x=0;x<width;x++){
     V sum{};int coverage=0;
     if(sqr(x-.5f*width)+sqr(y-.5f*width)<sqr(.473f*width)){
      for(int j=0;j<samples;j++){
       // Fixed Latin-hypercube pattern for stable, temporally coherent AA.
       float u=(j+.5f)/samples, vv=((j*(samples==9?4:(samples==4?3:(samples==24?7:13))))%samples+.5f)/samples;
       V origin=eye*36.f + right*((x+u-width*.5f)*px) + up*((width*.5f-y-vv)*px);
       Ray ray(origin,-eye);Hit h;if(!trace(ray,h))continue;
       sum+=radiance<0>(ray,h);coverage++;
      }
     }
     uint8_t *dst=pix+4*(y*stride+x);
     if(coverage){sum/=float(coverage);dst[0]=film(sum.x);dst[1]=film(sum.y);dst[2]=film(sum.z);dst[3]=(coverage*255+samples/2)/samples;}
    }
   }
 });
 for(auto &th:workers)th.join();
}
int main(int argc,char **argv){
 if(argc<3)return 2;
 int w=argc>3?atoi(argv[3]):576,samples=argc>4?atoi(argv[4]):32;
 int start=argc>5?atoi(argv[5]):0,count=argc>6?atoi(argv[6]):48;
 if(count!=1 && (start%16||count%16))return 3;
 auto t=chrono::steady_clock::now();
 prepare(argv[1]);filesystem::create_directories(argv[2]);
 int size=count==1?w:4*w;
 vector<uint8_t> pixels(4*size*size);
 for(int i=start;i<start+count;i++){
  int tile=count==1?0:i%16;
  frame(i,w,samples,pixels.data()+4*w*((tile/4)*size+tile%4),size);
  fprintf(stderr,"frame %d at %.2fs\n",i,chrono::duration<double>(chrono::steady_clock::now()-t).count());
  if(tile==15||count==1){
   char dest[1024];snprintf(dest,sizeof(dest),count==1?"%s/frame%02d.webp":"%s/macro%d.webp",argv[2],count==1?i:i/16);
   uint8_t *encoded;size_t n=WebPEncodeRGBA(pixels.data(),size,size,4*size,94,&encoded);if(!n)return 4;
   FILE *fp=fopen(dest,"wb");if(!fp)return 5;
   fwrite(encoded,1,n,fp);fclose(fp);WebPFree(encoded);
   fill(pixels.begin(),pixels.end(),uint8_t(0));
  }
 }
 return 0;
}
