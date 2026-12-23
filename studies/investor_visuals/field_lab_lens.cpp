// Detail pass for the V7 winding. Built with the same flags as field_lab_ray.cpp.
// Published frames (960 x 480 tiles, 48 aperture samples, first frame 0, 32 frames)
// ./lens toroid_former_v7.stl output-dir 960 48 0 32
// Each sheet has 4x4 tiles. The aperture samples create the depth of field.
#define main standard_view_main
#include "field_lab_ray.cpp"
#undef main

void detail(int idx, int w,int h,int samples,uint8_t *pix,int stride){
 const float q=idx/31.f;
 const float az=-1.18+.72*q,el=.81f-.34f*q;
 const V eye=v(sinf(az)*cosf(el),-cosf(az)*cosf(el),sinf(el));
 const float roll=.13f+.30f*q;
 const V axis=v(cosf(az),sinf(az),0);
 const V right=axis*cosf(roll)+cross(eye,axis)*sinf(roll),up=cross(eye,right);
 const float angle=-.52f+.65f*q;
 const float r=23.65f-.84f*q;
 const V target=v(r*sinf(angle),-r*cosf(angle),31.3f-r);
 const float px=(34.f-20*q)/w;
 const float focus=.23f+.34f*q;
 const float aperture=.067f+.042f*q;
 const int nt=min(5,max(3,int(thread::hardware_concurrency())-3));
 atomic<int> row(0);
 vector<thread> workers;
 vector<V> lens(samples);
 for(int j=0;j<samples;j++){
   float b=j*2.39996323f,rad=sqrtf((j+.5f)/samples)*aperture;
   lens[j]=norm(-eye+rad*(right*cosf(b)+up*sinf(b)));
 }
 for(int k=0;k<nt;k++)workers.emplace_back([&](){
  for(int y;(y=row.fetch_add(1))<h;)for(int x=0;x<w;x++){
   V sum{};int cov=0;
   for(int j=0;j<samples;j++){
    float u=((j*7)%samples+.5f)/samples, vv=((j*11)%samples+.5f)/samples;
    V pt=target+eye*focus+right*((x+u-w*.5f)*px)+up*((h*.5f-y-vv)*px);
    V dir=lens[j];
    Ray ray(pt-dir*47.f,dir);Hit hit;
    if(!trace(ray,hit))continue;
    V p=ray.o+hit.t*dir;
    V n=normal(hit,p,dir);
    float key=.19f+.77f*smooth(14.f,0.f,fabsf(dot(right,p-target)-6+10*q));
    V c=radiance<0>(ray,hit);
    c*=v(1,.97,.94)*key;
    float rim=pow5(1.f-sat(-dot(n,dir)));
    c+=v(.12,.105,.088)*rim;
    if(hit.id>=0)c+=v(.002,.002,.002)*(.4f+.6f*n.z);
    sum+=c;cov++;
   }
   uint8_t*dst=pix+4*(y*stride+x);
   if(cov){sum/=float(cov);dst[0]=film(sum.x);dst[1]=film(sum.y);dst[2]=film(sum.z);dst[3]=(255*cov+samples/2)/samples;}
  }
 });
 for(auto &t:workers)t.join();
}
int main(int argc,char **argv){
 if(argc<3)return 2;
 int w=argc>3?atoi(argv[3]):832,h=w/2,spp=argc>4?atoi(argv[4]):24;
 int start=argc>5?atoi(argv[5]):0,count=argc>6?atoi(argv[6]):32;
 if(count!=1 && (start%16||count%16))return 3;
 prepare(argv[1]);filesystem::create_directories(argv[2]);
 int cols=count==1?1:4;
 vector<uint8_t> pixels(4*cols*cols*w*h);
 auto t=chrono::steady_clock::now();
 for(int i=start;i<start+count;i++){
  int tile=count==1?0:i%16;
  detail(i,w,h,spp,pixels.data()+4*w*((tile/4)*cols*h+tile%4),cols*w);
  fprintf(stderr,"frame %d at %.2fs\n",i,chrono::duration<double>(chrono::steady_clock::now()-t).count());
  if(tile==15||count==1){
   char dest[1024];snprintf(dest,sizeof(dest),count==1?"%s/frame%02d.webp":"%s/lens%d.webp",argv[2],count==1?i:i/16);
   uint8_t *enc;size_t n=WebPEncodeRGBA(pixels.data(),w*cols,h*cols,4*w*cols,91,&enc);
   if(!n)return 4;
   FILE *fp=fopen(dest,"wb");if(!fp)return 5;
   fwrite(enc,1,n,fp);fclose(fp);WebPFree(enc);
   fill(pixels.begin(),pixels.end(),uint8_t(0));
  }
 }
 return 0;
}
