// Offline test only, 1 s time grid. The nominal route is a table of headings, every 50 m.
#include <Eigen/Core>
#include <cmath>
#include <algorithm>
using namespace Eigen;
constexpr int N=11;
using V=Matrix<double,N,1>;
using M=Matrix<double,N,N>;
using D=Vector2d;
using H2=Matrix<double,2,N>;
inline double sq(double a){return a*a;}
static inline double interp(const float *grid,int width,int height,D p,D &grad){
    double x=p.x()/37.5,y=p.y()/37.5;
    if(!(x>=0 && y>=0 && x<width-1 && y<height-1))return NAN;
    int i=int(x),j=int(y); x-=i; y-=j;
    auto a=grid+width*j+i;
    double l=a[0],r=a[1],u=a[width],v=a[width+1];
    grad=D((r-l)*(1-y)+(v-u)*y,(u-l)*(1-x)+(v-r)*x)/37.5;
    return (1-y)*((1-x)*l+x*r)+y*((1-x)*u+x*v);
}
static inline void obs(V &x,M &P,const V &H,double e,double var){
    V c=P*H;double S=var+H.dot(c);
    S=std::max(S,e*e/12.25);
    x.noalias()+=c*(e/S);P.noalias()-=c*c.transpose()/S;
}
// State = E,N,progress, cruise error, local speed error, crabbing, local heading error,
// scalar offset, normalised map residual, apparent visual scale and yaw bias.
extern "C" void replay(const float *grid,int w,int h,int n,const double *init,
            const double *heading,const double *vio,const double *sensor,double *out){
    V x=V::Zero(); x.head<2>()=Map<const D>(init);
    M P=M::Zero(),Q=M::Zero(),F=M::Identity();
    V sd;sd<<3,3,.1,.33,.5,.015,.011,120,1,.014,.013;
    P.diagonal()=sd.array().square();
    for(auto i:{4,6,8}){
        F(i,i)=std::exp(-1./(i==4?40.:(i==6?60.:10.)));
        Q(i,i)=sq(sd[i])*(1-sq(F(i,i)));
    }
    Q(7,7)=sq(.32); Q(9,9)=sq(.00015); Q(10,10)=sq(.00024);
    Q(0,0)=Q(1,1)=sq(.04);Q(2,2)=sq(.03);
    auto velocity=[&](double mid,H2 &J){
        const double v=15.+x[3]+x[4];
        double u=std::clamp((x[2]+mid*v)/50.,0.,399.999999);
        int i=int(u); double k=(u<=0 || u>=399.99999)?0.:(heading[i+1]-heading[i])/50.;
        double phi=heading[i]+(u-i)*(heading[i+1]-heading[i])+x[5]+x[6];
        D d(std::cos(phi),std::sin(phi)),l(-v*d[1],v*d[0]);
        J.setZero(); J.col(2)=k*l;J.col(3)=J.col(4)=d+mid*k*l;
        J.col(5)=J.col(6)=l;
        return D(v*d);
    };
    int used=0;for(int t=0;t<n;t++){
        if(t){
            H2 J;D vel=velocity(.5,J);
            if(vio){
                // Use relative VIO displacement through the present second only.
                D y=Map<const D>(vio+2*t)-Map<const D>(vio+2*t-2);
                // Scale and heading offsets are close to additive in speed and bearing.
                V hs=V::Zero();hs[3]=hs[4]=1;hs[9]=15.;
                obs(x,P,hs,y.norm()-15.-hs.dot(x),sq(.074));
                vel=velocity(.5,J);
                V hb=(vel[0]*J.row(1)-vel[1]*J.row(0)).transpose()/vel.squaredNorm();hb[10]=1;
                const double dyaw=atan2(y[1],y[0])-atan2(vel[1],vel[0])-x[10];
                obs(x,P,hb,atan2(sin(dyaw),cos(dyaw)),sq(.005));
                vel=velocity(.5,J);
            }
            x.head<2>()+=vel;x[2]+=15.+x[3]+x[4];
            F.topRows<2>()=J;F(0,0)=F(1,1)=1.;F(2,3)=F(2,4)=1.;
            for(auto i:{4,6,8})x[i]*=F(i,i);
            M tmp=F*P;P.noalias()=tmp*F.transpose();P+=Q;
        }
        if(sensor && std::isfinite(sensor[3*t])){
            const double lag=sensor[3*t+2];H2 J;D vel=velocity(-.5*lag,J);
            D pos=x.head<2>()-vel*lag;D grad;
            double pred=interp(grid,w,h,pos,grad);
            if(std::isfinite(pred) && P(0,0)+P(1,1)<sq(1500.)){
                double amp=std::min(200.,6.+38.*grad.norm());
                V H=-lag*J.transpose()*grad;H.head<2>()+=grad;H[7]=1;H[8]=amp;
                used++;obs(x,P,H,sensor[3*t]-pred-x[7]-amp*x[8],sq(sensor[3*t+1])+sq(3.));
            }
        }
        P=(.5*(P+P.transpose())).eval();
        double *r=out+6*t;r[0]=x[0];r[1]=x[1];r[2]=P(0,0);r[3]=P(1,1);r[4]=P(0,1);r[5]=used;
    }
}
