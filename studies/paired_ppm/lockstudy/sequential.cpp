// Horizontal error-state simulation. Only inputs available at each epoch enter this filter.
#include <Eigen/Core>
#include <cmath>
#include <algorithm>
using namespace Eigen;
using V=Matrix<double,13,1>;
using M=Matrix<double,13,13>;
using D=Vector2d;
inline double sq(double a){return a*a;}
static inline double interp(const float *grid,int width,int height,D p,D *grad=nullptr){
    double x=p.x()/37.5,y=p.y()/37.5;
    if(!(x>=0 && y>=0 && x<width-1 && y<height-1))return NAN;
    int i=int(x),j=int(y); x-=i; y-=j;
    auto a=grid+width*j+i;
    double l=a[0],r=a[1],u=a[width],v=a[width+1];
    if(grad)*grad=D((r-l)*(1-y)+(v-u)*y,(u-l)*(1-x)+(v-r)*x)/37.5;
    return (1-y)*((1-x)*l+x*r)+y*((1-x)*u+x*v);
}
static inline void obs(V &x,M &P,const V &H,double e,double var,bool robust=false){
    V c=P*H;double S=var+H.dot(c);
    if(robust)S=std::max(S,e*e/12.25);
    x.noalias()+=c*(e/S);
    P.noalias()-=(c*c.transpose())/S;
}
extern "C" void estimate(const float *grid,int w,int h,int n,int mode,double speed,
                        const double *init,const double *motion,const double *sensor,double *out, const double *route){
    // mode 0 flight plan, 1 inertial, 2 feature flow with inertial. Time steps of 200 ms.
    constexpr double dt=.2;
    V x=V::Zero();x.head<4>()=Map<const Vector4d>(init);
    M P=M::Zero(),Q=M::Zero(),F=M::Identity();
    double cv=.019*speed,cp=.026*speed;
    const double tv=exp(-dt/85.),ab=1.,sl=1.;
    for(int j=0;j<2;j++){
        P(j,j)=9;
        P(2+j,2+j)=mode==0?sq(cp):sq(.10);
        P(4+j,4+j)=sq(.005);P(6+j,6+j)=sq(.00010);P(8+j,8+j)=sq(cv);
        F(j,2+j)=dt;
        if(mode!=0){
            constexpr double w2=9.80665/6371000.;
            F(j,j)-=.5*w2*dt*dt;
            F(2+j,j)=-w2*dt;
            F(2+j,4+j)=-dt;F(j,4+j)=-.5*dt*dt;
            F(4+j,4+j)=ab;F(4+j,6+j)=dt;
            F(6+j,6+j)=sl;
            Q(4+j,4+j)=sq(.00023)*dt;
            Q(2+j,2+j)=sq(.00055)*dt;
            F(8+j,8+j)=exp(-dt/600.);
            Q(8+j,8+j)=sq(cv)*(1-sq(F(8+j,8+j)));
        }else{
            F(2+j,2+j)=tv;Q(2+j,2+j)=sq(cp)*(1-tv*tv);
        }
    }
    P(10,10)=sq(120.);P(11,11)=1.;
    Q(10,10)=sq(.32)*dt;
    F(11,11)=exp(-dt*speed/130.);Q(11,11)=1.-sq(F(11,11));
    int used=0,miss=0;
    for(int k=0;k<n;k++){
        D a=Map<const D>(motion+4*k);
        if(k){
            if(mode!=0)a+=Map<const D>(init)*(9.80665/6371000.);
            // Progress integrates estimated speed. Prior corrections and readings can revise it.
            if(route){
                D vel=x.segment<2>(2);
                F.block<1,2>(12,2)=dt*vel.transpose()/std::max(.1,vel.norm());
            }
            x=F*x;
            if(mode==0)x.head<2>()+=a; // a is planned displacement
            else{x.head<2>()+=a*(.5*dt*dt);x.segment<2>(2)+=dt*a;}
            M tmp=F*P;
            P.noalias()=tmp*F.transpose();
            P+=Q;
            if(mode==2 && std::isfinite(motion[k*4+2])){
                for(int j=0;j<2;j++){
                    V H=V::Zero();H[2+j]=H[8+j]=1.;H[4+j]=dt*.5;
                    double val=motion[k*4+2+j]+dt*.5*(a[j]-x[j]*(9.80665/6371000.));
                    obs(x,P,H,val-H.dot(x),sq(.092),true);
                }
            }
        }
        if(route && k>0 && k%5==0){
            // The prior is the planned tangent at inferred progress. No true course or elapsed-distance input.
            // Allow slow, correlated departures in velocity using two existing bias states.
            double u=std::clamp(x[12]/50.,0.,399.9999999);
            int i=int(u);
            double theta=route[i]+(u-i)*(route[i+1]-route[i]);
            double curvature=(u>0. && u<399.999999) ? (route[i+1]-route[i])/50. : 0.;
            double u0=x[12]; D v(speed*cos(theta),speed*sin(theta));
            D slope=curvature*D(-v[1],v[0]);
            for(int j=0;j<2;j++){
                V H=V::Zero();H[2+j]=1.;H[8+j]=-1.;H[12]=-slope[j];
                double err=v[j]-slope[j]*u0-H.dot(x);
                obs(x,P,H,err,sq(2.4),true);
            }
        }
        if(sensor && std::isfinite(sensor[3*k])){
            double lag=sensor[3*k+2];
            D vel=x.segment<2>(2);if(mode==0)vel+=a/dt;
            D pos=x.head<2>()-vel*lag;
            D g;double model=interp(grid,w,h,pos,&g);
            if(std::isfinite(model) && P(0,0)+P(1,1)<sq(1500.)){
                // spatial residual is a single coloured process, separate from receiver jitter
                double amp=std::min(200.,6.+38.*g.norm());
                V H=V::Zero();H.head<2>()=g;H.segment<2>(2)=-lag*g;
                H[10]=1.;H[11]=amp;
                double err=sensor[3*k]-model-x[10]-amp*x[11];
                obs(x,P,H,err,sq(sensor[3*k+1])+sq(3.),true);used++;
            }else miss++;
        }
        P=(.5*(P+P.transpose())).eval();
        double *r=out+6*k;
        r[0]=x[0];r[1]=x[1];r[2]=P(0,0);r[3]=P(1,1);r[4]=P(0,1);r[5]=used;
    }
}
