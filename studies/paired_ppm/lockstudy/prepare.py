"""Reuse the archived filters. Record covariance and update counts. Add an IMU plus soft planned-motion prior."""
from pathlib import Path
import subprocess,shutil
D=Path(__file__).resolve().parent
p=D/'original.cpp'
if not p.exists():shutil.copy2(D.parents[2]/'tmp/route-check/polar.cpp',p)
source=p.read_text().replace('for(int t=0;t<n;t++){','int used=0;for(int t=0;t<n;t++){').replace('obs(x,P,H,sensor','used++;obs(x,P,H,sensor').replace('out[2*t]=x[0]; out[2*t+1]=x[1];','double *r=out+6*t;r[0]=x[0];r[1]=x[1];r[2]=P(0,0);r[3]=P(1,1);r[4]=P(0,1);r[5]=used;')
(D/'observed.cpp').write_text(source)
src=(D.parent/'results/long/curvature/fusion.cpp').read_text()
src=src.replace('double,12,','double,13,').replace('13,12>','13,13>').replace('double *out){','double *out, const double *route){')
src=src.replace('            x=F*x;', '''            // Progress integrates estimated speed. Prior corrections and readings can revise it.
            if(route){
                D vel=x.segment<2>(2);
                F.block<1,2>(12,2)=dt*vel.transpose()/std::max(.1,vel.norm());
            }
            x=F*x;''')
src=src.replace('        if(sensor &&', '''        if(route && k>0 && k%5==0){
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
        if(sensor &&''')
(D/'sequential.cpp').write_text(src)
for n in ['observed','sequential']:
    subprocess.run(['clang++','-std=c++17','-O3','-DNDEBUG','-shared','-fPIC','-I/opt/homebrew/include/eigen3',str(D/(n+'.cpp')),'-o',str(D/(n+'.dylib'))],check=True)

