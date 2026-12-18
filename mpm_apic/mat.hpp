#pragma once
#include <cmath>
#include <algorithm>
#include <stdexcept>
// SI. 3-D elastic left Cauchy-Green tensor with plane strain kinematics.
constexpr double rho=7870.,cp=486.,G=205e9/(2*1.29),K=205e9/(3*.42),Tr=293.15,Tm=1733.,beta=.9;
struct Mat {
 double bxx=1,byy=1,bxy=0,bzz=1,J=1,T=Tr,alpha=0,wp=0,xx=0,yy=0,xy=0,zz=0,q=0,ee=0;
 void step(double a,double b,double c,double d,double dt){
  const double f=a*bxx+b*bxy,g=a*bxy+b*byy,l=c*bxx+d*bxy,m=c*bxy+d*byy;
  double X=a*f+b*g,Y=c*l+d*m,R=c*f+d*g;
  J*=a*d-b*c;
  if(!(J>.2 && J<5 && T<Tm && T>0))throw std::runtime_error("solid / volume limit");
  const double L=std::log(J),Z=.5*std::log(bzz),mean=.5*(L-Z),D=.5*(X-Y),e=.5*(X+Y);
  double r=std::sqrt(D*D+R*R);
  double s=r<1e-6*e?.5/e*(1+r*r/(3*e*e)):.25/r*std::log((e+r)/(e-r));
  const double ex=mean-L/3+s*D,ey=mean-L/3-s*D,ez=Z-L/3,exy=s*R;
  xx=2*G*ex; yy=2*G*ey; zz=2*G*ez; xy=2*G*exy;
  q=std::sqrt(1.5*(xx*xx+yy*yy+zz*zz+2*xy*xy));
  if(q>J*553.1e6*std::min(1.,(Tm-T)/(Tm-Tr))){
   auto fun=[&](double u,double &deriv){
    double w=alpha+u, sq=q-3*G*u;
    double h=600.8e6*std::pow(w,.234), hard=553.1e6+h;
    double rate=u>dt?1+.0134*std::log(u/dt):1.;
    double tf=(Tm-T-beta*sq*u/(rho*cp))/(Tm-Tr);
    bool warm=tf<1;tf=std::min(tf,1.);
    double dr=u>dt?.0134/u:0,dh=w>0?.234*h/w:0;
    deriv=3*G+J*((dh*rate+hard*dr)*tf-double(warm)*hard*rate*beta*(sq-3*G*u)/(rho*cp*(Tm-Tr)));
    return sq-J*hard*rate*tf;
   };
   double der,res=fun(0,der);
   if(res>0){
    double lo=0,hi=q/(3*G),u=res/der;
    if(!(u>lo&&u<hi))u=.5*hi;
    {
     double hmax=(553.1e6+600.8e6*std::pow(alpha+hi,.234))*(1+.0134*std::log(std::max(1.,hi/dt)));
     if(J*hmax*beta*q>=3*G*rho*cp*(Tm-Tr))throw std::runtime_error("uniqueness");
    }
    for(int k=0;;k++){
     res=fun(u,der);
     if(std::abs(res)<=6e-14*q)break;
     if(k>240)throw std::runtime_error("JC solve failed");
     if(res>0)lo=u;else hi=u;
     double next=u+res/der;
     u=(lo<next&&next<hi&&k<16)?next:.5*(lo+hi);
    }
    double sq=q-3*G*u,v=sq/q;
    xx*=v;yy*=v;zz*=v;xy*=v;q=sq;alpha+=u;wp+=q*u;T+=beta*q*u/(rho*cp);
    if(!(T<Tm))throw std::runtime_error("melt");
    double t=(xx-yy)/(2*G),z=xy/G,h=std::sqrt(t*t+z*z);
    double amp=std::exp(2*L/3+(xx+yy)/(2*G)),ch=std::cosh(h),sh=h<1e-6?1+h*h/6:std::sinh(h)/h;
    X=amp*(ch+t*sh);Y=amp*(ch-t*sh);R=amp*z*sh;
    bzz=std::exp(2*L/3+zz/G);
   }
  }
  bxx=X;byy=Y;bxy=R;ee=.5*K*L*L+q*q/(6*G);
  xx+=K*L;yy+=K*L;zz+=K*L;
  if(!std::isfinite(ee))throw std::runtime_error("elastic failure");
 }
};
