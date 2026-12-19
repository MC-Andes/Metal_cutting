// Manufactured transfer with translating tool. Check each shared copy using
// an independent segment test, affine APIC reproduction and weak-gradient moments.
#define CHIP_TEST
#include "chip.cpp"
int main(){
 visibility=true;rad=39*um;rakeDeg=0;V=.5;
 Sim s(25,2,1,.35,.32,.5,0,0,10);
 auto ref=s.P;
 int phases=60;
 double err=0;long long pairs=0,links=0;
 for(int phase=0;phase<phases;phase++){
  s.t=(.0003+s.h*phase/phases)/V;
  s.P.clear();
  for(auto p:ref){
   if(abs(p.x.x-V*s.t)>6*s.h || abs(p.x.y-520*um)>6*s.h)continue;
   if(tool(p.x,V*s.t).gap<s.off)continue;
   s.P.push_back(p);
  }
  for(int k=0;k<=48;k++){
   double a=(-97.+97.*k/48.)*M_PI/180;
   Pt p;p.x=Vec{V*s.t-rad,H-depth+rad}+Vec{cos(a),sin(a)}*(rad+s.off);
   s.P.push_back(p);
  }
  for(auto &p:s.P){
   p.Cx={350,-40};p.Cy={90,620};p.v=p.Cx*p.x.x+p.Cy*p.x.y;
  }
  for(auto &n:s.g)n=Node{};
  s.active.clear();s.initFan();
  for(int i=0;i<int(s.P.size());i++)s.stencil(i);
  vector<vector<int>> used(s.g.size());
  double mass=0;
  for(int j:s.active){
   auto &n=s.g[j];n.v=n.v*(1/n.m);mass+=n.m;
  }
  err=max(err,abs(1-mass/s.P.size()));
  for(int i=0;i<int(s.P.size());i++){
   auto x=s.P[i].x;
   Vec a,b,c,d;double m=0;
   for(int k=s.start[i];k<s.start[i]+s.len[i];k++){
    auto &e=s.w[k];if(e.w<=0)continue;
    auto v=s.g[e.j].v;
    m+=e.w;a.add(v,e.gx);b.add(v,e.gy);c.add(v,e.w*e.x);d.add(v,e.w*e.y);
    for(int l:used[e.j]){
     if(l==i)throw runtime_error("duplicate transfer");
     Vec y=s.P[l].x;
     for(int step=1;step<16;step++)
      if(tool(x+(y-x)*(step/16.),V*s.t).gap< -1e-14)throw runtime_error("through tool");
     ++pairs;
    }
    used[e.j].push_back(i);links++;
   }
   err=max({err,abs(m-1),sqrt((s.interp(i)-s.P[i].v).norm2()),
     sqrt((a-s.P[i].Cx).norm2())*s.h,sqrt((b-s.P[i].Cy).norm2())*s.h,
     sqrt((c*(4/(s.h*s.h))-s.P[i].Cx).norm2())*s.h,
     sqrt((d*(4/(s.h*s.h))-s.P[i].Cy).norm2())*s.h});
  }
 }
 cout<<"fan phases "<<phases<<" links "<<links<<" pairs "<<pairs<<" max error "<<err<<endl;
 return err>1e-12 || pairs==0;
}
