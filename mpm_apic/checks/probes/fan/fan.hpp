// Nonnegative fractional copies at a node. Every noncentral copy lies
// strictly on the material side of a single tool supporting plane.
// Freeze the fractions in the weak gradient, as in the mass transfer.
 vector<int> start,len,bins;
 static double ramp(double x) {x=clamp(x,0.,1.);return x*x*(3-2*x);}
 void initFan(){
  if(!visibility || blend || off<=0 || sectors<2 || sectors>24 || !(smear>0))
    throw runtime_error("invalid fan controls");
  const int nn=nx*ny;
  g.resize(nn);
  if(start.empty()){
   start.resize(P.size());len.resize(P.size());
   bins.assign(nn*(sectors+1),-1);
   w.reserve(14*P.size());
  }
  for(int j:extraBins)bins[j]=-1;
  extraBins.clear();w.clear();
  for(int k=0;k<=sectors;k++){
   double a=(-90-reliefDeg+(90+reliefDeg+rakeDeg)*k/sectors)*M_PI/180;
   planes[k]={cos(a),sin(a)};
  }
 }
 Vec planes[25];
 vector<int> extraBins;
 void fan(int p) {
  Vec x=P[p].x, r=x-Vec{V*t-rad,H-depth+rad};
  double u[25]={},s=0;
  for(int k=0;k<=sectors;k++){
   u[k]=ramp((r.dot(planes[k])-rad)/(smear*off));
   s+=u[k];
  }
  if(!(s>0))throw runtime_error("no separating plane");
  for(int i=start[p];i<start[p]+9;i++){
   Stencil e=w[i];
   if(!e.w)continue;
   // A whole quadratic B-spline footprint fits in the 2.13h disk.
   double gap=tool(x+Vec{e.x,e.y},V*t).gap;
   double center=ramp((gap/h-2.13)*2);
   if(center==1)continue;
   bool first=true;double sum=0;
   auto add=[&](int j,double f){
    if(f<=0)return;
    sum+=f;
    Stencil a={j,e.w*f,e.gx*f,e.gy*f,e.x,e.y};
    if(first){w[i]=a;first=false;}else w.push_back(a);
   };
   add(e.j,center);
   for(int k=0;k<=sectors;k++)if(u[k]>0){
    int slot=e.j*(sectors+1)+k;
    int &j=bins[slot];
    if(j<0){j=int(g.size());g.emplace_back();extraBins.push_back(slot);}
    add(j,(1-center)*(u[k]/s));
   }
   if(abs(sum-1)>2e-14 || first)throw runtime_error("fan partition");
  }
 }
