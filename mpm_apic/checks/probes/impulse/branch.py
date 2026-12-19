"""Build isolated short sensitivities from the exact bulk source and tracer."""
from pathlib import Path
import sys
m=Path(sys.argv[1])
o=Path(sys.argv[2])
s=(m/'chip.cpp').read_text()
s=s.replace("double mobility=0, storage=0;", """double mobility=0, storage=0;
double kappa=0, tau=1e-8, diss=0;
vector<double> Q;""")
s=s.replace('   p.ptau=K*(p.logJ+p.eta);','   p.ptau=K*(p.logJ+p.eta+kappa*Q[i]);')
s=s.replace(':K*p.eta;',':K*(p.eta+kappa*Q[i]);')
s=s.replace('  const double gamma=', '''  double decay=exp(-d/tau);
  const double gamma=''')
s=s.replace('   p.logJ=log(p.a.J);','''   p.logJ=log(p.a.J);
   // Extra Maxwell branch at fixed endpoint deformation. Record dissipated energy.
   const double qstar=Q[i]+(p.logJ-prev);
   Q[i]=decay*qstar;
   diss+=.5*K*kappa*vol*(qstar*qstar-Q[i]*Q[i]);''')
assert s.count('kappa*Q[i]')==3
(o/'chip.cpp').write_text(s)
s=(m/'checks/trace.cpp').read_text()
s=s.replace('if(argc!=4)','if(argc!=8)')
s=s.replace(' check();\n double peak=', ''' check();
 Q.assign(s.P.size(),0);
 kappa=stod(argv[4]);tau=stod(argv[5])*1e-9;visibility=stoi(argv[6]);
 mobility=stod(argv[7]);
 const bool control=kappa==0 && visibility && mobility==relax;
 auto energy=[&](){
  double sum=0;
  for(size_t i=0;i<s.P.size();i++){
   auto &p=s.P[i];auto &q=p.a;
   sum+=.5*s.m*(p.v.norm2()+.25*s.h*s.h*(p.Cx.norm2()+p.Cy.norm2()));
   sum+=s.vol*(q.ee+s.bulkExtra(p)+.5*K*kappa*Q[i]*Q[i]+q.wp*(1-::beta)+rho*cp*(q.T-Tr));
  }
  return sum+.1*s.z.fr;
 };
 double e0=energy(),loss0=s.relocation,work0=s.z.work;
 Vec impulse=s.z.tool;double t0=s.t;
 double peak=''')
s=s.replace('  ++frame;check();','  ++frame;if(control)check();else s.dump(frame);')
s=s.replace(' ofstream p("peak.csv");',''' double dw=s.z.work-work0;
 cout<<"BRANCH "<<kappa<<" "<<tau<<" "<<visibility<<" "<<mobility<<" "<<(s.z.tool.x-impulse.x)/(s.t-t0)<<" "<<-(s.z.tool.y-impulse.y)/(s.t-t0)<<" "<<100*(energy()-e0-dw)/dw<<" "<<100*diss/dw<<" "<<100*(s.relocation-loss0)/dw<<" "<<s.mxerr<<" "<<s.minGap/um<<endl;
 ofstream p("peak.csv");''')
(o/'branch.cpp').write_text(s)
