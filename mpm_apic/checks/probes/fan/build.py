"""Reparte la contribución de cada partícula entre caras próximas del filo."""
from pathlib import Path
import sys
m=Path(sys.argv[1])
o=Path(sys.argv[2])
s=(m/'chip.cpp').read_text().replace('bool visibility=false;', '''bool visibility=false;
#ifndef PLANES
#define PLANES 8
#endif
#ifndef SMEAR
#define SMEAR 1.0
#endif
constexpr int sectors=PLANES;
constexpr double smear=SMEAR;''')
s=s[:s.index(' void visPartition()')]+'#include "fan.hpp"\n'+s[s.index(' void stencil('):]
s=s.replace('  auto *k=&w[p*9];','  start[p]=int(w.size());')
s=s.replace('i;*k++={l,v,','i;w.push_back({l,v,')
s=s.replace('X,Y};\n   Node &n=g[l];','''X,Y});
  }
  if(q.x.x<=V*t+5*h && q.x.y>=H-depth-5*h)fan(p);
  len[p]=int(w.size())-start[p];
  for(int k=start[p];k<int(w.size());k++){
   auto &e=w[k];int l=e.j;double v=e.w,X=e.x,Y=e.y;
   Node &n=g[l];''')
s=s.replace('active.clear();hits.clear();','active.clear();hits.clear();initFan();').replace('  if(visibility)visPartition();','')
s=s.replace('w[9*r.p]','w[start[r.p]]').replace('w[9*p]','w[start[p]]').replace('w[9*i]','w[start[i]]').replace('w[i*9]','w[start[i]]')
s='\n'.join(line.replace('k<9','k<len['+('r.p' if 'r.p' in line else 'p' if 'start[p]' in line else 'i')+']') for line in s.split('\n'))
assert 'initFan();' in s and 'fan(p);' in s
(o/'chip.cpp').write_text(s)
s=(m/'contact.hpp').read_text()
s=s.replace('r.p*9','start[r.p]').replace('9*r.p','start[r.p]').replace('9*b.p','start[b.p]').replace('k<9','k<len[r.p]').replace('l<9','l<len[b.p]')
(o/'contact.hpp').write_text(s)
(o/'mat.hpp').write_bytes((m/'mat.hpp').read_bytes())
if (m/'branch.cpp').is_file():
 (o/'branch.cpp').write_text((m/'branch.cpp').read_text().replace('const bool control=kappa==0 && visibility && mobility==relax;', 'const bool control=false;'))
if not (m/'branch.cpp').is_file():
 # The integer partition counts are inapplicable to a fractional cover.
 s=(o/'chip.cpp').read_text()
 s=s.replace('   auto &e=w[k];int l=e.j;double v=e.w,X=e.x,Y=e.y;', '''   auto &e=w[k];int l=e.j;double v=e.w,X=e.x,Y=e.y;
   if(v>0 && l>=nx*ny){
    int slot=extraBins.at(l-nx*ny);
    Vec r=q.x-Vec{V*t-rad,H-depth+rad};
    if(r.dot(planes[slot%(sectors+1)])<=rad)throw runtime_error("not exterior");
    fractional++;
   }''')
 a=s.index('  cout<<"VIS frame')
 b=s.index('\n',a)
 s=s[:a]+'''  cout<<"FAN frame "<<frame<<" planes "<<sectors+1<<" fractional "<<fractional<<endl;'''+s[b:]
 s=s.replace(' vector<int> active;', ' unsigned long long fractional=0;\n vector<int> active;')
 (o/'chip.cpp').write_text(s)
