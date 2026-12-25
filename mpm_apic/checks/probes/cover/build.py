"""Prueba otras formas de agrupar partículas visibles desde el filo."""
from pathlib import Path
import sys
m=Path(sys.argv[1])
o=Path(sys.argv[2])
s=(m/'chip.cpp').read_text()
a=s.index('   // Interval stabbing')
b=s.index('   for(int a=0;a<int(visList.size());a++){',a)
s=s[:a]+'#include "partition.hpp"\n'+s[b:].replace('left.first','count')
(o/'chip.cpp').write_text(s)
for f in ('mat.hpp','contact.hpp'):
 (o/f).write_bytes((m/f).read_bytes())
if (m/'branch.cpp').is_file():
 (o/'branch.cpp').write_text((m/'branch.cpp').read_text().replace('const bool control=kappa==0 && visibility && mobility==relax;', 'const bool control=false;'))
