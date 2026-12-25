"""Incluye el cambio espacial de los pesos en la prueba del filo."""
from pathlib import Path
import sys
s=Path(sys.argv[1]).read_text()
s=s.replace('Freeze the fractions in the weak gradient, as in the mass transfer.', 'Include spatial derivatives of normalized fractions in the weak gradient.')
s=s.replace('double u[25]={},s=0;', 'double u[25]={},s=0;Vec grad[25],total;')
s=s.replace('   s+=u[k];','''   double a=clamp((r.dot(planes[k])-rad)/(smear*off),0.,1.);
   grad[k]=planes[k]*(6*a*(1-a)/(smear*off));
   total.add(grad[k],1.);
   s+=u[k];''')
s=s.replace('int j,double f){','int j,double f,Vec df){')
s=s.replace('e.gx*f,e.gy*f','e.gx*f+e.w*df.x,e.gy*f+e.w*df.y')
s=s.replace('add(e.j,center);','add(e.j,center,{});')
s=s.replace('add(j,(1-center)*(u[k]/s));','add(j,(1-center)*(u[k]/s),(grad[k]-total*(u[k]/s))*((1-center)/s));')
Path('fan.hpp').write_text(s)
