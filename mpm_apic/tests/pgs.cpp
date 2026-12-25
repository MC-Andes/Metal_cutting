// Comprobar el impacto y el deslizamiento con y sin rozamiento.
#define CHIP_TEST
#include "chip.cpp"
#include <cassert>
int main() {
  double h = 25;
  for (int v : {0, 1})
    for (double mf : {0., .35})
      for (double off : {.0, .5}) {
        visibility = v;
        Sim s(h, 2, 25, mf, .32, off, .5, .24, 10.);
        s.P.clear();
        s.t = 500 * um / V;
        Vec x0 = {V * s.t - rad, H - depth + rad};
        for (double x : {-94., -70., -40., -10., 9.}) {
          Pt q;
          auto a = x * M_PI / 180;
          q.X = q.x = x0 + Vec{cos(a), sin(a)} * (rad + s.off);
          s.P.push_back(q);
        }
        s.solve(s.dt);
        double comp = 0, fric = 0, sign = 0, ke = 0;
        Vec mom;
        for (auto &p : s.P) {
          mom.add(p.v, s.m);
          ke += .5 * s.m * (p.v.norm2() + s.h * s.h / 4 * (p.Cx.norm2() + p.Cy.norm2()));
        }
        int loaded = 0;
        for (auto &r : s.hits) {
          auto vp = s.P[r.p].v - Vec{V, 0};
          double vn = vp.dot(r.n) + r.gap / s.dt, vt = vp.dot(r.t);
          double muPn = s.mu * r.jn;
          assert(r.jn >= 0 && abs(r.jt) <= muPn + 1e-12);
          if (r.jn > 0) loaded++;
          comp = max(comp, r.jn > 0 ? abs(vn) : max(-vn, 0.));
          fric = max(fric, abs(r.jt * vt + muPn * abs(vt)) * r.D);
          sign = max(sign, r.jt * vt);
        }
        double energy = (ke + s.z.p2g + s.z.g2p + s.z.nodal + s.z.fr + s.z.loss - s.z.work) / s.z.work;
        double impulse = sqrt((mom - s.z.tool).norm2() / s.z.tool.norm2());
        cout << "PGS " << v << " " << mf << " " << off << " " << s.visPairs << " " << s.visResidual << " "
             << s.maxit << " " << loaded << " " << comp << " " << fric << " " << sign << " " << impulse
             << " " << energy << "\n";
        assert(comp <= 1e-9 && fric < 1e-9 && sign < 1e-9 && impulse < 1e-12 && abs(energy) < 1e-12);
      }
}
