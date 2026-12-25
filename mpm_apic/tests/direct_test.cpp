// Comparar dos formas de resolver los mismos contactos.
#define CHIP_TEST
#include "chip.cpp"
#include <cassert>
int main() {
  double worst = 0, momentum = 0;
  int tests = 0;
  for (double cap : {0., .04, 1.})
    for (int vv : {0, 1})
      for (double mf : {0., .35, .5})
        for (double off : {0., .5}) {
          visibility = vv;
          shearLimit = cap;
          Sim s(25, 2, 1, mf, .32, off, 0, .24, 10.);
          s.P.clear();
          s.t = 500 * um / V;
          Vec x0 = {V * s.t - rad, H - depth + rad};
          for (double x : {-94., -70., -40., -10., 9.}) {
            Pt q;
            double a = x * M_PI / 180;
            q.X = q.x = x0 + Vec{cos(a), sin(a)} * (rad + s.off);
            s.P.push_back(q);
          }
          s.solve(s.dt);
          const auto ref = s.hits;
          for (auto &r : s.hits) r.jn = r.jt = 0;
          double r2 = s.directContact(s.dt);
          assert(r2 < 1.e-18);
          Vec orig, now;
          for (size_t k = 0; k < s.hits.size(); k++) {
            const auto &r = s.hits[k], &a = ref[k];
            auto v = s.interp(r.p) - Vec{V, 0};
            double vn = v.dot(r.n) + r.gap / s.dt, vt = v.dot(r.t);
            assert(r.jn >= 0 && abs(r.jt) <= min(r.cap, mf * r.jn));
            assert(vn >= -1e-9 && (r.jn == 0 || abs(vn) < 1e-9));
            assert(abs(vt * r.jt + min(r.cap, mf * r.jn) * abs(vt)) * r.D < 1e-9);
            now.add(r.n, r.jn);
            now.add(r.t, r.jt);
            orig.add(a.n, a.jn);
            orig.add(a.t, a.jt);
          }
          worst = max(worst, sqrt(r2));
          momentum = max(momentum, sqrt((now - orig).norm2() / orig.norm2()));
          tests++;
        }
  cout << "CHECK " << tests << " residual " << worst << " relative difference from PGS " << momentum
       << endl;
  assert(momentum < 1e-6);
}
