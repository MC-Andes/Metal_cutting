// Verificar las distancias al filo y el reparto entre vecinos.
#define CHIP_TEST
#include "chip.cpp"
#include <sstream>
#include <cassert>
static double gapAlong(Vec a, Vec b, double u) {
  const auto F = [&](double k) { return tool(a + (b - a) * k, u).gap; };
  double l = 0, r = 1;
  for (int i = 0; i < 80; i++) {
    double m = (2 * l + r) / 3, n = (l + 2 * r) / 3;
    if (F(m) < F(n))
      r = n;
    else
      l = m;
  }
  return min({F(l), F(r), F(0), F(1)});
}
static Vec Cx = {300, 800}, Cy = {-270, 90};
static Vec velocity(Vec x) {
  return Vec{.25, -.1} + Cx * x.x + Cy * x.y;
}
static void gridcheck(Sim &s) {
  auto &P = s.P;
  double h = s.h;
  fill(s.g.begin(), s.g.end(), Node{});
  for (int i = 0; i < int(P.size()); i++) {
    auto &p = P[i];
    p.v = velocity(p.x);
    p.Cx = Cx;
    p.Cy = Cy;
    p.a.xx = p.a.xy = p.a.yy = p.a.zz = double(i) * 1e3;
    p.eta = p.a.xx / K;
    s.stencil(i);
  }
  auto old = s.w;
  s.visPartition();
  vector<vector<int>> bucket(s.nx * s.ny);
  double mass = 0, heat = 0, pressure = 0, heatin = 0, pin = 0;
  for (auto &p : P) {
    heatin += p.a.T;
    pin += p.a.xx;
  }
  for (auto &n : s.g)
    if (n.m > 0) {
      mass += n.m;
      heat += n.T;
      pressure += n.p;
      n.v = n.v * (1 / n.m);
    }
  int physical = 0, collateral = 0, residual = 0;
  double verror = 0, derr = 0, blocked = 0, extra = 0;
  vector<int> orig(s.g.size(), -1);
  for (int i = 0; i < int(P.size()); i++) {
    auto &p = P[i];
    double u = V * s.t;
    Vec A, B, C, D;
    auto &w = s.w;
    for (int k = i * 9; k < i * 9 + 9; k++) {
      auto &e = w[k];
      auto &a = old[k];
      assert(a.w == e.w && a.x == e.x && a.y == e.y && a.gx == e.gx && a.gy == e.gy);
      if (orig[e.j] < 0)
        orig[e.j] = a.j;
      else
        assert(orig[e.j] == a.j);
      auto &n = s.g[e.j];
      A.add(n.v, e.gx);
      B.add(n.v, e.gy);
      C.add(n.v, e.w * e.x * 4 / (h * h));
      D.add(n.v, e.w * e.y * 4 / (h * h));
      if (e.w > 0) bucket[a.j].push_back(k);
    }
    verror = max(verror, sqrt((s.interp(i) - p.v).norm2()));
    derr = max({derr, sqrt((A - Cx).norm2()), sqrt((B - Cy).norm2()), sqrt((C - Cx).norm2()),
                sqrt((D - Cy).norm2())});
  }
  for (auto &b : bucket) {
    double mass0 = 0;
    for (int k : b) mass0 += s.w[k].w;
    for (int k : b) {
      int ia = k / 9;
      Vec a = P[ia].x;
      if (tool(a, V * s.t).gap > 4.5 * h) continue;
      for (int m : b)
        if (m < k) {
          int ib = m / 9;
          Vec c = P[ib].x;
          if (tool(c, V * s.t).gap > 4.5 * h) continue;
          double g = gapAlong(a, c, V * s.t);
          double cost = 2 * s.w[k].w * s.w[m].w / mass0;
          bool split = s.w[k].j != s.w[m].j;
          if (g < -1.e-14) {
            physical++;
            residual += !split;
            blocked += cost;
          } else if (split) {
            collateral++;
            extra += cost;
          }
        }
    }
  }
  cout << "TEST " << P.size() << ' ' << physical << ' ' << s.visPairs << ' ' << residual << ' '
       << s.visExtra << ' ' << blocked << ' ' << s.visCollateral << ' ' << abs(mass / P.size() - 1) << ' '
       << abs(heat / heatin - 1) << ' ' << abs(pressure / pin - 1) << ' ' << verror << ' ' << derr
       << '\n';
  assert(physical == int(s.visPairs) && residual == 0);
  assert(abs(blocked - s.visBlocked) < 1.e-12);
  assert(abs(mass / P.size() - 1) < 1.e-12 && abs(heat / heatin - 1) < 1.e-12 &&
         abs(pressure / pin - 1) < 1.e-12);
  assert(verror < 1.e-12 && derr < 1.e-7);
}
static void real(string folder, int frame) {
  double args[10];
  ifstream f(folder + "/inputs");
  for (auto &v : args) f >> v;
  assert(f);
  Sim s(args[0], int(args[1]), args[2], args[3], args[4], args[5], .5, args[7], args[8]);
  s.t = frame * args[8] * um / V;
  char fname[128];
  snprintf(fname, sizeof(fname), "/s%04d.csv", frame);
  ifstream data(folder + fname);
  string line;
  getline(data, line);
  s.P.clear();
  while (getline(data, line)) {
    for (char &c : line)
      if (c == ',') c = ' ';
    istringstream r(line);
    Pt p;
    double alpha;
    r >> p.X.x >> p.X.y >> p.x.x >> p.x.y >> p.v.x >> p.v.y >> alpha >> p.a.T;
    p.x = p.x * um;
    p.X = p.X * um;
    if (p.x.x > V * s.t - 400 * um && p.x.x < V * s.t + 300 * um && p.x.y > 280 * um && p.x.y < 900 * um)
      s.P.push_back(p);
  }
  assert(s.P.size() > 100);
  gridcheck(s);
}
int main(int argc, char **argv) {
  visibility = true;
  if (argc == 3) {
    real(argv[1], atoi(argv[2]));
    return 0;
  }
  for (double R : {10., 25., 50.})
    for (double A : {0., 10., 25.}) {
      rad = R * um;
      rakeDeg = A;
      Sim s(25, 2, 1, .35, .3, 0, .5, .13, 10);
      s.t = 350 * um / V;
      s.P.clear();
      Vec center = {V * s.t - rad, H - depth + rad};
      for (int k = 0; k <= 18; k++) {
        double theta = ((-90 - reliefDeg) + (90 + reliefDeg + A) * k / 18.) * M_PI / 180;
        for (double fac : {1.01, 1.4, 2.0, 3.5, 5.}) {
          Pt p;
          p.x = center + Vec{cos(theta), sin(theta)} * (rad * fac);
          s.P.push_back(p);
        }
      }
      gridcheck(s);
    }
}
