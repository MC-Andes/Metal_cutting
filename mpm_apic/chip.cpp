#include "mat.hpp"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <vector>
#include <string>
#include <cstdio>
#include <cstdlib>
using namespace std;
// En el cálculo se usan metros, segundos, kg, Pa y K. La entrada de longitudes usa µm.
constexpr double um = 1e-6, H = 600 * um, depth = 100 * um, width = 1e-3;
double L = 1500 * um;
double V = 25. / 60., rad = 25 * um, rakeDeg = 10, reliefDeg = 7, mls = 0;
bool visibility = false;
// Las pruebas de presión y de rozamiento se activan por separado.
double gradDiv = 0, shearLimit = 0;
int sweep = 0;
bool instrument = false;
double mobility = 0, storage = 0;
int orderHP = 2;
struct Vec {
  double x = 0, y = 0;
  Vec operator+(Vec b) const { return {x + b.x, y + b.y}; }
  Vec operator-(Vec b) const { return {x - b.x, y - b.y}; }
  Vec operator*(double s) const { return {x * s, y * s}; }
  void add(Vec b, double s) {
    x += s * b.x;
    y += s * b.y;
  }
  double dot(Vec b) const { return x * b.x + y * b.y; }
  double norm2() const { return dot(*this); }
};
struct Surface {
  Vec n;
  double gap;
};
// Distancia al filo redondeado y dirección de salida. Dentro del metal de la herramienta, gap < 0.
Surface tool(Vec p, double u) {
  const Vec rake = {cos(rakeDeg * M_PI / 180), sin(rakeDeg * M_PI / 180)},
            relief = {-sin(reliefDeg * M_PI / 180), -cos(reliefDeg * M_PI / 180)};
  Vec r = p - Vec{u - rad, H - depth + rad};
  bool onRake = rake.x * r.y - rake.y * r.x >= 0, onRelief = relief.x * r.y - relief.y * r.x <= 0;
  if (onRake && (!onRelief || r.dot(rake) >= r.dot(relief))) return {rake, r.dot(rake) - rad};
  if (onRelief) return {relief, r.dot(relief) - rad};
  double d = sqrt(r.norm2());
  return {r * (1. / d), d - rad};
}
struct Node {
  Vec v, f, star, v0;
  double m = 0, T = 0, heat = 0, I = 0, p = 0;
};
struct Stencil {
  int j;
  double w, gx, gy, x, y;
};
// Cada punto viaja con el acero. X guarda el origen y x la posición actual.
// Cx y Cy describen cómo varía la velocidad en torno al punto.
struct Pt {
  Vec X, x, v, Cx, Cy;
  Mat a;
  double eta = 0, logJ = 0, ptau = 0, ph = 0;
  bool contact = false;
};
struct Hit {
  int p;
  Vec n, t;
  double gap, D, jn = 0, jt = 0, cap = 1.e100;
};
// Sumas de trabajo, impulsos y pérdidas que se conservan al reanudar.
struct Ledger {
  double work = 0, fr = 0, loss = 0, err = 0;
  Vec tool, support;
  double p2g = 0, g2p = 0, projection = 0, clamp = 0, workInt = 0, dtDiss = 0, delta = 0, frMin = 0,
         nodal = 0;
};
struct Sim {
  double h, dp, S, mu, dt, m, vol, cfl, off, blend, origin, dxout;
  int lower = 0;
  bool clampNode(int j) const {
    if (!lower) return j < 5 * nx;
    // Sujetar solo la base de la pieza. La viruta puede caer al pasar el extremo.
    const double x = (j % nx - base) * h + origin;
    return j < (lower + 5) * nx && x >= -1.5 * h && x <= L + 1.5 * h;
  }
  int nx, ny, base;
  vector<Node> g;
  vector<Pt> P;
  vector<Stencil> w;
  vector<Hit> hits;
  Ledger z;
  double t = 0, minGap = 1, minTemp = 1e5, maxSlip = 0, peak = 0, mxerr = 0, excess = 0;
  int step = 0, maxit = 0;
  double pLo = 0, pHi = 0;
  double relocation = 0, volumeNet = 0, volumeRoundoff = 0;
  double maxEta = 0, rawLo = 0, rawHi = 0, accumulated = 0;
  int transfers = 0;
  vector<double> filterIn;
  ofstream hist, frames;
  Sim(double hu, double ppc, double scale, double fric, double courant, double offset, double avg,
      double phase, double spacing)
      : h(hu * um), dp(h / ppc), S(scale), mu(fric), cfl(courant), off(offset * dp), blend(avg),
        origin(phase * h), dxout(spacing * um) {
    if (!(h > 0 && ppc >= 1 && S >= 1 && mu >= 0 && cfl > 0 && cfl <= .5 && off >= 0 && off <= dp &&
          blend >= 0 && blend < 1 && dxout > 0))
      throw runtime_error("invalid discretization or material control");
    int px = lround(L / dp), py = lround(H / dp);
    if (abs(px * dp - L) > 1e-12 || abs(py * dp - H) > 1e-12) throw runtime_error("tiling");
    nx = ceil((L + 1.5e-3) / h) + 10;
    ny = ceil((L + 1.e-3) / h) + 10;
    base = ceil(.55e-3 / h) + 4;
#ifdef FREE_END
    lower = int(ceil(1.6e-3 / h));
    ny += lower;
    nx += int(ceil(1.e-3 / h));
#endif
    g.resize(nx * ny);
    for (int j = 0; j < py; j++)
      for (int i = 0; i < px; i++) {
        Vec x = {(i + .5) * dp, (j + .5) * dp};
        Pt p;
        p.X = p.x = x;
        P.push_back(p);
      }
    // S = 1 conserva la masa física. La velocidad de las ondas limita el paso.
    w.resize(9 * P.size());
    vol = dp * dp * width;
    m = vol * rho * S * S;
    dt = cfl * h * S / sqrt((K + 4 * G / 3) / rho);
    cout << setprecision(12) << "N " << P.size() << " dt " << dt << " steps/10um " << 10 * um / (V * dt)
         << " mass " << m * P.size() << "\n";
    hist.open("history.csv");
    hist
        << setprecision(14)
        << "step,t,u,dt,Fx,Fy,W,Kin,elastic,plastic,heat,friction,defect,momentum,minGap,maxIter,errV,maxT,maxAlpha,pmin,pmax,minJ,maxJ,count,slip,lossN,peakV,p2g,g2p,projection,clamp,workInt,dtDiss,delta,frMin,minT,nodal,closure,pLowAll,pHighAll,volLoss,etaNet,etaNetMax,volSteps,maxEta,rawLow,rawHigh\n";
    frames.open("frames.csv");
    frames << setprecision(16) << "frame,t,u\n";
  }

  // Cada intervalo representa las direcciones que separan un punto del filo.
  // Si no hay una dirección común, separamos el nodo en grupos para que
  // el metal no transmita fuerza ni calor a través de la herramienta.
  struct VisEntry {
    double lo, hi;
    int row, next, group = 0;
  };
  unsigned long long visPairs = 0, visResidual = 0, visSplits = 0, visExtra = 0, visSteps = 0;
  double visBlocked = 0, visCollateral = 0;
  vector<int> active;
  vector<int> visHead, visActive, visList;
  vector<VisEntry> visLinks;
  vector<int> visSave;
  void visPartition() {
    const int nn = nx * ny;
    g.resize(nn);
    if (visHead.size() != size_t(nn)) visHead.assign(nn, -1);
    visActive.clear();
    visLinks.clear();
    const double U = V * t, bottom = H - depth;
    const double amin = (-90. - reliefDeg) * M_PI / 180, amax = (rakeDeg)*M_PI / 180;
    if (!(amin < amax && amax - amin < M_PI && amin <= 0 && amax >= 0))
      throw runtime_error("unsupported visibility angle");
    const double mid = .5 * (amin + amax);
    const Vec center = {U - rad, bottom + rad};
    // El alcance de un punto es 1,5 √2 h. Se revisan también sus vecinos hasta 4,5 h.
    const double reach = 2.13 * h;
    const double R = rad - 1.e-15; // 1 fm guard for floating-point tangencies
    for (int ip = 0; ip < int(P.size()); ip++) {
      Vec x = P[ip].x;
      if (x.x > U + 4.5 * h || x.y < bottom - 4.5 * h) continue;
      double lo = 1, hi = -1;
      for (int k = 9 * ip; k < 9 * (ip + 1); k++) {
        auto &e = w[k];
        if (e.w <= 0) continue;
        int j = e.j;
        if (visHead[j] == -1) {
          // Omitir los puntos que no pueden alcanzar el filo.
          Vec pos = x + Vec{e.x, e.y};
          if (tool(pos, U).gap > reach) continue;
        }
        if (lo > hi) {
          Vec r = x - center;
          double a = atan2(r.y, r.x);
          if (a > mid + M_PI) a -= 2 * M_PI;
          if (a < mid - M_PI) a += 2 * M_PI;
          double span = atan2(sqrt(max(0., r.norm2() - R * R)), R);
          lo = max(amin, a - span);
          hi = min(amax, a + span);
          if (lo > hi) {
            if (tool(x, U).gap < -1.e-13) throw runtime_error("invalid particle in tool");
            lo = hi = clamp(a, amin, amax);
          }
        }
        if (visHead[j] < 0) visActive.push_back(j);
        visLinks.push_back({lo, hi, k, visHead[j], 0});
        visHead[j] = int(visLinks.size()) - 1;
      }
    }
    bool splitAny = false;
    for (int j : visActive) {
      visList.clear();
      double l = amin, r = amax;
      for (int a = visHead[j]; a != -1; a = visLinks[a].next) {
        const auto &u = visLinks[a];
        visList.push_back(a);
        l = max(l, u.lo);
        r = min(r, u.hi);
      }
      visHead[j] = -1;
      if (l <= r) continue;
      if (clampNode(j)) throw runtime_error("visibility reached support");
      splitAny = true;
      visSplits++;
      // Agrupar por ángulos comunes. Si se prueban ambos sentidos, conservar
      // el que mantiene juntos los pares con mayor peso.
      auto cover = [&](bool reverse) {
        for (int a : visList) visLinks[a].group = -1;
        int count = 0;
        double retained = 0;
        for (;;) {
          double key = reverse ? amin : amax;
          bool any = false;
          for (int a : visList) {
            auto &u = visLinks[a];
            if (u.group >= 0) continue;
            any = true;
            key = reverse ? max(key, u.lo) : min(key, u.hi);
          }
          if (!any) break;
          double mass = 0;
          for (int a : visList) {
            auto &u = visLinks[a];
            if (u.group < 0 && u.lo <= key && key <= u.hi) {
              u.group = count;
              mass += w[u.row].w;
            }
          }
          retained += mass * mass;
          count++;
        }
        return pair<int, double>(count, retained);
      };
      auto left = cover(false);
      visSave.clear();
      for (int a : visList) visSave.push_back(visLinks[a].group);
      auto right = cover(true);
      if (left.first != right.first) throw runtime_error("nonminimal visibility partition");
      if (sweep == -1 || (sweep == 0 && left.second >= right.second))
        for (int a = 0; a < int(visList.size()); a++) visLinks[visList[a]].group = visSave[a];
      for (int a = 0; a < int(visList.size()); a++) {
        auto &u = visLinks[visList[a]];
        for (int b = 0; b < a; b++) {
          auto &v = visLinks[visList[b]];
          bool blocked = (u.lo > v.hi || v.lo > u.hi);
          if (blocked) visPairs++;
          if (u.group == v.group) {
            if (blocked) visResidual++;
            continue;
          }
          double cost = 2 * w[u.row].w * w[v.row].w / g[j].m;
          if (blocked)
            visBlocked += cost;
          else
            visCollateral += cost;
        }
      }
      int first = int(g.size());
      double oldmass = g[j].m;
      g[j] = Node{};
      g.resize(first + left.first - 1);
      for (int k = first; k < int(g.size()); k++) active.push_back(k);
      visExtra += left.first - 1;
      // Recuperar el orden de las partículas tras recorrer la lista al revés.
      for (auto it = visList.rbegin(); it != visList.rend(); ++it) {
        auto &entry = visLinks[*it];
        auto &e = w[entry.row];
        int l = entry.group == 0 ? j : first + entry.group - 1;
        e.j = l;
        int p = entry.row / 9;
        auto &q = P[p];
        double v = e.w, X = e.x, Y = e.y;
        Node &n = g[l];
        n.m += v;
        n.v.add(q.v + q.Cx * X + q.Cy * Y, v);
        n.T += q.a.T * v;
        if (blend) n.p += v * K * q.eta;
      }
      double newmass = g[j].m;
      for (int k = first; k < int(g.size()); k++) newmass += g[k].m;
      if (abs(newmass - oldmass) > 1.e-12 * oldmass) throw runtime_error("visibility mass conservation");
    }
    if (splitAny) visSteps++;
    if (visResidual) throw runtime_error("visibility residual");
  }
  // Repartir movimiento y temperatura entre los nueve nodos cercanos.
  void stencil(int p) {
    auto &q = P[p];
    double x = (q.x.x - origin) / h + base, y = q.x.y / h + 4;
    int i0 = int(floor(x - .5)), j0 = int(floor(y - .5));
    if (i0 < 0 || j0 + lower < 0 || i0 + 2 >= nx || j0 + 2 + lower >= ny)
      throw runtime_error("grid overflow");
    double a = x - (i0 + 1), b = y - (j0 + 1);
    double wx[] = {.5 * (.5 - a) * (.5 - a), .75 - a * a, .5 * (a + .5) * (a + .5)};
    double wy[] = {.5 * (.5 - b) * (.5 - b), .75 - b * b, .5 * (b + .5) * (b + .5)};
    double gx[] = {a - .5, -2 * a, a + .5}, gy[] = {b - .5, -2 * b, b + .5};
    auto *k = &w[p * 9];
    for (int j = 0; j < 3; j++)
      for (int i = 0; i < 3; i++) {
        double v = wx[i] * wy[j], X = (i - 1 - a) * h, Y = (j - 1 - b) * h;
        int l = (j0 + j + lower) * nx + i0 + i;
        *k++ = {l,
                v,
                (1 - mls) * gx[i] * wy[j] / h + mls * 4 * v * X / (h * h),
                (1 - mls) * gy[j] * wx[i] / h + mls * 4 * v * Y / (h * h),
                X,
                Y};
        Node &n = g[l];
        if (v > 0 && n.m == 0) active.push_back(l);
        n.m += v;
        n.v.add(q.v + q.Cx * X + q.Cy * Y, v);
        n.T += q.a.T * v;
        if (blend) n.p += v * K * q.eta;
      }
  }
  Vec interp(int p) const {
    Vec v;
    auto *b = &w[9 * p];
    for (int k = 0; k < 9; k++) v.add(g[b[k].j].v, b[k].w);
    return v;
  }
#include "contact.hpp"
  // Restar a cada punto la media que recibió de sus vecinos a través de la malla.
  // Se usan los mismos grupos que para el movimiento y el calor.
  void highPass(vector<double> &a) {
    for (int j : active) g[j].p = 0;
    for (int i = 0; i < int(P.size()); i++) {
      auto *b = &w[i * 9];
      for (int k = 0; k < 9; k++) g[b[k].j].p += a[i] * b[k].w;
    }
    for (int j : active) g[j].p /= g[j].m;
    for (int i = 0; i < int(P.size()); i++) {
      auto *b = &w[i * 9];
      double sm = 0;
      for (int k = 0; k < 9; k++) sm += b[k].w * g[b[k].j].p;
      a[i] -= sm;
    }
  }
  // J es el volumen actual dividido por el inicial. La corrección eta cambia
  // la presión sin mover los puntos. Aquí se contabiliza su energía adicional.
  double bulkExtra(const Pt &p) const { return K * p.eta * (p.logJ + .5 * (1 + storage) * p.eta); }
  // Relajar diferencias locales. Rechazar cambios que añadan energía o alteren la suma de eta.
  void relaxBulk(double lambda) {
    if (!(lambda > 0 && lambda * (1 + storage) <= .24)) throw runtime_error("bulk stability");
    filterIn.resize(P.size());
    for (size_t i = 0; i < P.size(); i++) filterIn[i] = P[i].logJ + (1 + storage) * P[i].eta;
    for (int r = 0; r < orderHP; r++) highPass(filterIn);
    double delta = 0, net = 0;
    for (size_t i = 0; i < P.size(); i++) {
      auto &p = P[i];
      const double change = -lambda * filterIn[i];
      delta += K * change * (p.logJ + (1 + storage) * (p.eta + .5 * change));
      p.eta += change;
      net += change;
      maxEta = max(maxEta, abs(p.eta));
      p.ptau = K * (p.logJ + p.eta);
      const double pressure = -p.ptau / p.a.J;
      pLo = min(pLo, pressure);
      pHi = max(pHi, pressure);
    }
    if (!isfinite(delta) || delta * vol > 1e-14 || abs(net) > 1e-12 * P.size())
      throw runtime_error("bulk invariant");
    volumeNet += net;
    volumeRoundoff = max(volumeRoundoff, abs(net));
    relocation -= delta * vol;
    transfers++;
  }
#include "waves.hpp"
  // Un paso de duración d. La malla sirve para calcular fuerzas, los puntos guardan la historia.
  void solve(double d) {
    scatterToGrid();
    double gridBefore = advanceGrid(d);
    applyContact(d);
    double gridAfter = gridEnergy(d);
    t += d;
    step++;
    updateParticles(d, gridBefore, gridAfter);
  }

  void scatterToGrid() {
    const double visc = gradDiv * h * sqrt(rho * (K + 4 * G / 3));
    if (instrument) {
      rateStress.resize(P.size());
      driving.resize(P.size());
    }
    for (int j : active) g[j] = Node{};
    active.clear();
    hits.clear();
    for (int i = 0; i < int(P.size()); i++) stencil(i);
    if (visibility) visPartition();
    for (int j : active) {
      auto &n = g[j];
      n.I = 1 / n.m;
      n.v = n.v * n.I;
      n.T *= n.I;
      n.p *= n.I;
    }
    for (int i = 0; i < int(P.size()); i++) {
      auto &p = P[i];
      auto &a = p.a;
      auto *b = &w[9 * i];
      double pressure = 0;
      for (int k = 0; k < 9; k++) {
        auto &e = b[k];
        auto &n = g[e.j];
        pressure += e.w * n.p;
      }
      double corr = blend ? blend * (pressure - (a.xx + a.yy + a.zz) / 3) : K * p.eta;
      if (instrument) {
        double div = 0;
        if (gradDiv)
          for (int k = 0; k < 9; k++) {
            auto &e = b[k];
            if (clampNode(e.j)) continue;
            auto v = g[e.j].v;
            div += e.gx * v.x + e.gy * v.y;
          }
        double q = rateStress[i] = visc * div;
        corr += q;
        double pr = driving[i] = -(p.ptau + q) / a.J;
        peakDrive = max(peakDrive, pr);
        minDrive = min(minDrive, pr);
        maxVisc = max(maxVisc, abs(q / a.J));
      }
      for (int k = 0; k < 9; k++) {
        auto &e = b[k];
        auto &n = g[e.j];
        n.f.x -= ((a.xx + corr) * e.gx + a.xy * e.gy);
        n.f.y -= (a.xy * e.gx + (a.yy + corr) * e.gy);
      }
      p.ph = p.a.T;
      p.contact = false;
    }
  }

  // Aplicar las fuerzas internas y anular la velocidad en la base fija.
  double advanceGrid(double d) {
    Vec baseI;
    double kg0 = 0;
    for (int j : active) {
      auto &n = g[j];
      if (n.m == 0) continue;
      n.v0 = n.v;
      kg0 += n.m * n.v.norm2();
      Vec dv = n.f * (n.I * d / (rho * S * S));
      z.dtDiss += .5 * m * n.m * dv.norm2();
      n.v = n.v + dv;
      n.star = n.v;

      if (clampNode(j)) {
        z.clamp += .5 * m * n.m * n.v.norm2();
        baseI.add(n.v, -n.m);
        n.v = {};
        n.I = 0;
      }
    }
    z.support.add(baseI, m);
    return kg0;
  }

  // La herramienta puede empujar, nunca tirar. El rozamiento limita el deslizamiento.
  void applyContact(double d) {
    for (int i = 0; i < int(P.size()); i++) {
      Pt &q = P[i];
      if (q.x.x > V * t + off + 2 * h || q.x.y < H - depth - off - 2 * h) continue;
      auto [n, gap] = tool(q.x, t * V);
      gap -= off;
      if (gap > h * .05) continue;
      double D = 0;
      auto *b = &w[9 * i];
      for (int k = 0; k < 9; k++) D += b[k].w * b[k].w * g[b[k].j].I;
      if (D <= 0) throw runtime_error("contact on clamp");
      hits.push_back({i, n, {-n.y, n.x}, gap, D});
      if (shearLimit) {
        // Prueba opcional. Cada punto representa un tramo de longitud dp sobre la cara.
        const double yield = (jc::A + jc::B * pow(q.a.alpha, jc::n)) * min(1., (Tm - q.a.T) / (Tm - Tr));
        hits.back().cap = shearLimit * yield * dp * width * d / (sqrt(3.) * m);
      }
    }
    const Vec U = {V, 0};
    int it = 0;
    double err = 0;
    // Alternar el sentido para evitar favorecer siempre al primer punto.
    for (; it < 12000; it++) {
      err = 0;
      for (int l = 0; l < int(hits.size()); l++) {
        Hit &r = hits[(it % 2) ? hits.size() - 1 - l : l];
        Vec v = interp(r.p) - U;
        double jn = max(0., r.jn - (v.dot(r.n) + r.gap / d) / r.D);
        double jt = clamp(r.jt - v.dot(r.t) / r.D, -min(r.cap, mu * jn), min(r.cap, mu * jn));
        Vec dj = r.n * (jn - r.jn) + r.t * (jt - r.jt);
        r.jn = jn;
        r.jt = jt;
        err = max(err, dj.norm2() * r.D * r.D);
        if (dj.norm2() > 0) {
          auto *b = &w[9 * r.p];
          for (int k = 0; k < 9; k++) {
            auto &n = g[b[k].j];
            n.v.add(dj, b[k].w * n.I);
          }
        }
      }
      // Comprobar todos los contactos otra vez con las velocidades finales.
      if (err < 1e-18) {
        for (auto &r : hits) {
          Vec v = interp(r.p) - U;
          double jn = max(0., r.jn - (v.dot(r.n) + r.gap / d) / r.D);
          double jt = clamp(r.jt - v.dot(r.t) / r.D, -min(r.cap, mu * jn), min(r.cap, mu * jn));
          err = max(err, ((jn - r.jn) * (jn - r.jn) + (jt - r.jt) * (jt - r.jt)) * r.D * r.D);
          if (r.jn > 0) err = max(err, pow(v.dot(r.n) + r.gap / d, 2));
        }
        if (err < 1e-18) break;
      }
    }
    if (it == 12000) {
      err = directContact(d);
      it--;
    }
    maxit = max(maxit, it + 1);
    mxerr = max(mxerr, sqrt(err));
    for (auto &r : hits)
      if (r.jn > 0) {
        if (mu * r.jn >= r.cap && abs(r.jt) >= r.cap * (1 - 1e-8)) limitCount++;
        auto &p = P[r.p];
        p.contact = true;
        Vec v = interp(r.p) - U;
        Vec I = (r.n * r.jn + r.t * r.jt) * m;
        z.tool = z.tool + I;
        z.work += I.x * V;
        double friction = -m * r.jt * v.dot(r.t);
        maxSlip = max(maxSlip, abs(v.dot(r.t)));
        z.fr += friction;
        z.frMin = min(z.frMin, friction);
        z.loss -= m * r.jn * v.dot(r.n);
        // El 90 % del calor de rozamiento se queda en la pieza.
        p.a.T += .9 * friction / (vol * rho * cp);
        excess = max(excess, abs(v.dot(r.n) + r.gap / d));
      }
  }

  // Suma de velocidades al cuadrado ponderadas por masa, antes del factor m/2.
  double gridEnergy(double d) {
    double kg1 = 0;
    for (int j : active) {
      auto &n = g[j];
      if (n.m == 0) continue;
      z.nodal += .5 * m * n.m * (n.v - n.v0).norm2();
      if (clampNode(j)) continue;
      kg1 += n.m * n.v.norm2();
      z.projection += .5 * m * n.m * (n.v - n.star).norm2();
      z.workInt -= d * vol * n.f.dot(n.v);
    }
    return kg1;
  }

  // Devolver las velocidades al metal y repartir el calor entre puntos vecinos.
  void updateParticles(double d, double kg0, double kg1) {
    double km0 = 0, km1 = 0;
    const double gamma = 4 * d * 50.7 / (rho * cp * h * h);
    if (gamma > 1) throw runtime_error("thermal dt");
    for (int i = 0; i < int(P.size()); i++) {
      auto &p = P[i];
      auto *b = &w[9 * i];
      Vec v, A, B, C, D;
      double dT = 0;
      for (int k = 0; k < 9; k++) {
        auto &e = b[k];
        auto &n = g[e.j];
        v.add(n.v, e.w);
        A.add(n.v, e.gx);
        B.add(n.v, e.gy);
        C.add(n.v, e.w * e.x);
        D.add(n.v, e.w * e.y);
        dT += gamma * (n.T - p.ph) * e.w;
      }
      if (gradDiv) dampWork += d * vol * rateStress[i] * (A.x + B.y);
      km0 += p.v.norm2() + .25 * h * h * (p.Cx.norm2() + p.Cy.norm2());
      p.v = v;
      p.Cx = C * (4 / (h * h));
      p.Cy = D * (4 / (h * h));
      p.x.add(v, d);
      p.a.T += dT;
      km1 += p.v.norm2() + .25 * h * h * (p.Cx.norm2() + p.Cy.norm2());
      minTemp = min(minTemp, p.a.T);
      // El giro y el estiramiento local se calculan con la velocidad de los vecinos.
      double a = .5 * d * A.x, b0 = .5 * d * B.x, c = .5 * d * A.y, d0 = .5 * d * B.y;
      double det = (1 - a) * (1 - d0) - b0 * c;
      double prev = p.logJ;
      p.a.step(2 * (1 - d0) / det - 1, 2 * b0 / det, 2 * c / det, 2 * (1 - a) / det - 1, d);
      p.logJ = log(p.a.J);
      if (blend) {
        const double dl = p.logJ - prev;
        for (int k = 0; k < 9; k++) g[b[k].j].heat += b[k].w * dl;
      } else {
        p.ptau = K * (p.logJ + p.eta);
        double raw = -K * p.logJ / p.a.J;
        rawLo = min(rawLo, raw);
        rawHi = max(rawHi, raw);
        double pr = -p.ptau / p.a.J;
        pLo = min(pLo, pr);
        pHi = max(pHi, pr);
      }
      if (p.x.x <= t * V + off + h && p.x.y >= H - depth - off - h)
        minGap = min(minGap, tool(p.x, t * V).gap - off);
      if (minGap < -1e-12 || !isfinite(v.norm2()))
        throw runtime_error("invalid updated contact or velocity");
      peak = max(peak, v.norm2());
    }
    // Modo de prueba anterior. Repartir el cambio de volumen entre vecinos.
    if (blend) {
      for (int j : active) {
        auto &n = g[j];
        n.heat /= n.m;
        n.p = 0;
      }
      for (int i = 0; i < int(P.size()); i++) {
        auto &p = P[i];
        auto *b = &w[9 * i];
        double inc = 0;
        for (int k = 0; k < 9; k++) inc += b[k].w * g[b[k].j].heat;
        p.eta += inc;
        p.a.ee += .5 * K * blend * (p.eta * p.eta - p.logJ * p.logJ);
        for (int k = 0; k < 9; k++) g[b[k].j].p += b[k].w * p.eta;
      }
      for (int j : active) g[j].p /= g[j].m;
      for (int i = 0; i < int(P.size()); i++) {
        auto &p = P[i];
        auto *b = &w[9 * i];
        double smooth = 0;
        for (int k = 0; k < 9; k++) smooth += b[k].w * g[b[k].j].p;
        p.ptau = K * ((1 - blend) * p.logJ + blend * smooth);
        double pr = -p.ptau / p.a.J;
        pLo = min(pLo, pr);
        pHi = max(pHi, pr);
      }
    }
    // En los casos W, D y L se acumula el tiempo entre correcciones de presión.
    if (mobility > 0) {
      const double rate = mobility * V / h;
      int stride = max(1, min(16, int(.2 / ((1 + storage) * rate * d))));
      accumulated += rate * d;
      if (step % stride == 0 || accumulated >= .18 / (1 + storage)) {
        relaxBulk(accumulated);
        accumulated = 0;
      }
    }
    z.p2g += .5 * m * (km0 - kg0);
    z.g2p += .5 * m * (kg1 - km1);
  }
  // El CSV permite revisar la pieza. El binario guarda el estado para continuar.
  void dump(int frame) {
    cout << "VIS frame " << frame << " steps " << visSteps << " splits " << visSplits << " extra "
         << visExtra << " pairs " << visPairs << " residual " << visResidual << " blocked " << visBlocked
         << " collateral " << visCollateral << endl;
    char name[80];
    snprintf(name, sizeof(name), "s%04d.csv", frame);
    ofstream file(name);
    file << setprecision(12) << "X,Y,x,y,vx,vy,alpha,T,p,q,J,contact,p_local,eta\n";
    for (auto &p : P) {
      auto &a = p.a;
      file << p.X.x / um << ',' << p.X.y / um << ',' << p.x.x / um << ',' << p.x.y / um << ',' << p.v.x
           << ',' << p.v.y << ',' << a.alpha << ',' << a.T << ',' << -p.ptau / (1e6 * a.J) << ','
           << a.q / (1e6 * a.J) << ',' << a.J << ',' << p.contact << ',' << -K * p.logJ / (1e6 * a.J)
           << ',' << p.eta << '\n';
    }
    file.close();
    if (!file) throw runtime_error("snapshot");
    if ((frame > 0 && frame % 10 == 0) || frame == 8) {
      char path[80];
      snprintf(path, sizeof(path), "state%04d.bin", frame);
      ofstream out(path, ios::binary);
      auto write = [&](auto &v) { out.write(reinterpret_cast<const char *>(&v), sizeof(v)); };
      const unsigned long long magic = 0x4348495056563033ULL, sz = P.size();
      write(magic);
      write(sz);
      write(t);
      write(step);
      write(z);
      write(minTemp);
      write(pLo);
      write(pHi);
      write(maxEta);
      write(rawLo);
      write(rawHi);
      write(accumulated);
      write(relocation);
      write(volumeNet);
      write(volumeRoundoff);
      write(transfers);
      write(visPairs);
      write(visResidual);
      write(visSplits);
      write(visExtra);
      write(visSteps);
      write(visBlocked);
      write(visCollateral);
      out.write(reinterpret_cast<const char *>(P.data()), sizeof(Pt) * P.size());
      out.close();
      if (!out) throw runtime_error("state write");
    }
    cout << "DIRECT_COUNT " << directCount << endl;
    hist.flush();
    if (!hist) throw runtime_error("history");
    frames << frame << ',' << t << ',' << t * V / um << endl;
  }
#include "restart.hpp"
  // Ajustar el último paso de cada intervalo para guardar las posiciones pedidas.
  void run(double target, int frame = 0, const string &src = "") {
    if (frame) resume(src, frame);
    Vec last = z.tool;
    double then = t;
    int lastHit = step, activeSteps = 0;
    dump(frame);
    if (instrument) recordFrame(frame);
    if (frame) checkSnapshot(src, frame);
    double finish = target * um / V;
    while (t < finish) {
      double next = min(finish, (frame + 1) * dxout / V);
      double span = next - t;
      if (span <= 1e-16) {
        t = finish;
        break;
      }
      int ns = int(ceil(span / dt));
      double d = span / ns;
      int baseFrame = frame / 10 * 10;
      bool trace =
          instrument && frame >= 30 && frame < baseFrame + 3 && frame + 1 <= target * um / dxout + 1e-8;
      if (trace && frame == baseFrame) sample(true);
      for (int s = 0; s < ns; s++) {
        solve(d);
        for (const auto &hit : hits)
          if (hit.jn > 0) {
            lastHit = step;
            activeSteps++;
            break;
          }
        if (s + 1 == ns) t = next;
        if (trace && (s + 1) * 500.0 / ns >= samples - (frame - baseFrame) * 500 - .5 * 500.0 / ns)
          sample(false);
        if ((s + 1) % 100 == 0 || s + 1 == ns || step == 1) {
          Vec mom;
          double ke = 0, ee = 0, wp = 0, heat = 0, mt = 0, ma = 0, mn = 1e20, mx = -1e20, j0 = 1e10,
                 j1 = 0;
          int nc = 0;
          for (auto &p : P) {
            Mat &a = p.a;
            mom.add(p.v, m);
            ke += .5 * m * (p.v.norm2() + h * h / 4 * (p.Cx.norm2() + p.Cy.norm2()));
            ee += vol * (a.ee + (blend ? 0 : bulkExtra(p)));
            wp += vol * a.wp;
            heat += vol * rho * cp * (a.T - Tr);
            double pr = -p.ptau / a.J;
            mx = max(pr, mx);
            mn = min(pr, mn);
            ma = max(ma, a.alpha);
            mt = max(mt, a.T);
            j0 = min(j0, a.J);
            j1 = max(j1, a.J);
            nc += p.contact;
          }
          // El calor ya incluye parte del trabajo plástico. Solo sumar la parte restante.
          double defect = ke + ee + wp * (1 - ::beta) + heat + .1 * z.fr - z.work;
          double dpres = sqrt((mom - z.tool - z.support).norm2());
          auto force = (z.tool - last) * (1 / (t - then));
          last = z.tool;
          then = t;
          hist << step << ',' << t << ',' << t * V / um << ',' << d << ',' << force.x << ',' << force.y
               << ',' << z.work << ',' << ke << ',' << ee << ',' << wp << ',' << heat << ',' << z.fr
               << ',' << defect << ',' << dpres << ',' << minGap / um << ',' << maxit << ','
               << max(mxerr, excess) << ',' << mt << ',' << ma << ',' << mn / 1e6 << ',' << mx / 1e6
               << ',' << j0 << ',' << j1 << ',' << nc << ',' << maxSlip << ',' << z.loss << ','
               << sqrt(peak) << ',' << z.p2g << ',' << z.g2p << ',' << z.projection << ',' << z.clamp
               << ',' << z.workInt << ',' << z.dtDiss << ',' << ee + wp - z.workInt << ',' << z.frMin
               << ',' << minTemp << ',' << z.nodal << ','
               << defect - (ee + wp - z.workInt - z.p2g - z.g2p - z.loss - z.nodal) << ',' << pLo / 1e6
               << ',' << pHi / 1e6 << ',' << relocation << ',' << volumeNet << ',' << volumeRoundoff
               << ',' << transfers << ',' << maxEta << ',' << rawLo * 1e-6 << ',' << rawHi * 1e-6 << "\n";
          if (s + 1 == ns)
            cout << step << " u " << t * V / um << " T " << mt << " alpha " << ma << " J " << j0 << " Fx "
                 << force.x << " err " << defect / z.work << " gap " << minGap / um << " vErr "
                 << max(mxerr, excess) << endl;
          maxSlip = 0;
          maxit = 0;
          peak = 0;
          mxerr = 0;
          excess = 0;
          minGap = 1;
        }
      }
      if (trace && samples != 1 + (frame + 1 - baseFrame) * 500) throw runtime_error("trace count");
      cout << "CONTACT frame " << frame + 1 << " activeSteps " << activeSteps << " total " << ns
           << " freeTail " << step - lastHit << endl;
      activeSteps = 0;
      dump(++frame);
      if (instrument) recordFrame(frame);
    }
  }
};
#ifndef CHIP_TEST
// El orden de los argumentos se explica en casos/README.md.
int main(int argc, char **argv) {
#ifdef CK45_T9
  if (argc != 25 || stoi(argv[20]) != 0) return 2;
#endif
  if (argc != 25 && argc != 22 && argc != 19 && argc != 16) return 2;
  int start = 0;
  string src;
  if (argc == 25) {
    instrument = true;
    gradDiv = stod(argv[22]);
    sweep = stoi(argv[23]);
    shearLimit = stod(argv[24]);
    if (!(gradDiv >= 0 && gradDiv * stod(argv[5]) <= .15 && sweep >= -1 && sweep <= 1 &&
          shearLimit >= 0 && stod(argv[3]) == 1 && stod(argv[7]) == 0 && stod(argv[9]) == 10 &&
          stoi(argv[15]) == 1))
      return 2;
  }
  if (argc >= 22) {
    L = stod(argv[19]) * um;
    start = stoi(argv[20]);
    src = argv[21];
    if (!(L > 0 && L <= .01 && start >= 0 && start * stod(argv[9]) < stod(argv[10]))) return 2;
    if (start) {
      if (instrument && start % 10) return 2;
      ifstream in(src + "/inputs");
      for (int i = 1; i <= 18; i++) {
        double v = 0;
        if (!(in >> v) || (i != 10 && v != stod(argv[i])))
          throw runtime_error("incompatible restart inputs");
      }
    }
  }
  if (argc >= 19) {
    storage = stod(argv[18]);
    if (!(storage >= 0 && isfinite(storage))) return 2;
    mobility = stod(argv[16]);
    orderHP = stoi(argv[17]);
    if (!(mobility >= 0 && isfinite(mobility) && orderHP >= 1 && orderHP <= 6 && atof(argv[7]) == 0))
      return 2;
  }
  V = atof(argv[11]) / 60.;
  rad = atof(argv[12]) * um;
  rakeDeg = atof(argv[13]);
  mls = atof(argv[14]);
  visibility = atoi(argv[15]);
  if (!(V > 0 && rad > 0 && mls >= 0 && mls <= 1 && rakeDeg >= 0 && rakeDeg < 45)) return 2;
  try {
    Sim sim(atof(argv[1]), atof(argv[2]), atof(argv[3]), atof(argv[4]), atof(argv[5]), atof(argv[6]),
            atof(argv[7]), atof(argv[8]), atof(argv[9]));
    sim.run(atof(argv[10]), start, src);
  } catch (exception &e) {
    cerr << e.what() << endl;
    return 1;
  }
}
#endif
