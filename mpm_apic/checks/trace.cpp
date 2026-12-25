// Repetir el cálculo en una carpeta nueva con la versión que guardó los puntos.
#define CHIP_TEST
#include "chip.cpp"
#include <sstream>
string filename(string dir, string prefix, int frame, string ext) {
  char num[32];
  snprintf(num, sizeof(num), "%04d", frame);
  return dir + "/" + prefix + num + ext;
}
int main(int argc, char **argv) {
  if (argc != 4) return 2;
  const string src = argv[1];
  int frame = stoi(argv[2]), end = stoi(argv[3]);
  ifstream input(src + "/inputs");
  double a[15];
  for (double &v : a) input >> v;
  if (!input || frame < 1 || end <= frame || end * a[8] > a[9] || a[6] != 0) return 2;
  V = a[10] / 60;
  rad = a[11] * um;
  rakeDeg = a[12];
  mls = a[13];
  visibility = a[14];
#ifndef HISTORIC
  double relax = 0;
  int exponent = 0;
  double modulus = 0;
  if (input >> relax) {
    if (!(input >> exponent >> modulus)) return 2;
    mobility = relax;
    orderHP = exponent;
    storage = modulus;
  }
#endif
  Sim s(a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8]);
  ifstream f(filename(src, "state", frame, ".bin"), ios::binary);
  auto get = [&](auto &v) { f.read(reinterpret_cast<char *>(&v), sizeof(v)); };
  unsigned long long magic = 0, sz = 0;
  get(magic);
  get(sz);
#ifdef HISTORIC
  if (magic != 0x4348495056563031ULL || sz != s.P.size()) throw runtime_error("wrong state");
#else
  if (magic != 0x4348495056563033ULL || sz != s.P.size()) throw runtime_error("wrong state");
#endif
  get(s.t);
  get(s.step);
  get(s.z);
  get(s.minTemp);
  get(s.pLo);
  get(s.pHi);
#ifndef HISTORIC
  get(s.maxEta);
  get(s.rawLo);
  get(s.rawHi);
  get(s.accumulated);
  get(s.relocation);
  get(s.volumeNet);
  get(s.volumeRoundoff);
  get(s.transfers);
#endif
  get(s.visPairs);
  get(s.visResidual);
  get(s.visSplits);
  get(s.visExtra);
  get(s.visSteps);
  get(s.visBlocked);
  get(s.visCollateral);
  f.read(reinterpret_cast<char *>(s.P.data()), sizeof(Pt) * s.P.size());
  if (!f || f.peek() != EOF || abs(s.t - frame * s.dxout / V) > 1e-15)
    throw runtime_error("state restore");
  auto check = [&]() {
    s.dump(frame);
    ifstream one(filename(src, "s", frame, ".csv"), ios::binary),
        two(filename(".", "s", frame, ".csv"), ios::binary);
    if (!one || !two ||
        string(istreambuf_iterator<char>(one), {}) != string(istreambuf_iterator<char>(two), {}))
      throw runtime_error("replay mismatch");
    cout << "match " << frame << endl;
  };
  check();
  double peak = -1e100, tPeak = 0;
  int st = 0;
  vector<Pt> snap;
  // Seguir cada punto y acumular los cambios de presión cerca del filo.
  ofstream tr("trace.csv");
  tr << setprecision(15) << "u_center,lag_um,count,sum_p2,sum_detail2,max_abs_detail,max_p,min_p\n";
  struct Sample {
    double u;
    vector<double> p;
    vector<char> box;
  };
  vector<Sample> ring(101);
  for (auto &v : ring) {
    v.p.resize(s.P.size());
    v.box.resize(s.P.size());
  }
  const int firstFrame = frame;
  int seq = 0;
  auto sample = [&]() {
    auto &cur = ring[seq % 101];
    cur.u = s.t * V / um;
    for (size_t i = 0; i < s.P.size(); i++) {
      auto &p = s.P[i];
      cur.p[i] = -p.ptau / p.a.J * 1.e-9;
      cur.box[i] = abs(p.x.x / um - cur.u) < 150 && abs(p.x.y / um - 550) < 100;
    }
    for (int lag : {5, 50})
      if (seq >= 2 * lag) {
        auto &prev = ring[(seq - 2 * lag) % 101], &mid = ring[(seq - lag) % 101];
        double sq = 0, err = 0, maxd = 0, hi = -1e12, lo = 1e12;
        int count = 0;
        for (size_t i = 0; i < s.P.size(); i++)
          if (mid.box[i]) {
            double f = mid.p[i], d = f - .5 * (cur.p[i] + prev.p[i]);
            sq += f * f;
            err += d * d;
            maxd = max(maxd, abs(d));
            hi = max(hi, f);
            lo = min(lo, f);
            count++;
          }
        tr << mid.u << ',' << lag * .02 << ',' << count << ',' << sq << ',' << err << ',' << maxd << ','
           << hi << ',' << lo << '\n';
      }
    seq++;
  };
  if (abs(s.dxout / um - 10) > 1.e-8) throw runtime_error("requires 10 um frames");
  sample();
  while (frame < end) {
    double next = (frame + 1) * s.dxout / V, span = next - s.t;
    int n = int(ceil(span / s.dt));
    double d = span / n;
    for (int k = 0; k < n; k++) {
      s.solve(d);
      if (k + 1 == n) s.t = next;
      if ((k + 1) * 500.0 / n >= seq - (frame - firstFrame) * 500 - .5 * 500.0 / n) sample();
      double pr = -1e100;
      for (auto &p : s.P) pr = max(pr, -p.ptau / p.a.J);
      if (pr > peak) {
        peak = pr;
        tPeak = s.t;
        snap = s.P;
        st = s.step;
      }
    }
    ++frame;
    check();
  }
  if (seq != 1 + (end - firstFrame) * 500) throw runtime_error("trace count");
  ofstream p("peak.csv");
  p << setprecision(15) << "X,Y,x,y,vx,vy,p,q,J,T,alpha,contact,gap,u,step\n";
  for (auto &q : snap) {
    p << q.X.x / um << ',' << q.X.y / um << ',' << q.x.x / um << ',' << q.x.y / um << ',' << q.v.x << ','
      << q.v.y << ',' << -q.ptau / q.a.J / 1e6 << ',' << q.a.q / q.a.J / 1e6 << ',' << q.a.J << ','
      << q.a.T << ',' << q.a.alpha << ',' << q.contact << ',' << (tool(q.x, tPeak * V).gap - s.off) / um
      << ',' << tPeak * V / um << ',' << st << '\n';
  }
  cout << "Peak " << peak / 1e6 << " MPa at " << tPeak * V / um << " um" << endl;
}
