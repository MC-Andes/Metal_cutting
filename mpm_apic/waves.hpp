// Seguir el mismo punto antes y después del instante central. La diferencia con la
// media de esos dos valores mide la oscilación local de presión en GPa.
struct Record {
  double u;
  vector<double> p, force;
  vector<unsigned char> box;
};
vector<Record> ring;
ofstream detail, extra;
vector<double> rateStress, driving;
int samples = 0;
double dampWork = 0, maxVisc = 0, peakDrive = -1e99, minDrive = 1e99;
unsigned long long limitCount = 0;
void sample(bool first) {
  if (first) samples = 0;
  if (ring.empty()) {
    ring.resize(101);
    for (auto &r : ring) {
      r.p.resize(P.size());
      r.force.resize(P.size());
      r.box.resize(P.size());
    }
    detail.open("trace.csv");
    detail
        << setprecision(16)
        << "u_center,lag_um,count,sum_p2,sum_detail2,max_abs_detail,hi,lo,sum_drive2,max_drive_detail\n";
  }
  auto &c = ring[samples % 101];
  c.u = t * V / um;
  for (size_t i = 0; i < P.size(); i++) {
    auto &p = P[i];
    c.p[i] = -p.ptau / p.a.J * 1e-9;
    c.force[i] = driving.empty() ? c.p[i] : driving[i] * 1e-9;
    c.box[i] = abs(p.x.x / um - c.u) < 150 && abs(p.x.y / um - 550) < 100;
  }
  for (int lag : {5, 50})
    if (samples >= 2 * lag) {
      auto &a = ring[(samples - 2 * lag) % 101], &b = ring[(samples - lag) % 101];
      double norm = 0, sq = 0, mx = 0, hi = -1e12, lo = 1e12, drive2 = 0, md = 0;
      int count = 0;
      for (size_t i = 0; i < P.size(); i++)
        if (b.box[i]) {
          double f = b.p[i], q = f - .5 * (a.p[i] + c.p[i]);
          double e = b.force[i] - .5 * (a.force[i] + c.force[i]);
          drive2 += e * e;
          md = max(md, abs(e));
          norm += f * f;
          sq += q * q;
          mx = max(mx, abs(q));
          hi = max(hi, f);
          lo = min(lo, f);
          count++;
        }
      detail << b.u << ',' << lag * .02 << ',' << count << ',' << norm << ',' << sq << ',' << mx << ','
             << hi << ',' << lo << ',' << drive2 << ',' << md << '\n';
    }
  samples++;
}
void recordFrame(int frame) {
  if (!extra.is_open()) {
    extra.open("waves.csv");
    extra
        << setprecision(15)
        << "frame,u,grad_div_work_J,max_added_MPa,force_min_MPa,force_max_MPa,limited,vol_loss_J,work_J,impulse_x,impulse_y\n";
  }
  extra << frame << ',' << t * V / um << ',' << dampWork << ',' << maxVisc * 1e-6 << ','
        << (driving.empty() ? 0 : minDrive * 1e-6) << ',' << (driving.empty() ? 0 : peakDrive * 1e-6)
        << ',' << limitCount << ',' << relocation << ',' << z.work << ',' << z.tool.x << ',' << z.tool.y
        << endl;
  if (detail.is_open()) detail.flush();
  if (!extra || (detail.is_open() && !detail)) throw runtime_error("trace output");
}
