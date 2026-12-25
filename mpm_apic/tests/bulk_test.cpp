// Verificar que la corrección de presión conserve la media y no añada energía.
// Independent dense construction and constitutive work checks on small clouds.
#define CHIP_TEST
#include "chip.cpp"
#include <cassert>
#include <numeric>
static double energy(double l, double e) {
  return .5 * K * ((l + e) * (l + e) + storage * e * e);
}
static double dotv(const vector<double> &x, const vector<double> &y) {
  return inner_product(x.begin(), x.end(), y.begin(), 0.);
}
static double norm(const vector<double> &x) {
  return sqrt(dotv(x, x));
}
int main() {
  double worst = 0, uniform = 0, balance = 0, deriv = 0, adj = 0;
  int configs = 0;
  for (bool mask : {false, true})
    for (int order : {1, 2, 4})
      for (double H : {.5, 1., 2.}) {
        Sim s(25, 2, 1, .35, .32, .5, 0, .23, 10);
        s.P.clear();
        s.t = 350 * um / V;
        orderHP = order;
        storage = H;
        Vec center = {s.t * V - rad, 500 * um + rad};
        for (int k = 0; k < 15; k++)
          for (double fac : {1.25, 1.8, 2.5}) {
            double theta = (-95 + 7. * k) * M_PI / 180;
            Pt p;
            p.x = center + Vec{cos(theta), sin(theta)} * (fac * rad);
            s.P.push_back(p);
          }
        int N = s.P.size();
        for (int i = 0; i < N; i++) s.stencil(i);
        if (mask) {
          s.visPartition();
          assert(s.visExtra > 0 && !s.visResidual);
        }
        vector<vector<double>> A(N, vector<double>(N));
        for (int i = 0; i < N; i++)
          for (int j = 0; j < N; j++) {
            A[i][j] = double(i == j);
            for (int k = 9 * i; k < 9 * i + 9; k++)
              for (int l = 9 * j; l < 9 * j + 9; l++) {
                auto &a = s.w[k], &b = s.w[l];
                if (a.j == b.j && a.w > 0 && b.w > 0) A[i][j] -= a.w * b.w / s.g[a.j].m;
              }
          }
        vector<double> x(N), y(N), constant(N, 1);
        double initial = 0;
        for (int i = 0; i < N; i++) {
          auto &p = s.P[i];
          p.logJ = .025 * sin(i * .83);
          p.a.J = exp(p.logJ);
          p.eta = .003 * cos(i * .4);
          x[i] = p.logJ + (1 + H) * p.eta;
          y[i] = sin(i * 1.2);
          initial += s.vol * energy(p.logJ, p.eta);
          double h = 1e-6;
          double stress = (energy(p.logJ + h, p.eta) - energy(p.logJ - h, p.eta)) / (2 * h);
          deriv = max(deriv, abs(stress - K * (p.logJ + p.eta)) / K);
        }
        auto ex = x, fx = x, fy = y;
        s.highPass(constant);
        uniform = max(uniform, norm(constant));
        for (int k = 0; k < order; k++) {
          auto old = ex;
          for (int i = 0; i < N; i++) ex[i] = dotv(A[i], old);
          s.highPass(fx);
          s.highPass(fy);
        }
        adj = max(adj, abs(dotv(fx, y) - dotv(x, fy)));
        assert(dotv(x, fx) >= 0 && norm(fx) <= norm(x) + 1e-14);
        double h = .2 / (1 + H);
        s.relaxBulk(h);
        for (int i = 0; i < N; i++) {
          auto &p = s.P[i];
          worst = max(worst, abs(p.eta - (.003 * cos(i * .4) - h * ex[i])));
          assert(p.a.J == exp(.025 * sin(i * .83)));
        }
        for (int k = 0; k < 200; k++) {
          double prev = s.relocation;
          s.relaxBulk(h);
          assert(s.relocation >= prev - 1e-18);
        }
        double final = 0;
        for (auto &p : s.P) final += s.vol * energy(p.logJ, p.eta);
        balance = max(balance, abs(final + s.relocation - initial) / initial);
        assert(abs(s.volumeNet) < 1e-12);
        configs++;
      }
  cout << "BULK " << configs << " dense " << worst << " constant " << uniform << " energy " << balance
       << " derivative/K " << deriv << " symmetry " << adj << endl;
  assert(worst < 1e-14 && uniform < 1e-13 && balance < 1e-12 && deriv < 1e-11 && adj < 1e-13);
}
