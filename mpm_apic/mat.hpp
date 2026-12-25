#pragma once
#include <cmath>
#include <algorithm>
#include <stdexcept>
// Acero en deformación plana. Aunque el ancho sea fijo, hay tensión en esa dirección.
// rho es la densidad, cp el calor específico, G la rigidez al corte y K a la compresión.
constexpr double rho = 7870., cp = 486., G = 205e9 / (2 * 1.29), K = 205e9 / (3 * .42), Tr = 293.15,
                 Tm = 1733., beta = .9;
// La opción T9 usa el ajuste lento de Klippel (tabla 9). La temperatura de fusión
// y la pérdida de resistencia con el calor siguen siendo aproximaciones.
namespace jc {
#ifdef CK45_T9
constexpr double A = 392e6, B = 735e6, n = .304, C = .01, ref = .002;
#else
constexpr double A = 553.1e6, B = 600.8e6, n = .234, C = .0134, ref = 1.;
#endif
} // namespace jc
struct Mat {
  double bxx = 1, byy = 1, bxy = 0, bzz = 1, J = 1, T = Tr, alpha = 0, wp = 0, xx = 0, yy = 0, xy = 0,
         zz = 0, q = 0, ee = 0;
  // Primero suponemos que toda la deformación se recupera al descargar el acero.
  void step(double a, double b, double c, double d, double dt) {
    const double f = a * bxx + b * bxy, g = a * bxy + b * byy, l = c * bxx + d * bxy,
                 m = c * bxy + d * byy;
    double X = a * f + b * g, Y = c * l + d * m, R = c * f + d * g;
    // El área cambia con la deformación y el ancho permanece fijo.
    J *= a * d - b * c;
    if (!(J > .2 && J < 5 && T < Tm && T > 0)) throw std::runtime_error("solid / volume limit");
    const double L = std::log(J), Z = .5 * std::log(bzz), mean = .5 * (L - Z), D = .5 * (X - Y),
                 e = .5 * (X + Y);
    double r = std::sqrt(D * D + R * R);
    double s = r < 1e-6 * e ? .5 / e * (1 + r * r / (3 * e * e)) : .25 / r * std::log((e + r) / (e - r));
    const double ex = mean - L / 3 + s * D, ey = mean - L / 3 - s * D, ez = Z - L / 3, exy = s * R;
    xx = 2 * G * ex;
    yy = 2 * G * ey;
    zz = 2 * G * ez;
    xy = 2 * G * exy;
    q = std::sqrt(1.5 * (xx * xx + yy * yy + zz * zz + 2 * xy * xy));
    // Si el esfuerzo supera la resistencia, buscar la deformación permanente u.
    if (q > J * jc::A * std::min(1., (Tm - T) / (Tm - Tr))) {
      // Al deformarse, el acero se endurece. El calor reduce su resistencia.
      auto fun = [&](double u, double &deriv) {
        double w = alpha + u, sq = q - 3 * G * u;
        double h = jc::B * std::pow(w, jc::n), hard = jc::A + h;
        double rate = u > dt * jc::ref ? 1 + jc::C * std::log(u / (dt * jc::ref)) : 1.;
        double tf = (Tm - T - beta * sq * u / (rho * cp)) / (Tm - Tr);
        bool warm = tf < 1;
        tf = std::min(tf, 1.);
        double dr = u > dt * jc::ref ? jc::C / u : 0, dh = w > 0 ? jc::n * h / w : 0;
        deriv =
            3 * G + J * ((dh * rate + hard * dr) * tf -
                         double(warm) * hard * rate * beta * (sq - 3 * G * u) / (rho * cp * (Tm - Tr)));
        return sq - J * hard * rate * tf;
      };
      double der, res = fun(0, der);
      if (res > 0) {
        double lo = 0, hi = q / (3 * G), u = res / der;
        if (!(u > lo && u < hi)) u = .5 * hi;
        {
          double hmax = (jc::A + jc::B * std::pow(alpha + hi, jc::n)) *
                        (1 + jc::C * std::log(std::max(1., hi / (dt * jc::ref))));
          if (J * hmax * beta * q >= 3 * G * rho * cp * (Tm - Tr)) throw std::runtime_error("uniqueness");
        }
        for (int k = 0;; k++) {
          res = fun(u, der);
          if (std::abs(res) <= 6e-14 * q) break;
          if (k > 240) throw std::runtime_error("JC solve failed");
          if (res > 0)
            lo = u;
          else
            hi = u;
          double next = u + res / der;
          u = (lo < next && next < hi && k < 16) ? next : .5 * (lo + hi);
        }
        // Guardar el trabajo plástico y convertir la fracción beta en calor.
        double sq = q - 3 * G * u, v = sq / q;
        xx *= v;
        yy *= v;
        zz *= v;
        xy *= v;
        q = sq;
        alpha += u;
        wp += q * u;
        T += beta * q * u / (rho * cp);
        if (!(T < Tm)) throw std::runtime_error("melt");
        double t = (xx - yy) / (2 * G), z = xy / G, h = std::sqrt(t * t + z * z);
        double amp = std::exp(2 * L / 3 + (xx + yy) / (2 * G)), ch = std::cosh(h),
               sh = h < 1e-6 ? 1 + h * h / 6 : std::sinh(h) / h;
        X = amp * (ch + t * sh);
        Y = amp * (ch - t * sh);
        R = amp * z * sh;
        bzz = std::exp(2 * L / 3 + zz / G);
      }
    }
    bxx = X;
    byy = Y;
    bxy = R;
    ee = .5 * K * L * L + q * q / (6 * G);
    // La compresión aporta la misma tensión en las tres direcciones.
    xx += K * L;
    yy += K * L;
    zz += K * L;
    if (!std::isfinite(ee)) throw std::runtime_error("elastic failure");
  }
};
