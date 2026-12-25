// Si el método habitual se estanca, probar combinaciones de contacto.
// 0 libre, 1 adherido, ±2 deslizamiento, ±3 límite de corte. El signo da el sentido.
unsigned long long directCount = 0;
double directContact(double d) {
  const Vec U{V, 0};
  int N = int(hits.size()), M = 2 * N;
  vector<int> seed(N);
  for (int i = 0; i < N; i++) {
    auto &r = hits[i];
    int slip = mu * r.jn >= r.cap ? 3 : 2;
    seed[i] = r.jn <= 0 ? 0 : (abs(r.jt) >= min(r.cap, mu * r.jn) ? (r.jt < 0 ? -slip : slip) : 1);
  }
  // Recuperar la velocidad previa al contacto sin mover el apoyo.
  auto reset = [&]() {
    for (auto &r : hits)
      for (int k = 0; k < 9; k++) {
        auto &n = g[w[r.p * 9 + k].j];
        if (n.I > 0) n.v = n.star;
      }
  };
  reset();
  using Real = long double;
  vector<Real> vel(M);
  vector<vector<Real>> A(M, vector<Real>(M));
  for (int i = 0; i < N; i++) {
    auto &r = hits[i];
    Vec v = interp(r.p) - U;
    vel[2 * i] = v.dot(r.n) + r.gap / d;
    vel[2 * i + 1] = v.dot(r.t);
    for (int j = 0; j < N; j++) {
      auto &b = hits[j];
      Real D = 0;
      for (int k = 0; k < 9; k++)
        for (int l = 0; l < 9; l++) {
          auto &x = w[9 * r.p + k], &y = w[9 * b.p + l];
          if (x.j == y.j) D += Real(x.w) * y.w * g[x.j].I;
        }
      A[2 * i][2 * j] = D * r.n.dot(b.n);
      A[2 * i][2 * j + 1] = D * r.n.dot(b.t);
      A[2 * i + 1][2 * j] = D * r.t.dot(b.n);
      A[2 * i + 1][2 * j + 1] = D * r.t.dot(b.t);
    }
  }
  vector<vector<int>> queue{seed};
  if (shearLimit > 0) {
    // Probar otra estimación inicial. Cada candidato debe cumplir las mismas condiciones.
    vector<int> pred(N);
    for (int i = 0; i < N; i++) {
      auto &r = hits[i];
      double jn = max(0., -double(vel[2 * i]) / r.D);
      double jt = -double(vel[2 * i + 1]) / r.D;
      int slip = mu * jn >= r.cap ? 3 : 2;
      pred[i] = !jn ? 0 : abs(jt) > min(r.cap, mu * jn) ? (jt < 0 ? -slip : slip) : 1;
    }
    if (pred != seed) queue.push_back(pred);
  }
  auto enqueue = [&](const vector<int> &state, int i, int next) {
    vector<int> v = state;
    v[i] = next;
    if (queue.size() < (shearLimit > 0 ? 8192u : 2048u) &&
        find(queue.begin(), queue.end(), v) == queue.end())
      queue.push_back(v);
  };
  for (size_t trial = 0; trial < queue.size(); trial++) {
    const auto state = queue[trial];
    vector<vector<Real>> B(M, vector<Real>(M + 1));
    for (int i = 0; i < N; i++) {
      int st = state[i];
      for (int k = 2 * i; k <= 2 * i + 1; k++) {
        if (st == 0) {
          B[k][k] = 1;
          continue;
        }
        if (k % 2 && abs(st) == 3) {
          B[k][k] = 1;
          B[k][M] = st > 0 ? hits[i].cap : -hits[i].cap;
          continue;
        }
        if (k % 2 && abs(st) == 2) {
          B[k][k] = 1;
          B[k][k - 1] = -mu * st / 2;
          continue;
        }
        copy(A[k].begin(), A[k].end(), B[k].begin());
        B[k][M] = -vel[k];
      }
    }
    bool singular = false;
    for (int i = 0; i < M; i++) {
      int l = i;
      for (int j = i + 1; j < M; j++)
        if (abs(B[j][i]) > abs(B[l][i])) l = j;
      if (abs(B[l][i]) < 1e-20L) {
        singular = true;
        break;
      }
      swap(B[l], B[i]);
      for (int j = i + 1; j < M; j++) {
        Real f = B[j][i] / B[i][i];
        for (int k = i + 1; k <= M; k++) B[j][k] -= f * B[i][k];
      }
    }
    if (singular) {
      for (int i = 0; i < N; i++)
        if (state[i]) enqueue(state, i, 0);
      continue;
    }
    vector<Real> sol(M);
    for (int i = M - 1; i >= 0; i--) {
      Real b = B[i][M];
      for (int j = i + 1; j < M; j++) b -= B[i][j] * sol[j];
      sol[i] = b / B[i][i];
    }
    reset();
    for (int i = 0; i < N; i++) {
      auto &r = hits[i];
      r.jn = state[i] ? double(sol[2 * i]) : 0;
      r.jt = !state[i]
                 ? 0
                 : (state[i] == 1 ? double(sol[2 * i + 1])
                                  : (state[i] > 0 ? 1. : -1.) * (abs(state[i]) == 3 ? r.cap : mu * r.jn));
      Vec J = r.n * r.jn + r.t * r.jt;
      for (int k = 0; k < 9; k++) {
        auto &e = w[r.p * 9 + k];
        auto &n = g[e.j];
        n.v.add(J, e.w * n.I);
      }
    }
    double err = 0;
    bool ok = true;
    for (int i = 0; i < N; i++) {
      auto &r = hits[i];
      Vec v = interp(r.p) - U;
      double vn = v.dot(r.n) + r.gap / d, vt = v.dot(r.t);
      if (!isfinite(vn + vt + r.jn + r.jt)) throw runtime_error("nonfinite direct contact");
      if (r.jn < 0) {
        enqueue(state, i, 0);
        ok = false;
      }
      if (!state[i] && vn < 0) {
        enqueue(state, i, 1);
        enqueue(state, i, vt > 0 ? -2 : 2);
        enqueue(state, i, vt > 0 ? 2 : -2);
      }
      if (state[i] == 1 && abs(r.jt) > min(r.cap, mu * r.jn)) {
        int slip = mu * r.jn >= r.cap ? 3 : 2;
        enqueue(state, i, r.jt < 0 ? -slip : slip);
        ok = false;
      }
      if (abs(state[i]) == 2 && mu * r.jn > r.cap) {
        enqueue(state, i, state[i] > 0 ? 3 : -3);
        ok = false;
      }
      if (abs(state[i]) == 3 && mu * r.jn < r.cap) {
        enqueue(state, i, state[i] > 0 ? 2 : -2);
        ok = false;
      }
      if (abs(state[i]) >= 2 && state[i] * vt > 0 && mu > 0) {
        enqueue(state, i, 1);
        enqueue(state, i, -state[i]);
      }
      double jn = max(0., r.jn - vn / r.D);
      double jt = clamp(r.jt - vt / r.D, -min(r.cap, mu * jn), min(r.cap, mu * jn));
      err = max(err, ((jn - r.jn) * (jn - r.jn) + (jt - r.jt) * (jt - r.jt)) * r.D * r.D);
      if (r.jn > 0) err = max(err, vn * vn);
    }
    if (ok && err < 1e-18) {
      if (++directCount <= 10)
        cout << "DIRECT " << step << " n " << N << " trials " << trial + 1 << " residual " << sqrt(err)
             << endl;
      return err;
    }
  }
  throw runtime_error("contact residual after active-set solve");
}
