// Recuperar puntos, energía e impulsos. Verificar el orden original y la imagen de partida.
void resume(const string &src, int frame) {
  if (step || t != 0 || frame < 1 || src.empty() || src == ".") throw runtime_error("bad restart");
  char tag[32];
  snprintf(tag, sizeof(tag), "%04d", frame);
  ifstream f(src + "/state" + tag + ".bin", ios::binary);
  auto get = [&](auto &v) { f.read(reinterpret_cast<char *>(&v), sizeof(v)); };
  unsigned long long magic = 0, sz = 0;
  get(magic);
  get(sz);
  if (magic != 0x4348495056563033ULL || sz != P.size()) throw runtime_error("wrong state");
  get(t);
  get(step);
  get(z);
  get(minTemp);
  get(pLo);
  get(pHi);
  get(maxEta);
  get(rawLo);
  get(rawHi);
  get(accumulated);
  get(relocation);
  get(volumeNet);
  get(volumeRoundoff);
  get(transfers);
  get(visPairs);
  get(visResidual);
  get(visSplits);
  get(visExtra);
  get(visSteps);
  get(visBlocked);
  get(visCollateral);
  vector<Pt> q(P.size());
  f.read(reinterpret_cast<char *>(q.data()), sizeof(Pt) * q.size());
  if (!f || f.peek() != EOF || abs(t - frame * dxout / V) > 1e-15 || step <= 0)
    throw runtime_error("incomplete state");
  for (size_t i = 0; i < P.size(); i++)
    if (P[i].X.x != q[i].X.x || P[i].X.y != q[i].X.y) throw runtime_error("reference mismatch");
  P.swap(q);
}
void checkSnapshot(const string &src, int frame) {
  char tag[32];
  snprintf(tag, sizeof(tag), "s%04d.csv", frame);
  ifstream ref(src + "/" + tag, ios::binary), cur(tag, ios::binary);
  if (!ref || !cur ||
      string(istreambuf_iterator<char>(ref), {}) != string(istreambuf_iterator<char>(cur), {}))
    throw runtime_error("source mismatch");
  cout << "MATCH " << frame << endl;
}
