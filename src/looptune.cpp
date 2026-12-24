// Tuning of a discrete-link action in its own ensemble (docs/stage29_tuned.md), SU(3) groups. Action exponent = sum over loops of shape k (0 plaquette, 1 rectangle, 2 chair, 3 parallelogram)
// of sum_f c[k][f] fn_f(loop), fn = re, re^2, im^2, re^3, delta(loop = 1), re + i im = Tr/3.
//   looptune <group> <L> <mask: 20 digits 0/1, k-major> <targets: config prefix, seeds 1..4, L=8> <step> <iterations> <sweeps per iteration> <hot sweeps> <seed> [20 starting couplings]
// Each iteration: averages O and covariances in the current ensemble, dc = Cov^-1 step (O_target - O). When the ensemble freezes, the last good configuration and couplings come back and the step is halved.
#define main heff_main
#include "heff.cpp"
#undef main
int main(int c, char** v) {
  if (c < 10) { std::fprintf(stderr, "usage: see the head of src/looptune.cpp\n"); return 1; }
  const std::string g = v[1], mask = v[3]; const int L = atoi(v[2]), nit = atoi(v[6]), ns = atoi(v[7]), nh0 = atoi(v[8]); double step = atof(v[5]); Xo R(strtoull(v[9], 0, 10)); constexpr int NF = 5, NO = 20; if (mask.size() != NO) return 1;
  const int ord = g == "S108" ? 108 : g == "S216" ? 216 : g == "S648" ? 648 : 1080; const Tables<3> G(g == "S108" ? gens_Sigma108() : g == "S216" ? gens_Sigma216() : g == "S648" ? gens_Sigma648() : gens_Sigma1080(), ord);
  std::vector<Id> ids; for (int z = 0; z < 3; ++z) for (int i = 0; i < G.n0; ++i) ids.push_back(Id(i+512*z)); const int nh = int(ids.size());
  struct W { int n, k; int s[6]; }; std::vector<W> wk[4]; int cnt[4]{};                               // closed walks that start with the link +m; k = shape
  for (int m = 0; m < 4; ++m) for (int n : {4, 6}) { int s[6]; s[0] = m+1; int pos[4]{}; pos[m] = 1; auto rec = [&](auto&& self, int d) -> void { int left = 0; for (int x : pos) left += std::abs(x); if (left > n-d) return;
        if (d == n) { if (s[n-1] == -s[0]) return; W w{n, 0, {}}; std::copy(s, s+n, w.s); if (n == 6) { unsigned dm = 0; for (int i = 0; i < 6; ++i) dm |= 1u << std::abs(s[i]); bool par = true; for (int i = 0; i < 3; ++i) par &= s[i+3] == -s[i]; w.k = std::popcount(dm) == 2 ? 1 : par ? 3 : 2; } ++cnt[w.k]; wk[m].push_back(w); return; }
        for (int a = 1; a <= 4; ++a) for (int sg : {1, -1}) if (sg*a != -s[d-1]) { s[d] = sg*a; pos[a-1] += sg; self(self, d+1); pos[a-1] -= sg; } }; rec(rec, 1); }
  std::printf("# walks per link: plaquette %d rectangle %d chair %d parallelogram %d\n", cnt[0]/4, cnt[1]/4, cnt[2]/4, cnt[3]/4);
  std::vector<std::array<float, NF>> fn(512*3); for (Id a : ids) { const float x = G.trc[a].real()/3, y = G.trc[a].imag()/3; fn[a] = {x, x*x, y*y, x*x*x, x > .9999f ? 1.f : 0.f}; }
  double C[NO]{}; for (int i = 0; i < NO && c > 10+i; ++i) C[i] = atof(v[10+i]); std::vector<int> on; for (int i = 0; i < NO; ++i) if (mask[i] == '1') on.push_back(i); const int no = int(on.size());
  std::vector<float> E9[18], ew(nh); for (int k = 0; k < 18; ++k) for (Id a : ids) E9[k].push_back(G.el[a][k]);
  std::vector<float> V1(4*1536); auto setV = [&] { for (int k = 0; k < 4; ++k) for (Id a : ids) { double e = 0; for (int f = 1; f < NF; ++f) e += C[NF*k+f]*fn[a][f]; V1[1536*k+a] = float(e); } };
  using A20 = std::array<double, NO>; double nk[4]; for (int k = 0; k < 4; ++k) nk[k] = cnt[k]/4;
  // all walks of link (s,m) with the rest of the loop multiplied up
  auto rest = [&](const Lattice<4>& lat, const std::vector<Id>& h, std::int64_t s, int m, Id* q) { const std::int64_t s1 = lat.neighbor_fwd(s, m); int j = 0; for (const W& w : wk[m]) { std::int64_t y = s1; Id p = 0; for (int i = 1; i < w.n; ++i) { const int a = std::abs(w.s[i])-1; if (w.s[i] > 0) { p = G(p, h[4*y+a]); y = lat.neighbor_fwd(y, a); } else { y = lat.neighbor_bwd(y, a); p = G(p, G.inv[h[4*y+a]]); } } q[j++] = p; } };
  auto add = [&](A20& o, int m, Id n, const Id* q) { int j = 0; for (const W& w : wk[m]) { const auto& x = fn[G(n, q[j++])]; for (int f = 0; f < NF; ++f) o[NF*w.k+f] += x[f]; } };
  auto norm = [&](A20& o, double links) { for (int i = 0; i < NO; ++i) o[i] /= links*nk[i/NF]; };
  A20 T{}; { std::vector<A20> tt; Lattice<4> l8({8, 8, 8, 8}); const std::int64_t V8 = 4096; std::vector<Id> h(4*V8);                        // targets
    for (int sd = 1; sd <= 4; ++sd) { const std::string fnm = std::string(v[4])+"_s"+std::to_string(sd)+".cfg"; FILE* F = std::fopen(fnm.c_str(), "rb"); if (!F) continue; bool ok = [&] { int hd[2]{}; if (std::fread(hd, 4, 2, F) != 2 || hd[0] != 8 || hd[1] != G.n) return false; std::vector<Id> q(4*V8); if (std::fread(q.data(), sizeof(Id), q.size(), F) != q.size()) return false; std::array<int, 4> x; for (std::int64_t s = 0; s < V8; ++s) { l8.coords(s, x); std::int64_t y = 0; for (int i = 3; i >= 0; --i) y = y*8 + x[i]; for (int m = 0; m < 4; ++m) h[4*s+m] = q[4*y+m]; } return true; }(); std::fclose(F); if (!ok) { std::fprintf(stderr, "bad config %s\n", fnm.c_str()); return 1; }
      A20 o{}; Id q[128]; for (std::int64_t s = 0; s < V8; ++s) for (int m = 0; m < 4; ++m) { rest(l8, h, s, m, q); add(o, m, h[4*s+m], q); } norm(o, 4.*V8); tt.push_back(o); }
    if (tt.empty()) { std::fprintf(stderr, "no targets\n"); return 1; } for (auto& o : tt) for (int i = 0; i < NO; ++i) T[i] += o[i]/tt.size(); std::printf("# %zu target configurations\nTARGET", tt.size()); for (double x : T) std::printf(" %.4f", x); std::printf("\nSPREAD"); for (int i = 0; i < NO; ++i) { double z = 0; for (auto& o : tt) z += (o[i]-T[i])*(o[i]-T[i]); std::printf(" %.4f", std::sqrt(z/tt.size())); } std::printf("\n"); }
  Lattice<4> lat({L, L, L, L}); const std::int64_t V = std::int64_t(L)*L*L*L; std::vector<Id> h(4*V), good; for (auto& x : h) x = ids[int(R()*nh)];
  long ha = 0, hn = 0;
  auto sweep = [&]() -> A20 { A20 o{}; Id q[128]; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { rest(lat, h, s, m, q); float K[18]{}; int j = 0; for (const W& w : wk[m]) { const float cc = float(C[NF*w.k]/3); const auto& e = G.el[q[j++]]; for (int k = 0; k < 18; ++k) K[k] += cc*e[k]; }
      std::fill(ew.begin(), ew.end(), 0.f); for (int x = 0; x < 3; ++x) for (int k = 0; k < 3; ++k) { const float br = K[3*k+x], bi = K[9+3*k+x]; const float *p = E9[3*x+k].data(), *qq = E9[9+3*x+k].data(); float* oo = ew.data(); for (int i = 0; i < nh; ++i) oo[i] += p[i]*br - qq[i]*bi; }
      float mx = -1e30f; for (float x : ew) mx = std::max(mx, x); double tot = 0; for (int i = 0; i < nh; ++i) ew[i] = fexp(ew[i]-mx); for (float x : ew) tot += x; Id& u = h[4*s+m];
      auto pot = [&](Id n) { double e = 0; int j = 0; for (const W& w : wk[m]) e += V1[1536*w.k+G(n, q[j++])]; return e; }; double eu = pot(u);
      for (int hit = 0; hit < 3; ++hit) { double z = R()*tot; int i = 0; while (i < nh-1 && z >= ew[i]) z -= ew[i++]; const Id n = ids[i]; if (n == u) continue; const double en = pot(n); ++hn; if (en < eu && R() >= std::exp(en-eu)) continue; ++ha; u = n; eu = en; }
      add(o, m, u, q); } norm(o, 4.*V); return o; };
  setV(); for (int t = 0; t < nh0; ++t) sweep(); good = h; const double len[4] = {4, 6, 6, 6}; double Cg[NO]; std::copy(C, C+NO, Cg); 
  std::vector<double> Hbar; double wbar = 0, mlast = 0;
  for (int it = 0; it < nit; ++it) { ha = hn = 0; for (int t = 0; t < ns/5; ++t) sweep(); A20 mu{}; std::vector<A20> X; Hbar.resize(no*no); for (int t = 0; t < ns; ++t) { X.push_back(sweep()); for (int i = 0; i < NO; ++i) mu[i] += X.back()[i]/ns; }
    std::printf("IT %d step %.3f acc %.3f O", it, step, hn ? double(ha)/hn : 1.); for (double x : mu) std::printf(" %.4f", x); std::printf(" | C"); for (double x : C) std::printf(" %.4f", x); std::printf("\n"); std::fflush(stdout);
    if (mu[0] > std::max(T[0], mlast)+.04) { h = good; step /= 2; std::copy(Cg, Cg+NO, C); setV(); std::printf("FROZEN\n"); continue; }
    good = h; std::copy(C, C+NO, Cg); step = std::min(step*1.15, atof(v[5]));
    std::vector<double> H(no*no), b(no); auto nl = [&](int i) { return 4.*V*nk[i/NF]/len[i/NF]; }; for (int i = 0; i < no; ++i) { b[i] = step*nl(on[i])*(T[on[i]]-mu[on[i]]); for (int j = 0; j < no; ++j) { double z = 0; for (auto& x : X) z += (x[on[i]]-mu[on[i]])*(x[on[j]]-mu[on[j]]); Hbar[i*no+j] = .85*Hbar[i*no+j] + .15*z/(ns-1)*nl(on[i])*nl(on[j]); } } wbar = .85*wbar + .15; mlast = mu[0]; for (int i = 0; i < no*no; ++i) H[i] = Hbar[i]/wbar; const double soft = std::min(1., 25./((it+1)*2.)); if (it < 3) continue;
    for (int i = 0; i < no; ++i) H[i*no+i] *= 1.02+.1*soft; for (int i = 0; i < no; ++i) { int p = i; for (int r = i+1; r < no; ++r) if (std::abs(H[r*no+i]) > std::abs(H[p*no+i])) p = r; for (int j = 0; j < no; ++j) std::swap(H[i*no+j], H[p*no+j]); std::swap(b[i], b[p]); for (int r = i+1; r < no; ++r) { const double q = H[r*no+i]/H[i*no+i]; for (int j = i; j < no; ++j) H[r*no+j] -= q*H[i*no+j]; b[r] -= q*b[i]; } }
    for (int i = no-1; i >= 0; --i) { for (int j = i+1; j < no; ++j) b[i] -= H[i*no+j]*b[j]; b[i] /= H[i*no+i]; } double mxs = 0; for (double x : b) mxs = std::max(mxs, std::abs(x)); const double sc = mxs > .5 ? .5/mxs : 1; for (int i = 0; i < no; ++i) { C[on[i]] += sc*b[i]; } setV(); }
}
