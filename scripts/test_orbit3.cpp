// exact checks of orbit/orbit_su3.hpp for all four subgroups: fast W = character average, invariance, W(1)=1, traces/elem consistency, timing
#include "orbit/orbit_su3.hpp"
#include <chrono>
#include <cstdio>
using namespace gh; using namespace gh::su3;
int main() { for (const char* g : {"S108", "S180", "S216", "S504", "S648", "S1080"}) { const Orbit3 o(g); Xo R(5); double e[6] = {}; auto up = [](double& a, double b) { a = std::max(a, std::fabs(b)); };
    for (int t = 0; t < 300; ++t) { const M3 U = haar(R); const double w = o.hop(U); up(e[0], w - o.hop_ref(U)); const M3 &h = o.H[int(R()*o.H.size())], &k = o.H[int(R()*o.H.size())]; up(e[1], o.hop(h*U*k) - w); up(e[2], o.hop(dag(U)) - w); up(e[3], o.hop(h) - 1);
      std::vector<Orbit3::V8> tr(o.nk/8); o.traces(U, tr.data()); const int j = 24*int(R()*(o.nz/8)) + int(24*R()); up(e[4], tr[j/8][j%8] - retr(o.elem(j), U)); }
    { std::vector<Orbit3::V8> tr(o.nk/8); const M3 X = haar(R); const double a = 1.3; double z = 0, m = 0, m2 = 0, d = 0, d2 = 0; for (const M3& h : o.H) { const double t = retr(h, X), p = std::exp(a*t); z += p; m += p*t; m2 += p*t*t; }
      const int N = 200000; for (int i = 0; i < N; ++i) { const double t = retr(o.elem(o.draw(X, a, tr.data(), R)), X); d += t; d2 += t*t; } m /= z; m2 /= z; e[5] = (d/N - m)/std::sqrt((m2-m*m)/N); std::printf("%-6s special form %d, heatbath <Tr hX> %.2f sigma, second moment ratio %.4f\n", g, int(o.sextic), e[5], (d2/N)/m2); }
    auto tm = [&](auto fn) { double s = 0; const auto t = std::chrono::steady_clock::now(); for (int i = 0; i < 20000; ++i) s += fn(); return std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count()/20000*1e9 + 0*s; };
    M3 U = haar(R); std::vector<Orbit3::V8> tr(o.nk/8); const double t1 = tm([&] { U.r[0] += 1e-12; return o.hop(U); }), t2 = tm([&] { return double(o.draw(U, 1.3, tr.data(), R)); });
    std::printf("%-6s |H|=%zu dim(%d,%d)=%d monomials %zu fit %.0e | W-ref %.0e inv %.0e dag %.0e W(h)-1 %.0e traces %.0e | hop %.0f ns, heatbath %.0f ns\n", g, o.H.size(), o.sp.p, o.sp.q, o.D, o.mon.size(), o.fit, e[0], e[1], e[2], e[3], e[4], t1, t2); std::fflush(stdout); } }
