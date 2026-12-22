// unit checks of orbit/spin3.hpp: homomorphism, norm, 2T invariance, hop = locked W, V2 values and invariance
#include "orbit/spin3.hpp"
#include "orbit/xoshiro.hpp"
#include <cstdio>
using namespace gh; using namespace gh::orbit;
int main() { Xo R(3); auto q = [&] { return unit(Quat{R.gauss(), R.gauss(), R.gauss(), R.gauss()}); }; double e[6] = {}; auto up = [](double& a, double b) { a = std::max(a, std::fabs(b)); };
  S3 p{}; p[9] = 1/std::sqrt(6.0); S3 z{0,0,1,0,-0.5,0,-0.5,0,0,0}; Hop hop(Group::T); auto G = group_elements(Group::T);
  for (int i = 0; i < 1000; ++i) { Quat a = q(), b = q(); S3 x = act(a*b, p), y = act(a, act(b, p)); for (int j = 0; j < 10; ++j) up(e[0], x[j]-y[j]);
    up(e[1], dot(x,x)-1); up(e[2], x[0]+x[5]+x[7]); up(e[3], dot(p, act(a,p)) - hop(a)); up(e[4], V2(x)); const S3 zz = act(a, z); up(e[5], V2(zz)/std::pow(dot(zz,zz),2) - 4/21.); }
  double fr = 1, f2 = 1; for (int i = 0; i < 20000; ++i) { S3 x = act(q(), p); fr = std::min(fr, dot(x, act(frame2T(x), p))); S3 y = act(q(), S3{0.3,-0.1,-0.2,0.1,0.2,0,0.1,-0.3,-0.2,0.4}); (void)y;
    for (int j = 0; j < 3; ++j) {} S3 z2 = act(q(), z); double e2 = 0.25/std::sqrt(2.5); for (int j = 0; j < 10; ++j) y[j] = x[j] + e2*z2[j]; f2 = std::min(f2, dot(y, act(frame2T(y), p))/std::sqrt(dot(y, y))); }
  std::printf("frame2T: worst overlap on orbit %.6f, with 25%% admixture %.4f\n", fr, f2);
  double g = 0; for (auto& h : G) up(g, dot(p, act(h,p)) - 1);
  std::printf("hom %.1e norm %.1e trace %.1e W %.1e V2(2T) %.1e V2(m0) %.1e stab %.1e (dot(z,z)=%.3f)\n", e[0], e[1], e[2], e[3], e[4], e[5], g, dot(z,z)); }
