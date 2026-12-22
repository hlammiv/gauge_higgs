#pragma once
// exp(x) for x in [-700, 0] written so that loops over it vectorize (libm's exp does not without -ffast-math). Relative error < 1e-14.
#include <bit>
#include <cstdint>
namespace gh { inline double vexp(double x) {
  x = x < -700.0 ? -700.0 : x; const double k0 = x*1.4426950408889634 + 6755399441055744.0, k = k0 - 6755399441055744.0;
  const double r = (x - k*0.693145751953125) - k*1.42860682030941723212e-6;
  double p = 1.0/479001600; p = p*r + 1.0/39916800; p = p*r + 1.0/3628800; p = p*r + 1.0/362880; p = p*r + 1.0/40320; p = p*r + 1.0/5040; p = p*r + 1.0/720;
  p = p*r + 1.0/120; p = p*r + 1.0/24; p = p*r + 1.0/6; p = p*r + 0.5; p = p*r + 1.0; p = p*r + 1.0;
  return p * std::bit_cast<double>((std::bit_cast<std::int64_t>(k0) + 1023) << 52); } }
