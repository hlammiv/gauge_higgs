#pragma once
#include "core/rng.hpp"
namespace gh { struct Xo { std::uint64_t s[4]; explicit Xo(std::uint64_t k) { for (auto& v : s) v = k = splitmix64(k + 0x9E3779B97F4A7C15ULL); }
  static std::uint64_t r(std::uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
  double operator()() { const std::uint64_t o = r(s[1]*5, 7)*9, t = s[1] << 17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=r(s[3],45);
    return ((o >> 11) + 0.5) / 9007199254740992.0; }
  double gauss() { return std::sqrt(-2*std::log((*this)())) * std::cos(6.283185307179586*(*this)()); } }; }
