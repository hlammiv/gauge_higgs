// Carries a configuration of Sigma(36x3) into a larger group: embed <S216|S648|S1080> <in.cfg> <out.cfg>. The embedding is found from the generators (same characters, homomorphism checked on all 108 x 108 products), so all loop traces are unchanged.
#define main heff_main
#include "heff.cpp"
#undef main
int main(int c, char** v) {
  if (c < 4) return 1; const std::string g = v[1]; const Tables<3> A(gens_Sigma108(), 108), G(g == "S216" ? gens_Sigma216() : g == "S648" ? gens_Sigma648() : gens_Sigma1080(), g == "S216" ? 216 : g == "S648" ? 648 : 1080);
  auto ids = [](const auto& T) { std::vector<Id> r; for (int z = 0; z < 3; ++z) for (int i = 0; i < T.n0; ++i) r.push_back(Id(i+512*z)); return r; }; const auto a = ids(A), b = ids(G);
  auto near = [&](Id x, Id y) { return std::abs(A.trc[x]-G.trc[y]) < 1e-3f; };
  std::vector<int> map(1536); std::vector<Id> gen, im;
  auto closure = [&] { std::fill(map.begin(), map.end(), -1); map[0] = 0; std::vector<Id> q{0}; for (std::size_t i = 0; i < q.size(); ++i) for (std::size_t k = 0; k < im.size(); ++k) { const Id x = A(q[i], gen[k]), y = G(Id(map[q[i]]), im[k]); if (map[x] < 0) { if (!near(x, y)) return -1; map[x] = y; q.push_back(x); } else if (map[x] != int(y)) return -1; } return int(q.size()); };
  im = {}; std::size_t have = 1; auto closA = [&](const std::vector<Id>& s) { std::vector<char> u(1536); u[0] = 1; std::vector<Id> q{0}; for (std::size_t i = 0; i < q.size(); ++i) for (Id k : s) { const Id x = A(q[i], k); if (!u[x]) { u[x] = 1; q.push_back(x); } } return q.size(); };
  while (have < 108) { Id best = 0; std::size_t m = have; for (Id x : a) { auto t = gen; t.push_back(x); const auto n = closA(t); if (n > m) { m = n; best = x; } } gen.push_back(best); have = m; }
  auto rec = [&](auto&& self) -> bool { if (im.size() == gen.size()) return closure() == 108; for (Id y : b) if (near(gen[im.size()], y)) { im.push_back(y); if (closure() > 0 && self(self)) return true; im.pop_back(); } return false; };
  if (!rec(rec)) { std::fprintf(stderr, "no embedding\n"); return 1; }
  for (Id x : a) for (Id y : a) if (map[A(x, y)] != int(G(Id(map[x]), Id(map[y]))) || !near(x, Id(map[x]))) { std::fprintf(stderr, "not a homomorphism\n"); return 1; }
  FILE* f = std::fopen(v[2], "rb"); int hd[2]; if (!f || std::fread(hd, 4, 2, f) != 2 || hd[1] != 108) { std::fprintf(stderr, "bad input\n"); return 1; } std::vector<Id> q(4*hd[0]*hd[0]*hd[0]*hd[0]); if (std::fread(q.data(), sizeof(Id), q.size(), f) != q.size()) return 1; std::fclose(f);
  for (Id& x : q) x = Id(map[x]); hd[1] = G.n; f = std::fopen(v[3], "wb"); std::fwrite(hd, 4, 2, f); std::fwrite(q.data(), sizeof(Id), q.size(), f); std::fclose(f); std::printf("%s: %zu generators, %zu links\n", v[1], gen.size(), q.size()); }
