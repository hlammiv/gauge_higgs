// dump_group <S108|S216|S648|S1080> : element number and matrix (9 re, 9 im) as used in saved configurations
#define main heff_main
#include "heff.cpp"
#undef main
int main(int, char** v) { const std::string g = v[1]; const int o = g == "S108" ? 108 : g == "S216" ? 216 : g == "S648" ? 648 : 1080; const Tables<3> G(g == "S108" ? gens_Sigma108() : g == "S216" ? gens_Sigma216() : g == "S648" ? gens_Sigma648() : gens_Sigma1080(), o);
  for (int z = 0; z < 3; ++z) for (int i = 0; i < G.n0; ++i) { const int a = i+512*z; std::printf("%d", a); for (int k = 0; k < 18; ++k) std::printf(" %.9g", double(G.el[a][k])); std::printf("\n"); } }
