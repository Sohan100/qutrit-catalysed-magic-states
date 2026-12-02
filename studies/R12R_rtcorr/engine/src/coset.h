// coset.h : exact resolution of a pending common C_B at a full syndrome measurement (spec 4.3.3, coset method)
//
// For a class state E_sigma |code(psi)>:  C_B E_sigma |code psi> = E_sigma^B C_B |code psi>, E_sigma^B = E_sigma negated
// on B. With K_B = zero-syndrome Paulis on B = S_B (stabilizer part) x <lambda_X, lambda_Z> (logical part, if present),
// valid P0 = (a0, b0) on B satisfy a0 . S_B^Z = 0 and b0 . S_B^X = 0, and
//   Pi_tau C_B |code psi> = 3^-|B| |S_B| w^{2 a0.b0} X(a0) Z(b0) |code(N(mu,nu) psi)>,
//   N(mu,nu) = sum_{alpha,beta} w^{alpha mu + 2 beta nu + 2 alpha beta} X^alpha Z^beta,
//   mu = lambda_X . b0, nu = a0 . lambda_Z, tau = syndrome of (a0, b0).
// P(tau) = 9^-|B| |S_B|^2 ||N psi||^2. Sampling: (mu, nu) with weight ||N psi||^2, then a0, b0 uniform in their
// affine solution spaces (every (mu, nu) value has the same number of solutions).
#pragma once
#include "code.h"

// uniform solution of A x = rhs over Z3 (A: m x k); returns false if inconsistent. rng may be null (free vars 0)
static bool z3_solve(const std::vector<std::vector<int>>& A, const std::vector<int>& rhs, int k, Rng* rng,
                     std::vector<int>& x) {
  int m = (int)A.size();
  std::vector<std::vector<int>> M(m, std::vector<int>(k + 1));
  for (int i = 0; i < m; i++) { for (int j = 0; j < k; j++) M[i][j] = mod3(A[i][j]); M[i][k] = mod3(rhs[i]); }
  std::vector<int> piv;
  int r = 0;
  for (int c = 0; c < k && r < m; c++) {
    int p = -1;
    for (int i = r; i < m; i++) if (M[i][c]) { p = i; break; }
    if (p < 0) continue;
    std::swap(M[r], M[p]);
    int inv = M[r][c] == 1 ? 1 : 2;
    for (int j = 0; j <= k; j++) M[r][j] = mod3(M[r][j] * inv);
    for (int i = 0; i < m; i++) {
      if (i == r || !M[i][c]) continue;
      int f = M[i][c];
      for (int j = 0; j <= k; j++) M[i][j] = mod3(M[i][j] - f * M[r][j]);
    }
    piv.push_back(c);
    r++;
  }
  for (int i = r; i < m; i++) if (M[i][k]) return false;
  x.assign(k, 0);
  std::vector<char> isp(k, 0);
  for (int p : piv) isp[p] = 1;
  if (rng) for (int j = 0; j < k; j++) if (!isp[j]) x[j] = (int)rng->below(3);
  for (int i = 0; i < r; i++) {
    int v = M[i][k];
    for (int j = 0; j < k; j++) if (!isp[j] && M[i][j]) v -= M[i][j] * x[j];
    x[piv[i]] = mod3(v);
  }
  return true;
}

static std::vector<std::vector<int>> z3_nullspace(const std::vector<std::vector<int>>& A, int k) {
  std::vector<int> piv;
  std::vector<std::vector<int>> R = A.empty() ? A : rref3(A, k, piv);
  std::vector<char> isp(k, 0);
  for (int p : piv) isp[p] = 1;
  std::vector<std::vector<int>> N;
  for (int f = 0; f < k; f++) {
    if (isp[f]) continue;
    std::vector<int> v(k, 0);
    v[f] = 1;
    for (size_t i = 0; i < piv.size(); i++) v[piv[i]] = mod3(-R[i][f]);
    N.push_back(v);
  }
  return N;
}

// precomputed solver for A x = rhs (A: m x k): T A = R (RREF), x_piv = (T rhs), free variables 0
struct LinSolver {
  int m = 0, k = 0, r = 0;
  std::vector<std::vector<int>> R, Tm;
  std::vector<int> piv;
  void init(const std::vector<std::vector<int>>& A, int k_) {
    m = (int)A.size(); k = k_;
    std::vector<std::vector<int>> M(m, std::vector<int>(k + m, 0));
    for (int i = 0; i < m; i++) { for (int j = 0; j < k; j++) M[i][j] = mod3(A[i][j]); M[i][k + i] = 1; }
    piv.clear();
    r = 0;
    for (int c = 0; c < k && r < m; c++) {
      int p = -1;
      for (int i = r; i < m; i++) if (M[i][c]) { p = i; break; }
      if (p < 0) continue;
      std::swap(M[r], M[p]);
      int inv = M[r][c] == 1 ? 1 : 2;
      for (int j = 0; j < k + m; j++) M[r][j] = mod3(M[r][j] * inv);
      for (int i = 0; i < m; i++) {
        if (i == r || !M[i][c]) continue;
        int f = M[i][c];
        for (int j = 0; j < k + m; j++) M[i][j] = mod3(M[i][j] - f * M[r][j]);
      }
      piv.push_back(c);
      r++;
    }
    R.assign(m, std::vector<int>(k));
    Tm.assign(m, std::vector<int>(m));
    for (int i = 0; i < m; i++) { for (int j = 0; j < k; j++) R[i][j] = M[i][j]; for (int j = 0; j < m; j++) Tm[i][j] = M[i][k + j]; }
  }
  bool solve(const std::vector<int>& rhs, std::vector<int>& x) const {
    x.assign(k, 0);
    for (int i = 0; i < m; i++) {
      int v = 0;
      for (int j = 0; j < m; j++) v += Tm[i][j] * rhs[j];
      v = mod3(v);
      if (i >= r) { if (v) return false; }
      else x[piv[i]] = v;
    }
    return true;
  }
};

struct CosetB {
  u32 B = 0;
  LinSolver solZ, solX;                          // for H_Z'|_B a = tau_x and H_X'|_B b = tau_z
  int k = 0;
  std::vector<int> pos;                          // positions of B in code order
  std::vector<std::vector<int>> HZB, HXB;        // rZ x k, rX x k
  std::vector<std::vector<int>> SX, SZ;          // stabilizer parts of K_B (vectors on B)
  bool hasLX = false, hasLZ = false;
  std::vector<int> LX, LZ;                       // logical representatives on B (LX.zL = 1, LZ.xL = 1)
  std::vector<std::vector<int>> consA, consB;    // constraint rows for a0 (SZ, then LZ) and b0 (SX, then LX)
  double logS = 0;                               // log |S_B|

  void build(const CatCode& c, u32 B_) {
    B = B_;
    pos.clear();
    for (int i = 0; i < c.n; i++) if (B >> i & 1) pos.push_back(i);
    k = (int)pos.size();
    HZB.assign(c.rZ, std::vector<int>(k));
    HXB.assign(c.rX, std::vector<int>(k));
    for (int i = 0; i < c.rZ; i++) for (int j = 0; j < k; j++) HZB[i][j] = c.HZ[i].get(pos[j]);
    for (int i = 0; i < c.rX; i++) for (int j = 0; j < k; j++) HXB[i][j] = c.HX[i].get(pos[j]);
    auto KX = c.rZ ? z3_nullspace(HZB, k) : identity(k);
    auto KZ = c.rX ? z3_nullspace(HXB, k) : identity(k);
    split(KX, c.zL, SX, hasLX, LX);
    split(KZ, c.xL, SZ, hasLZ, LZ);
    solZ.init(HZB, k);
    solX.init(HXB, k);
    consA = SZ; if (hasLZ) consA.push_back(LZ);
    consB = SX; if (hasLX) consB.push_back(LX);
    logS = (SX.size() + SZ.size()) * std::log(3.0);
  }
  static std::vector<std::vector<int>> identity(int k) {
    std::vector<std::vector<int>> I(k, std::vector<int>(k, 0));
    for (int i = 0; i < k; i++) I[i][i] = 1;
    return I;
  }
  void split(const std::vector<std::vector<int>>& K, T32 logv, std::vector<std::vector<int>>& S, bool& has,
             std::vector<int>& L) {
    // logical value of a vector on B: dot with logv restricted to B
    auto lval = [&](const std::vector<int>& v) { int s = 0; for (int j = 0; j < k; j++) s += v[j] * logv.get(pos[j]); return mod3(s); };
    S.clear(); has = false; L.clear();
    int jl = -1;
    for (size_t i = 0; i < K.size(); i++) if (lval(K[i])) { jl = (int)i; break; }
    if (jl >= 0) {
      has = true;
      int lv = lval(K[jl]);
      int inv = lv == 1 ? 1 : 2;
      L.assign(k, 0);
      for (int j = 0; j < k; j++) L[j] = mod3(K[jl][j] * inv);
    }
    for (size_t i = 0; i < K.size(); i++) {
      if ((int)i == jl) continue;
      std::vector<int> v = K[i];
      int lv = lval(v);
      if (lv && has) for (int j = 0; j < k; j++) v[j] = mod3(v[j] - lv * L[j]);
      S.push_back(v);
    }
  }
  inline T32 embed(const std::vector<int>& v) const { T32 t; for (int j = 0; j < k; j++) t.set(pos[j], v[j]); return t; }
  inline std::vector<int> restrict_(T32 t) const { std::vector<int> v(k); for (int j = 0; j < k; j++) v[j] = t.get(pos[j]); return v; }
  static int dotv(const std::vector<int>& a, const std::vector<int>& b) { int s = 0; for (size_t j = 0; j < a.size(); j++) s += a[j] * b[j]; return mod3(s); }
  bool valid(const std::vector<int>& a0, const std::vector<int>& b0) const {
    for (auto& s : SZ) if (dotv(a0, s)) return false;
    for (auto& s : SX) if (dotv(b0, s)) return false;
    return true;
  }
  // N(mu, nu) psi
  void applyN(int mu, int nu, const cplx* psi, cplx* out) const {
    for (int j = 0; j < 3; j++) out[j] = 0;
    int na = hasLX ? 3 : 1, nb = hasLZ ? 3 : 1;
    for (int al = 0; al < na; al++)
      for (int be = 0; be < nb; be++) {
        cplx ph = wpow(al * mu + 2 * be * nu + 2 * al * be);
        // (X^al Z^be psi)_j = w^{be (j - al)} psi_{j - al}
        for (int j = 0; j < 3; j++) { int jj = mod3(j - al); out[j] += ph * wpow(be * jj) * psi[jj]; }
      }
  }
};
