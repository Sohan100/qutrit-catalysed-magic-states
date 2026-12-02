// code.h : catalyst code preprocessing (RREF, pivots, representatives, kernel bases)
#pragma once
#include "util.h"

#if defined(__BMI2__)
#include <immintrin.h>
static inline u32 pdep32(u32 src, u32 mask) { return _pdep_u32(src, mask); }
static inline u32 pext32(u32 src, u32 mask) { return _pext_u32(src, mask); }
#else
static inline u32 pdep32(u32 src, u32 mask) {
  u32 r = 0;
  for (u32 bb = 1; mask; bb += bb) { if (src & bb) r |= mask & (0u - mask); mask &= mask - 1; }
  return r;
}
static inline u32 pext32(u32 src, u32 mask) {
  u32 r = 0;
  for (u32 bb = 1; mask; bb += bb) { if (src & mask & (0u - mask)) r |= bb; mask &= mask - 1; }
  return r;
}
#endif

static std::vector<std::vector<int>> rref3(std::vector<std::vector<int>> A, int n, std::vector<int>& piv) {
  piv.clear();
  int m = (int)A.size(), r = 0;
  for (int c = 0; c < n && r < m; c++) {
    int p = -1;
    for (int i = r; i < m; i++) if (mod3(A[i][c])) { p = i; break; }
    if (p < 0) continue;
    std::swap(A[r], A[p]);
    int inv = mod3(A[r][c]) == 1 ? 1 : 2;
    for (int k = 0; k < n; k++) A[r][k] = mod3(A[r][k] * inv);
    for (int i = 0; i < m; i++) {
      if (i == r) continue;
      int f = mod3(A[i][c]);
      if (f) for (int k = 0; k < n; k++) A[i][k] = mod3(A[i][k] - f * A[r][k]);
    }
    piv.push_back(c);
    r++;
  }
  A.resize(r);
  return A;
}

static inline T32 vec_to_t(const std::vector<int>& v) {
  T32 t;
  for (size_t k = 0; k < v.size(); k++) t.set((int)k, mod3(v[k]));
  return t;
}

struct CatCode {
  std::string name;
  int n = 0, rZ = 0, rX = 0;
  std::vector<T32> HZ, HX;          // RREF rows
  std::vector<int> pivZ, pivX;
  u32 pmZ = 0, pmX = 0;              // pivot masks
  T32 xL, zL;
  std::vector<T32> kerZ, kerX;      // kernel bases (free-column construction)
  u32 allmask = 0;
  u32 sxmask = 0, szmask = 0;       // packed sigma: x part bits [0,rZ), z part bits [rZ, rZ+rX)
  double logK = 0;                  // log of K = 3^{(rX-n)/2}

  void load(const JVal& e) {
    name = e.at("name").str;
    const JVal& jx = e.at("xL");
    n = (int)jx.arr.size();
    REQUIRE(n >= 1 && n <= 32, "catalyst n must be in 1..32");
    auto rows = [&](const char* k) {
      std::vector<std::vector<int>> M;
      for (auto& r : e.at(k).arr) {
        std::vector<int> row;
        for (auto& x : r.arr) row.push_back((int)x.as_int());
        REQUIRE((int)row.size() == n, std::string("catalyst ") + k + " row length");
        M.push_back(row);
      }
      return M;
    };
    std::vector<int> xv, zv;
    for (auto& x : e.at("xL").arr) xv.push_back((int)x.as_int());
    for (auto& x : e.at("zL").arr) zv.push_back((int)x.as_int());
    init(rows("HX"), rows("HZ"), xv, zv);
  }

  void init(const std::vector<std::vector<int>>& HXr, const std::vector<std::vector<int>>& HZr,
            const std::vector<int>& xv, const std::vector<int>& zv) {
    n = (int)xv.size();
    auto RZ = rref3(HZr, n, pivZ);
    auto RX = rref3(HXr, n, pivX);
    rZ = (int)RZ.size(); rX = (int)RX.size();
    REQUIRE(rZ + rX == n - 1, "catalyst must encode one qutrit (rank HX + rank HZ = n-1)");
    HZ.clear(); HX.clear();
    for (auto& r : RZ) HZ.push_back(vec_to_t(r));
    for (auto& r : RX) HX.push_back(vec_to_t(r));
    pmZ = pmX = 0;
    for (int p : pivZ) pmZ |= 1u << p;
    for (int p : pivX) pmX |= 1u << p;
    xL = vec_to_t(xv); zL = vec_to_t(zv);
    allmask = (n == 32) ? 0xffffffffu : ((1u << n) - 1);
    sxmask = rZ ? ((1u << rZ) - 1) : 0;
    szmask = rX ? (((1u << rX) - 1) << rZ) : 0;
    // checks
    for (auto& h : HZ) REQUIRE(t_dot(h, xL) == 0, "HZ.xL != 0");
    for (auto& h : HX) REQUIRE(t_dot(h, zL) == 0, "HX.zL != 0");
    for (auto& h : HZ) for (auto& g : HX) REQUIRE(t_dot(h, g) == 0, "HX HZ^T != 0");
    REQUIRE(t_dot(xL, zL) == 1, "xL.zL != 1");
    kerZ = kernel(HZ, pivZ);
    kerX = kernel(HX, pivX);
    logK = 0.5 * (rX - n) * std::log(3.0);
  }

  std::vector<T32> kernel(const std::vector<T32>& H, const std::vector<int>& piv) const {
    std::vector<T32> out;
    u32 pm = 0;
    for (int p : piv) pm |= 1u << p;
    for (int f = 0; f < n; f++) {
      if (pm >> f & 1) continue;
      T32 v;
      v.set(f, 1);
      for (size_t i = 0; i < H.size(); i++) v.set(piv[i], mod3(-H[i].get(f)));
      out.push_back(v);
    }
    return out;
  }

  // syndromes
  inline T32 synx(T32 a) const {   // H_Z' a  (rZ trits, bits 0..rZ-1)
    T32 s;
    for (int i = 0; i < rZ; i++) { int v = t_dot(HZ[i], a); if (v == 1) s.a |= 1u << i; else if (v == 2) s.b |= 1u << i; }
    return s;
  }
  inline T32 synz(T32 b) const {   // H_X' b  (rX trits)
    T32 s;
    for (int i = 0; i < rX; i++) { int v = t_dot(HX[i], b); if (v == 1) s.a |= 1u << i; else if (v == 2) s.b |= 1u << i; }
    return s;
  }
  inline T32 pack(T32 sx, T32 sz) const { return T32(sx.a | (sz.a << rZ), sx.b | (sz.b << rZ)); }
  inline T32 sig_x(T32 sig) const { return T32(sig.a & sxmask, sig.b & sxmask); }
  inline T32 sig_z(T32 sig) const { return T32((sig.a & szmask) >> rZ, (sig.b & szmask) >> rZ); }
  // canonical representatives (supported on pivots, RREF => identity on pivot columns)
  inline T32 repx(T32 sx) const { return T32(pdep32(sx.a, pmZ), pdep32(sx.b, pmZ)); }
  inline T32 repz(T32 sz) const { return T32(pdep32(sz.a, pmX), pdep32(sz.b, pmX)); }
  inline T32 synd(T32 a, T32 b) const { return pack(synx(a), synz(b)); }
  // coordinates of v in row(H_X') basis (c_k = v[pivX[k]]), and in row(H_Z') basis
  inline T32 coordX(T32 v) const { return T32(pext32(v.a, pmX), pext32(v.b, pmX)); }
  inline T32 coordZ(T32 v) const { return T32(pext32(v.a, pmZ), pext32(v.b, pmZ)); }
  // vector from coordinates in row(H_X') basis: sum_k c_k HX'_k
  inline T32 fromX(T32 c) const {
    T32 v;
    for (int k = 0; k < rX; k++) { int ck = c.get(k); if (ck) v = t_add(v, t_mul(HX[k], ck)); }
    return v;
  }
  inline T32 fromZ(T32 c) const {
    T32 v;
    for (int k = 0; k < rZ; k++) { int ck = c.get(k); if (ck) v = t_add(v, t_mul(HZ[k], ck)); }
    return v;
  }
  // functional of a Z-type check h (n-vector in row(H_Z)) on packed sigma; returns false if h not in row space
  bool check_functional(T32 h, bool ztype, T32& f) const {
    if (ztype) {
      T32 c = coordZ(h);
      if (fromZ(c) != h) return false;
      f = T32(c.a, c.b);                 // value = c . sigma_x
    } else {
      T32 c = coordX(h);
      if (fromX(c) != h) return false;
      T32 nc = t_neg(c);                 // value = -c . sigma_z
      f = T32(nc.a << rZ, nc.b << rZ);
    }
    return true;
  }
};
