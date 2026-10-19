// qstate.h : the catalyst state Q (spec 4.1, 4.3): one class dictionary per branch, shared storage,
// exact Pauli / C_L / C_B operations, joint measurements, OUTX, final check.
#pragma once
#include "code.h"
#include "coset.h"

struct Entry {
  u64 key;        // packed sigma (T32 key)
  cplx psi[3];
};
typedef std::vector<Entry> Dict;

static inline double norm2e(const Entry& e) { return std::norm(e.psi[0]) + std::norm(e.psi[1]) + std::norm(e.psi[2]); }
static inline double norm2d(const Dict& d) { double s = 0; for (auto& e : d) s += norm2e(e); return s; }

// accumulate entries by key
struct Accum {
  std::unordered_map<u64, int> idx;
  Dict d;
  void clear() { idx.clear(); d.clear(); }
  inline void add(u64 key, const cplx* psi, cplx coef) {
    auto it = idx.find(key);
    if (it == idx.end()) {
      idx.emplace(key, (int)d.size());
      Entry e; e.key = key;
      for (int j = 0; j < 3; j++) e.psi[j] = psi[j] * coef;
      d.push_back(e);
    } else {
      Entry& e = d[it->second];
      for (int j = 0; j < 3; j++) e.psi[j] += psi[j] * coef;
    }
  }
  Dict take(double rel_tol = 1e-26) {
    double tot = norm2d(d);
    Dict out;
    out.reserve(d.size());
    for (auto& e : d) if (norm2e(e) > rel_tol * tot) out.push_back(e);
    return out;
  }
};

struct QStats {
  u64 expansions = 0, lazy_resolved = 0, string_items = 0, rejections = 0;
};

struct QState {
  const CatCode* C = nullptr;
  int w = 0, NB = 1;
  std::vector<Dict> pool;
  std::vector<int> cl_of;     // cached C_L image of a dict id (-1 unknown)
  std::vector<int> bd;        // branch -> dict id
  u32 lazyB = 0;              // pending common C_B: true state = C_B (stored state)
  bool active = false;
  int lazy_min = 0;          // expand C_B at layer close when min(|B|, n-|B|) <= lazy_min (0: never)
  int expand_fallback = 4;   // at a measurement whose window is not full: expand when min(|B|, n-|B|) <= this
  QStats st;
  // scratch
  std::vector<int> seen, ids, mult;

  void setup(const CatCode* code, int w_) {
    C = code; w = w_; NB = 1 << w; bd.assign(NB, 0);
  }

  void reset(int init_kind) {   // 0 = plus, 1 = omega
    pool.clear(); cl_of.clear();
    Entry e; e.key = 0;
    double s = 1.0 / std::sqrt(3.0 * NB);
    for (int j = 0; j < 3; j++) e.psi[j] = (init_kind == 1 ? wpow(j) : cplx(1, 0)) * s;
    pool.push_back(Dict{e});
    cl_of.push_back(-1);
    std::fill(bd.begin(), bd.end(), 0);
    lazyB = 0;
    active = true;
  }

  int new_dict(Dict&& d) { pool.push_back(std::move(d)); cl_of.push_back(-1); return (int)pool.size() - 1; }

  void used() {   // fills ids, mult (multiplicity = number of branches)
    seen.assign(pool.size(), -1);
    ids.clear(); mult.clear();
    for (int v = 0; v < NB; v++) {
      int d = bd[v];
      if (seen[d] < 0) { seen[d] = (int)ids.size(); ids.push_back(d); mult.push_back(0); }
      mult[seen[d]]++;
    }
  }

  void gc() {
    if (pool.size() < 64) return;
    used();
    if (pool.size() < 2 * ids.size() + 64) return;
    std::vector<Dict> np;
    std::vector<int> remap(pool.size(), -1);
    for (int d : ids) { remap[d] = (int)np.size(); np.push_back(std::move(pool[d])); }
    std::vector<int> ncl(np.size(), -1);
    for (int d : ids) if (cl_of[d] >= 0 && remap[cl_of[d]] >= 0) ncl[remap[d]] = remap[cl_of[d]];
    pool.swap(np); cl_of.swap(ncl);
    for (int v = 0; v < NB; v++) bd[v] = remap[bd[v]];
  }

  void clear_cl_cache() { std::fill(cl_of.begin(), cl_of.end(), -1); }

  double total_norm2() {
    used();
    double s = 0;
    for (size_t i = 0; i < ids.size(); i++) s += mult[i] * norm2d(pool[ids[i]]);
    return s;
  }

  // ------------------------------------------------------------ elementary entry operations
  // X(a)Z(b) on one class entry, dsig = syndrome of (a,b)
  inline void pauli_entry(Entry& en, T32 a, T32 b, T32 dsig) const {
    const CatCode& c = *C;
    T32 sig = T32::from_key(en.key);
    T32 sig2 = t_add(sig, dsig);
    T32 as = c.repx(c.sig_x(sig)), bs = c.repz(c.sig_z(sig));
    T32 as2 = c.repx(c.sig_x(sig2)), bs2 = c.repz(c.sig_z(sig2));
    T32 da = t_sub(t_add(a, as), as2);
    T32 db = t_sub(t_add(b, bs), bs2);
    int l = t_dot(da, c.zL), m = t_dot(db, c.xL);
    int e = mod3(t_dot(b, as) - t_dot(bs2, da));
    cplx t[3];
    for (int j = 0; j < 3; j++) t[j] = en.psi[j] * wpow(m * j);
    cplx ph = wpow(e);
    for (int j = 0; j < 3; j++) en.psi[(j + l) % 3] = t[j] * ph;
    en.key = sig2.key();
  }
  inline void cl_entry(Entry& en) const {
    T32 sig = T32::from_key(en.key);
    en.key = t_neg(sig).key();
    std::swap(en.psi[1], en.psi[2]);
  }
  void pauli_dict(Dict& d, T32 a, T32 b) const {
    T32 ds = C->synd(a, b);
    for (auto& e : d) pauli_entry(e, a, b, ds);
  }
  void cl_dict(Dict& d) const { for (auto& e : d) cl_entry(e); }

  // ------------------------------------------------------------ common operations (all branches)
  void pauli_all(T32 a, T32 b) {     // ideal X(a)Z(b) on the true state
    if (a.zero() && b.zero()) return;
    if (lazyB) { a = t_negmask(a, lazyB); b = t_negmask(b, lazyB); }
    used();
    for (int d : ids) pauli_dict(pool[d], a, b);
    clear_cl_cache();
  }
  void cl_all() {
    used();
    for (int d : ids) cl_dict(pool[d]);
    clear_cl_cache();   // a cached partner that is not in use would be stale
  }
  // branch-dependent: branches with bit r of v set get C_L
  void cl_branch(int r) {
    for (int v = 0; v < NB; v++) {
      if (!((v >> r) & 1)) continue;
      int d = bd[v];
      if (cl_of[d] < 0) {
        Dict nd = pool[d];
        cl_dict(nd);
        int id = new_dict(std::move(nd));
        cl_of[d] = id; cl_of[id] = d;
      }
      bd[v] = cl_of[d];
    }
  }
  // branch-dependent Pauli: v_r = 0 -> (a0,b0), v_r = 1 -> (a1,b1) (already conjugated by lazyB by caller? no: here)
  void pauli_branch(int r, T32 a0, T32 b0, T32 a1, T32 b1) {
    if (lazyB) { a0 = t_negmask(a0, lazyB); b0 = t_negmask(b0, lazyB); a1 = t_negmask(a1, lazyB); b1 = t_negmask(b1, lazyB); }
    std::vector<int> c0(pool.size(), -1), c1(pool.size(), -1);
    bool z0 = a0.zero() && b0.zero(), z1 = a1.zero() && b1.zero();
    for (int v = 0; v < NB; v++) {
      int d = bd[v];
      if ((v >> r) & 1) {
        if (z1) continue;
        if (c1[d] < 0) { Dict nd = pool[d]; pauli_dict(nd, a1, b1); c1[d] = new_dict(std::move(nd)); }
        bd[v] = c1[d];
      } else {
        if (z0) continue;
        if (c0[d] < 0) { Dict nd = pool[d]; pauli_dict(nd, a0, b0); c0[d] = new_dict(std::move(nd)); }
        bd[v] = c0[d];
      }
    }
    gc();
  }

  // ------------------------------------------------------------ C on a set
  // expansion C_B = 3^{-|B|} sum_{a,b in Z3^B} w^{2 a.b} X(a) Z(b), applied to the stored state
  void expand_cb(u32 B) {
    int pos[32], k = 0;
    for (int i = 0; i < C->n; i++) if (B >> i & 1) pos[k++] = i;
    int N = 1;
    for (int i = 0; i < k; i++) N *= 3;
    std::vector<T32> va(N);
    for (int ia = 0; ia < N; ia++) {
      int x = ia; T32 a;
      for (int i = 0; i < k; i++) { a.set(pos[i], x % 3); x /= 3; }
      va[ia] = a;
    }
    double s = std::pow(3.0, -k);
    used();
    Accum acc;
    for (int d : ids) {
      acc.clear();
      for (auto& e0 : pool[d]) {
        for (int ia = 0; ia < N; ia++) {
          for (int ib = 0; ib < N; ib++) {
            Entry e = e0;
            T32 a = va[ia], b = va[ib];
            int ph = mod3(2 * t_dot(a, b));
            pauli_entry(e, a, b, C->synd(a, b));
            acc.add(e.key, e.psi, wpow(ph) * s);
          }
        }
      }
      pool[d] = acc.take();
    }
    clear_cl_cache();
    st.expansions++;
  }

  // compose a common C_S with the pending set; expand when small
  void cb_common(u32 S) {
    lazyB ^= S;
    maybe_expand();
  }
  void maybe_expand(int force_limit = -2) {
    if (!lazyB) return;
    int k = __builtin_popcount(lazyB), kc = C->n - k;
    int lim = force_limit == -2 ? lazy_min : force_limit;
    if (kc == 0) { lazyB = 0; cl_all(); return; }
    if (std::min(k, kc) <= lim) {
      u32 B = lazyB;
      lazyB = 0;
      if (k <= kc) expand_cb(B);
      else { cl_all(); expand_cb(~B & C->allmask); }
    }
  }

  // ------------------------------------------------------------ base-3 FFT on arrays [3^r][3]
  static void fft3(std::vector<cplx>& A, int r, int sign) {
    int N = 1;
    for (int i = 0; i < r; i++) N *= 3;
    int stride = 1;
    cplx w1 = wpow(sign), w2 = wpow(2 * sign);
    for (int k = 0; k < r; k++) {
      for (int base = 0; base < N; base++) {
        if ((base / stride) % 3 != 0) continue;
        for (int j = 0; j < 3; j++) {
          cplx x0 = A[(size_t)base * 3 + j], x1 = A[(size_t)(base + stride) * 3 + j], x2 = A[(size_t)(base + 2 * stride) * 3 + j];
          A[(size_t)base * 3 + j] = x0 + x1 + x2;
          A[(size_t)(base + stride) * 3 + j] = x0 + w1 * x1 + w2 * x2;
          A[(size_t)(base + 2 * stride) * 3 + j] = x0 + w2 * x1 + w1 * x2;
        }
      }
      stride *= 3;
    }
  }
  static inline int t_index(T32 t, int r) { int idx = 0, p = 1; for (int k = 0; k < r; k++) { idx += t.get(k) * p; p *= 3; } return idx; }
  static inline T32 t_from_index(int idx, int r) { T32 t; for (int k = 0; k < r; k++) { t.set(k, idx % 3); idx /= 3; } return t; }

  // ------------------------------------------------------------ plain measurement of functionals
  // F: functionals on packed sigma. Returns outcome values and probability. Projects Q.
  void measure_plain(const std::vector<T32>& F, Rng& rng, std::vector<int>& out, double& prob) {
    used();
    int nf = (int)F.size();
    out.assign(nf, 0);
    // fast path: one common key
    bool single = true;
    u64 key0 = pool[ids[0]].empty() ? 0 : pool[ids[0]][0].key;
    for (int d : ids) { if (pool[d].size() != 1 || pool[d][0].key != key0) { single = false; break; } }
    if (single) {
      T32 sig = T32::from_key(key0);
      for (int i = 0; i < nf; i++) out[i] = t_dot(F[i], sig);
      prob = 1.0;
      return;
    }
    std::map<std::vector<uint8_t>, double> P;
    std::vector<uint8_t> o(nf);
    double tot = 0;
    for (size_t ii = 0; ii < ids.size(); ii++) {
      for (auto& e : pool[ids[ii]]) {
        T32 sig = T32::from_key(e.key);
        for (int i = 0; i < nf; i++) o[i] = (uint8_t)t_dot(F[i], sig);
        double p = mult[ii] * norm2e(e);
        P[o] += p; tot += p;
      }
    }
    double u = rng.unif() * tot, acc = 0;
    const std::vector<uint8_t>* pick = nullptr;
    double pp = 0;
    for (auto& kv : P) { acc += kv.second; pick = &kv.first; pp = kv.second; if (u < acc) break; }
    std::vector<uint8_t> chosen = *pick;
    prob = pp / tot;
    for (int i = 0; i < nf; i++) out[i] = chosen[i];
    double scale = std::sqrt(tot / pp);
    for (int d : ids) {
      Dict nd;
      for (auto& e : pool[d]) {
        T32 sig = T32::from_key(e.key);
        bool ok = true;
        for (int i = 0; i < nf && ok; i++) ok = (t_dot(F[i], sig) == chosen[i]);
        if (ok) { Entry x = e; for (int j = 0; j < 3; j++) x.psi[j] *= scale; nd.push_back(x); }
      }
      pool[d].swap(nd);
    }
    clear_cl_cache();
  }

  // ------------------------------------------------------------ lazy C_B resolution by the coset method
  std::map<u32, CosetB> coset_cache;
  const CosetB& coset_of(u32 B) {
    auto it = coset_cache.find(B);
    if (it != coset_cache.end()) return it->second;
    if (coset_cache.size() > 4096) coset_cache.clear();
    CosetB cb;
    cb.build(*C, B);
    return coset_cache.emplace(B, std::move(cb)).first->second;
  }

  // Contribution of one class entry to the outcome class T: E_sigma^B Pi_tau C_B |code psi>, written as an Entry
  // of class T (zero vector if tau is not reachable or not valid).
  bool coset_contrib(const CosetB& cb, const Entry& e, T32 T, Entry& out) const {
    const CatCode& c = *C;
    T32 sig = T32::from_key(e.key);
    T32 aB = t_negmask(c.repx(c.sig_x(sig)), cb.B), bB = t_negmask(c.repz(c.sig_z(sig)), cb.B);
    T32 synB = c.synd(aB, bB);
    T32 tau = t_sub(T, synB);
    T32 tx = c.sig_x(tau), tz = c.sig_z(tau);
    std::vector<int> rx(c.rZ), rz(c.rX), a0, b0;
    for (int i = 0; i < c.rZ; i++) rx[i] = tx.get(i);
    for (int i = 0; i < c.rX; i++) rz[i] = tz.get(i);
    if (!cb.solZ.solve(rx, a0) || !cb.solX.solve(rz, b0)) return false;
    if (!cb.valid(a0, b0)) return false;
    int mu = cb.hasLX ? CosetB::dotv(cb.LX, b0) : 0;
    int nu = cb.hasLZ ? CosetB::dotv(a0, cb.LZ) : 0;
    cplx v[3];
    cb.applyN(mu, nu, e.psi, v);
    double sc = std::exp(-cb.k * std::log(3.0) + cb.logS);
    cplx ph = wpow(2 * CosetB::dotv(a0, b0)) * sc;
    out.key = 0;
    for (int j = 0; j < 3; j++) out.psi[j] = v[j] * ph;
    T32 A0 = cb.embed(a0), B0 = cb.embed(b0);
    pauli_entry(out, A0, B0, c.synd(A0, B0));
    pauli_entry(out, aB, bB, synB);
    return true;
  }

  // Full syndrome measurement on C_B Q (B = lazyB). Projects every dict on the sampled class T. Returns P(T).
  bool resolve_lazy_full(Rng& rng, T32& Tout, double& prob, std::string& why) {
    const CatCode& c = *C;
    u32 B = lazyB;
    int kB = __builtin_popcount(B);
    if (2 * kB > c.n) { cl_all(); B = ~B & c.allmask; kB = c.n - kB; }
    lazyB = 0;
    if (kB == 0) {   // nothing pending (B was everything): plain full measurement
      std::vector<T32> F;
      for (int i = 0; i < c.rZ + c.rX; i++) { T32 f; f.set(i, 1); F.push_back(f); }
      std::vector<int> out;
      measure_plain(F, rng, out, prob);
      T32 T;
      for (int i = 0; i < c.rZ + c.rX; i++) T.set(i, out[i]);
      Tout = T;
      return true;
    }
    const CosetB& cb = coset_of(B);
    used();
    size_t nmax = 1;
    double tot = 0;
    std::vector<double> cum;
    std::vector<std::pair<int, int>> who;
    for (size_t ii = 0; ii < ids.size(); ii++) {
      nmax = std::max(nmax, pool[ids[ii]].size());
      for (int k = 0; k < (int)pool[ids[ii]].size(); k++) {
        tot += mult[ii] * norm2e(pool[ids[ii]][k]);
        cum.push_back(tot);
        who.push_back({(int)ii, k});
      }
    }
    std::vector<Entry> sums(ids.size());
    for (int iter = 0; iter < 100000; iter++) {
      // proposal: an entry, then its own outcome distribution
      double u = rng.unif() * tot;
      size_t w = std::upper_bound(cum.begin(), cum.end(), u) - cum.begin();
      if (w >= who.size()) w = who.size() - 1;
      const Entry& e = pool[ids[who[w].first]][who[w].second];
      int nmu = cb.hasLX ? 3 : 1, nnu = cb.hasLZ ? 3 : 1;
      double wt[9], wtot = 0;
      for (int mu = 0; mu < nmu; mu++)
        for (int nu = 0; nu < nnu; nu++) {
          cplx v[3];
          cb.applyN(mu, nu, e.psi, v);
          wt[mu * 3 + nu] = std::norm(v[0]) + std::norm(v[1]) + std::norm(v[2]);
          wtot += wt[mu * 3 + nu];
        }
      double u2 = rng.unif() * wtot, acc = 0;
      int pmu = 0, pnu = 0;
      for (int mu = 0; mu < nmu; mu++)
        for (int nu = 0; nu < nnu; nu++) {
          if (wt[mu * 3 + nu] <= 0) continue;
          acc += wt[mu * 3 + nu]; pmu = mu; pnu = nu;
          if (u2 < acc) goto picked;
        }
    picked:
      std::vector<int> rhsA(cb.consA.size(), 0), rhsB(cb.consB.size(), 0), a0, b0;
      if (cb.hasLZ) rhsA.back() = pnu;
      if (cb.hasLX) rhsB.back() = pmu;
      if (!z3_solve(cb.consA, rhsA, cb.k, &rng, a0) || !z3_solve(cb.consB, rhsB, cb.k, &rng, b0)) {
        why = "coset method: inconsistent constraints";
        return false;
      }
      T32 A0 = cb.embed(a0), B0 = cb.embed(b0);
      T32 sig = T32::from_key(e.key);
      T32 aB = t_negmask(c.repx(c.sig_x(sig)), B), bB = t_negmask(c.repz(c.sig_z(sig)), B);
      T32 T = t_add(c.synd(aB, bB), c.synd(A0, B0));
      // exact target and proposal weights of T
      double p = 0, q = 0;
      for (size_t ii = 0; ii < ids.size(); ii++) {
        Entry s; s.key = T.key(); s.psi[0] = s.psi[1] = s.psi[2] = 0;
        for (const Entry& e2 : pool[ids[ii]]) {
          Entry ct;
          if (!coset_contrib(cb, e2, T, ct)) continue;
          if (ct.key != T.key()) FAIL("coset method: contribution in the wrong class");
          q += mult[ii] * norm2e(ct);
          for (int j = 0; j < 3; j++) s.psi[j] += ct.psi[j];
        }
        p += mult[ii] * norm2e(s);
        sums[ii] = s;
      }
      if (nmax > 1) {
        st.rejections++;
        if (rng.unif() * (double)nmax * q > p) continue;
      }
      prob = p / tot;
      double scale = std::sqrt(tot / p);
      for (size_t ii = 0; ii < ids.size(); ii++) {
        Dict nd;
        if (norm2e(sums[ii]) > 1e-300) {
          Entry x = sums[ii];
          for (int j = 0; j < 3; j++) x.psi[j] *= scale;
          nd.push_back(x);
        }
        pool[ids[ii]].swap(nd);
      }
      clear_cl_cache();
      st.lazy_resolved++;
      Tout = T;
      return true;
    }
    why = "coset method: too many rejections";
    return false;
  }

  // ------------------------------------------------------------ lazy C_B resolution, Z basis
  // Measures the Z-type functionals Fz (support in the sigma_x part) on C_B Q, leaves lazyB = 0.
  bool resolve_lazy_z(const std::vector<T32>& Fz, Rng& rng, std::vector<int>& out, double& prob, std::string& why,
                      long long max_work) {
    const CatCode& c = *C;
    u32 B = lazyB;
    int rX = c.rX;
    long long NX = 1;
    for (int i = 0; i < rX; i++) NX *= 3;
    used();
    // count cosets
    long long work = 0;
    std::vector<std::vector<std::pair<u32, std::vector<int>>>> cosets(ids.size());   // per id: (sx key, entry idx)
    for (size_t ii = 0; ii < ids.size(); ii++) {
      std::map<u64, std::vector<int>> g;
      Dict& d = pool[ids[ii]];
      for (int k = 0; k < (int)d.size(); k++) {
        T32 sx = c.sig_x(T32::from_key(d[k].key));
        g[sx.key()].push_back(k);
      }
      for (auto& kv : g) cosets[ii].push_back({0u, kv.second});
      work += (long long)g.size() * NX * 3 * (rX + c.rZ + 4);
    }
    if (work > max_work) { why = "lazy C_B resolution too large (Z basis)"; return false; }
    int nf = (int)Fz.size();
    struct SItem { int ii; T32 s2; T32 sx2; cplx amp; };
    std::vector<SItem> items;
    std::map<std::vector<uint8_t>, double> P;
    std::vector<uint8_t> o(nf);
    std::vector<cplx> A;
    std::vector<T32> gx(NX);
    for (long long ci = 0; ci < NX; ci++) gx[ci] = c.fromX(t_from_index((int)ci, rX));
    double invs = std::pow(3.0, -0.5 * rX);
    double tot = 0;
    for (size_t ii = 0; ii < ids.size(); ii++) {
      Dict& d = pool[ids[ii]];
      for (auto& cs : cosets[ii]) {
        T32 sx = c.sig_x(T32::from_key(d[cs.second[0]].key));
        A.assign((size_t)NX * 3, cplx(0, 0));
        for (int k : cs.second) {
          T32 sz = c.sig_z(T32::from_key(d[k].key));
          int beta = t_dot(c.repz(sz), c.xL);
          int idx = t_index(sz, rX);
          for (int j = 0; j < 3; j++) A[(size_t)idx * 3 + j] += d[k].psi[j] * wpow(j * beta);
        }
        fft3(A, rX, +1);
        T32 as = c.repx(sx);
        for (long long ci = 0; ci < NX; ci++) {
          for (int j = 0; j < 3; j++) {
            cplx amp = A[(size_t)ci * 3 + j] * invs;
            double nn = std::norm(amp);
            if (nn < 1e-300) continue;
            T32 s = t_add(t_add(as, gx[ci]), t_mul(c.xL, j));
            T32 s2 = t_add(s, t_restrict(s, B));
            T32 sx2 = c.synx(s2);
            for (int i = 0; i < nf; i++) o[i] = (uint8_t)t_dot(Fz[i], sx2);
            double p = mult[ii] * nn;
            P[o] += p; tot += p;
            items.push_back({(int)ii, s2, sx2, amp});
          }
        }
      }
    }
    st.string_items += items.size();
    // drop numerically-zero outcomes before sampling
    double u = rng.unif() * tot, acc = 0;
    const std::vector<uint8_t>* pick = nullptr;
    double pp = 0;
    for (auto& kv : P) {
      if (kv.second < 1e-24 * tot) continue;
      acc += kv.second; pick = &kv.first; pp = kv.second;
      if (u < acc) break;
    }
    std::vector<uint8_t> chosen = *pick;
    prob = pp / tot;
    out.assign(nf, 0);
    for (int i = 0; i < nf; i++) out[i] = chosen[i];
    double scale = std::sqrt(tot / pp);
    // rebuild dicts
    std::vector<Dict> nds(ids.size());
    std::vector<std::map<u64, std::vector<int>>> byx(ids.size());
    for (int k = 0; k < (int)items.size(); k++) {
      auto& it = items[k];
      bool ok = true;
      for (int i = 0; i < nf && ok; i++) ok = (t_dot(Fz[i], it.sx2) == chosen[i]);
      if (ok) byx[it.ii][it.sx2.key()].push_back(k);
    }
    for (size_t ii = 0; ii < ids.size(); ii++) {
      Accum accm;
      for (auto& kv : byx[ii]) {
        T32 sx2 = T32::from_key(kv.first);
        T32 as2 = c.repx(sx2);
        A.assign((size_t)NX * 3, cplx(0, 0));
        for (int k : kv.second) {
          T32 y = t_sub(items[k].s2, as2);
          int j2 = t_dot(y, c.zL);
          T32 v = t_sub(y, t_mul(c.xL, j2));
          T32 c2 = c.coordX(v);
          A[(size_t)t_index(c2, rX) * 3 + j2] += items[k].amp;
        }
        fft3(A, rX, -1);
        for (long long si = 0; si < NX; si++) {
          T32 sz = t_from_index((int)si, rX);
          int beta = t_dot(c.repz(sz), c.xL);
          cplx psi[3];
          double nn = 0;
          for (int j = 0; j < 3; j++) { psi[j] = A[(size_t)si * 3 + j] * invs * wpow(-j * beta) * scale; nn += std::norm(psi[j]); }
          if (nn < 1e-300) continue;
          accm.add(c.pack(sx2, sz).key(), psi, 1.0);
        }
      }
      nds[ii] = accm.take();
    }
    for (size_t ii = 0; ii < ids.size(); ii++) pool[ids[ii]].swap(nds[ii]);
    lazyB = 0;
    clear_cl_cache();
    st.lazy_resolved++;
    return true;
  }

  // measure functionals on the true state (handles lazy C_B). Returns false if unsupported.
  bool measure(const std::vector<T32>& F, Rng& rng, std::vector<int>& out, double& prob, std::string& why,
               long long max_work, bool full_ahead = false) {
    if (!lazyB) { measure_plain(F, rng, out, prob); return true; }
    if (full_ahead) {
      // the linked measurements from here to the next Q event determine the full syndrome: coset method
      T32 T;
      double pT;
      if (!resolve_lazy_full(rng, T, pT, why)) return false;
      measure_plain(F, rng, out, prob);
      prob = pT;          // joint probability of the window (the caller reports it)
      return true;
    }
    {
      // window not full: small sets are expanded into Paulis, larger ones go through the string method
      int k = __builtin_popcount(lazyB), kc = C->n - k;
      if (std::min(k, kc) <= expand_fallback) { maybe_expand(expand_fallback); measure_plain(F, rng, out, prob); return true; }
    }
    std::vector<int> zi, xi;
    for (int i = 0; i < (int)F.size(); i++) {
      if ((F[i].supp() & C->szmask) == 0) zi.push_back(i); else xi.push_back(i);
    }
    if (zi.empty()) {
      // X-type only: expand when the cost is acceptable
      int k = __builtin_popcount(lazyB), kc = C->n - k;
      int m = std::min(k, kc);
      used();
      double entries = 0;
      for (int d : ids) entries += (double)pool[d].size();
      if (m <= 6 && std::pow(9.0, m) * entries * 50 <= (double)max_work) {
        maybe_expand(6); measure_plain(F, rng, out, prob); return true;
      }
      why = "X-type-only measurement with a large pending C_B";
      return false;
    }
    std::vector<T32> Fz, Fx;
    for (int i : zi) Fz.push_back(F[i]);
    for (int i : xi) Fx.push_back(F[i]);
    std::vector<int> oz, ox;
    double pz = 1, px = 1;
    if (!resolve_lazy_z(Fz, rng, oz, pz, why, max_work)) return false;
    if (!Fx.empty()) measure_plain(Fx, rng, ox, px);
    out.assign(F.size(), 0);
    for (size_t i = 0; i < zi.size(); i++) out[zi[i]] = oz[i];
    for (size_t i = 0; i < xi.size(); i++) out[xi[i]] = ox[i];
    prob = pz * px;
    return true;
  }

  // ------------------------------------------------------------ OUTX (spec 4.3.6)
  // returns the ideal outcome s and its probability
  int outx(u32 mask, Rng& rng, double& prob) {
    if (!mask) { prob = 1; return 0; }
    gc();
    size_t P = pool.size();
    // <S> = sum_v <phi_{v^mask}|phi_v>, with a flat cache over dictionary pairs
    std::vector<cplx> ipc;
    std::vector<char> have;
    std::unordered_map<u64, cplx> ipm;
    bool flat = P * P <= (1u << 22);
    if (flat) { ipc.assign(P * P, 0); have.assign(P * P, 0); }
    cplx S = 0;
    bool same = true;
    for (int v = 0; v < NB; v++) {
      int d1 = bd[v ^ mask], d2 = bd[v];
      if (d1 != d2) same = false;
      if (flat) {
        size_t key = (size_t)d1 * P + d2;
        if (!have[key]) { ipc[key] = inner(pool[d1], pool[d2]); have[key] = 1; }
        S += ipc[key];
      } else {
        u64 key = ((u64)d1 << 32) | (u32)d2;
        auto it = ipm.find(key);
        if (it == ipm.end()) it = ipm.emplace(key, inner(pool[d1], pool[d2])).first;
        S += it->second;
      }
    }
    double s_re = S.real();
    double tot = total_norm2();
    s_re /= tot;
    double p0 = 0.5 * (1 + s_re);
    if (p0 < 0) p0 = 0;
    if (p0 > 1) p0 = 1;
    int s = (rng.unif() < p0) ? 0 : 1;
    prob = s == 0 ? p0 : 1 - p0;
    if (same && std::fabs(s_re - 1) < 1e-13) { prob = 1; return 0; }
    double sg = s ? -1.0 : 1.0;
    double scale = 0.5 / std::sqrt(prob);
    std::unordered_map<u64, int> made;
    std::vector<int> nbd(NB);
    for (int v = 0; v < NB; v++) {
      int d1 = bd[v], d2 = bd[v ^ mask];
      u64 key = ((u64)d1 << 32) | (u32)d2;
      auto it = made.find(key);
      if (it != made.end()) { nbd[v] = it->second; continue; }
      Accum acc;
      for (auto& e : pool[d1]) acc.add(e.key, e.psi, cplx(scale, 0));
      for (auto& e : pool[d2]) acc.add(e.key, e.psi, cplx(sg * scale, 0));
      int id = new_dict(acc.take(1e-28));
      made.emplace(key, id);
      nbd[v] = id;
    }
    bd.swap(nbd);
    gc();
    return s;
  }

  static cplx inner(const Dict& d1, const Dict& d2) {   // <d1|d2>
    cplx s = 0;
    if (d1.size() * d2.size() <= 64) {
      for (auto& a : d1) for (auto& b : d2) if (a.key == b.key)
        for (int j = 0; j < 3; j++) s += std::conj(a.psi[j]) * b.psi[j];
      return s;
    }
    std::unordered_map<u64, int> idx;
    for (int k = 0; k < (int)d1.size(); k++) idx[d1[k].key] = k;
    for (auto& b : d2) {
      auto it = idx.find(b.key);
      if (it == idx.end()) continue;
      const Entry& a = d1[it->second];
      for (int j = 0; j < 3; j++) s += std::conj(a.psi[j]) * b.psi[j];
    }
    return s;
  }

  // ------------------------------------------------------------ final check (spec 4.3.7)
  // amplitude <omega^m | E_sigma |code psi> for the X-basis string m
  inline cplx xamp(const Entry& e, T32 m) const {
    const CatCode& c = *C;
    T32 sig = T32::from_key(e.key);
    T32 as = c.repx(c.sig_x(sig)), bs = c.repz(c.sig_z(sig));
    T32 m0 = t_sub(m, bs);
    if (!c.synz(m0).zero()) return 0;
    int lam = t_dot(m0, c.xL);
    cplx pt = 0;
    for (int j = 0; j < 3; j++) pt += e.psi[j] * wpow(-j * lam);
    return std::exp(c.logK) * wpow(-t_dot(as, m)) * pt;
  }
  cplx gamma_dict(const Dict& d, T32 m) const {
    cplx g = 0;
    for (auto& e : d) g += xamp(e, m);
    return g;
  }

  struct FinalResult {
    T32 m_true;          // ideal TMX string (code order)
    double Pm = 0;       // probability of m
    u32 u = 0;           // coset representative (u_0 = 0)
    double Pu = 0;       // probability of the coset given m
    cplx psi_out[2];
  };

  bool final_check(Rng& rng, FinalResult& R, std::string& why, long long max_work) {
    const CatCode& c = *C;
    used();
    double tot = 0;
    for (size_t ii = 0; ii < ids.size(); ii++) tot += mult[ii] * norm2d(pool[ids[ii]]);
    bool single = true;
    for (int d : ids) if (pool[d].size() != 1) { single = false; break; }
    T32 m;
    double Pm = 0;
    int rZ = c.rZ;
    if (single) {
      // P(sz, lam) = sum_d mult [sz_d = sz] |psi~_d(lam)|^2 / 3
      std::map<std::pair<u64, int>, double> P;
      for (size_t ii = 0; ii < ids.size(); ii++) {
        const Entry& e = pool[ids[ii]][0];
        T32 sz = c.sig_z(T32::from_key(e.key));
        for (int lam = 0; lam < 3; lam++) {
          cplx pt = 0;
          for (int j = 0; j < 3; j++) pt += e.psi[j] * wpow(-j * lam);
          P[{sz.key(), lam}] += mult[ii] * std::norm(pt) / 3.0;
        }
      }
      double u = rng.unif() * tot, acc = 0;
      std::pair<u64, int> pick{0, 0};
      double pp = 0;
      for (auto& kv : P) {
        if (kv.second < 1e-24 * tot) continue;
        acc += kv.second; pick = kv.first; pp = kv.second;
        if (u < acc) break;
      }
      T32 sz = T32::from_key(pick.first);
      int lam = pick.second;
      T32 dco;
      for (int k = 0; k < rZ; k++) dco.set(k, (int)rng.below(3));
      m = t_add(t_add(c.repz(sz), c.fromZ(dco)), t_mul(c.zL, lam));
      Pm = pp / tot * std::pow(3.0, -rZ);
    } else {
      // hierarchical exact sampling. P(sz, lam) = sum_classes |psi~(lam)|^2 / 3 (no interference between
      // classes at this level, by Parseval over d); then P(d | sz, lam) ∝ sum_dicts |sum_sx w^{-d.sx} g(sx)|^2
      // with g(sx) = w^{-a(sx).b(sz) - lam a(sx).zL} psi~_(sx,sz)(lam), m = b(sz) + sum_k d_k HZ'_k + lam zL.
      std::map<std::pair<u64, int>, double> P;
      for (size_t ii = 0; ii < ids.size(); ii++) {
        for (const Entry& e : pool[ids[ii]]) {
          T32 sz = c.sig_z(T32::from_key(e.key));
          for (int lam = 0; lam < 3; lam++) {
            cplx pt = 0;
            for (int j = 0; j < 3; j++) pt += e.psi[j] * wpow(-j * lam);
            P[{sz.key(), lam}] += mult[ii] * std::norm(pt) / 3.0;
          }
        }
      }
      double u = rng.unif() * tot, acc = 0;
      std::pair<u64, int> pick{0, 0};
      double pp = 0;
      for (auto& kv : P) {
        if (kv.second < 1e-24 * tot) continue;
        acc += kv.second; pick = kv.first; pp = kv.second;
        if (u < acc) break;
      }
      T32 sz = T32::from_key(pick.first);
      int lam = pick.second;
      T32 bz = c.repz(sz);
      // entries of this sigma_z coset: (dict index, sigma_x, g)
      struct GE { int ii; T32 sx; cplx g; };
      std::vector<GE> ges;
      for (size_t ii = 0; ii < ids.size(); ii++) {
        for (const Entry& e : pool[ids[ii]]) {
          T32 sig = T32::from_key(e.key);
          if (c.sig_z(sig) != sz) continue;
          T32 sx = c.sig_x(sig);
          T32 as = c.repx(sx);
          cplx pt = 0;
          for (int j = 0; j < 3; j++) pt += e.psi[j] * wpow(-j * lam);
          int ph = -t_dot(as, bz) - lam * t_dot(as, c.zL);
          ges.push_back({(int)ii, sx, pt * wpow(ph)});
        }
      }
      // |amp_v(d)|^2 depends on d only through d.(sx_e - sx_0): RREF basis of the differences
      std::vector<std::vector<int>> rows;
      T32 sx0 = ges[0].sx;
      for (auto& ge : ges) {
        T32 dl = t_sub(ge.sx, sx0);
        if (dl.zero()) continue;
        std::vector<int> r(rZ);
        for (int k = 0; k < rZ; k++) r[k] = dl.get(k);
        rows.push_back(r);
      }
      std::vector<int> piv;
      std::vector<std::vector<int>> basis = rows.empty() ? rows : rref3(rows, rZ, piv);
      int sdim = (int)basis.size();
      long long NY = 1;
      for (int k = 0; k < sdim; k++) NY *= 3;
      if ((double)NY * (double)ges.size() > (double)max_work) { why = "final check: span of syndrome differences too large"; return false; }
      std::vector<T32> cco(ges.size());           // coordinates of sx_e - sx_0 in the basis
      for (size_t k = 0; k < ges.size(); k++) {
        T32 dl = t_sub(ges[k].sx, sx0), cv;
        for (int i = 0; i < sdim; i++) cv.set(i, dl.get(piv[i]));
        cco[k] = cv;
      }
      std::vector<double> Py(NY, 0.0);
      std::vector<cplx> amp(ids.size());
      for (long long yi = 0; yi < NY; yi++) {
        T32 y = t_from_index((int)yi, sdim);
        std::fill(amp.begin(), amp.end(), cplx(0, 0));
        for (size_t k = 0; k < ges.size(); k++) amp[ges[k].ii] += wpow(-t_dot(y, cco[k])) * ges[k].g;
        double pv = 0;
        for (size_t ii = 0; ii < ids.size(); ii++) pv += mult[ii] * std::norm(amp[ii]);
        Py[yi] = pv;
      }
      double Pt = 0;
      for (long long yi = 0; yi < NY; yi++) Pt += Py[yi];
      double u2 = rng.unif() * Pt, acc2 = 0;
      long long ypick = 0;
      for (long long yi = 0; yi < NY; yi++) {
        if (Py[yi] <= 0) continue;
        acc2 += Py[yi]; ypick = yi;
        if (u2 < acc2) break;
      }
      // d uniform with d.basis_i = y_i: free coordinates uniform, pivot coordinates solved
      T32 y = t_from_index((int)ypick, sdim);
      std::vector<int> d(rZ, 0);
      std::vector<char> ispiv(rZ, 0);
      for (int i = 0; i < sdim; i++) ispiv[piv[i]] = 1;
      for (int k = 0; k < rZ; k++) if (!ispiv[k]) d[k] = (int)rng.below(3);
      for (int i = 0; i < sdim; i++) {
        int v = y.get(i);
        for (int k = 0; k < rZ; k++) if (!ispiv[k]) v -= d[k] * basis[i][k];
        d[piv[i]] = mod3(v);
      }
      T32 dv;
      for (int k = 0; k < rZ; k++) dv.set(k, d[k]);
      m = t_add(t_add(bz, c.fromZ(dv)), t_mul(c.zL, lam));
      Pm = pp / tot * (Py[ypick] / Pt) * std::pow(3.0, -(rZ - sdim));
    }
    R.m_true = lazyB ? t_negmask(m, lazyB) : m;
    R.Pm = Pm;
    // gamma per branch, Walsh transform
    std::vector<cplx> gd(pool.size(), cplx(0, 0));
    for (int d : ids) gd[d] = gamma_dict(pool[d], m);
    std::vector<cplx> g(NB);
    for (int v = 0; v < NB; v++) g[v] = gd[bd[v]];
    for (int h = 1; h < NB; h <<= 1)
      for (int i = 0; i < NB; i += 2 * h)
        for (int j = i; j < i + h; j++) { cplx x = g[j], y = g[j + h]; g[j] = x + y; g[j + h] = x - y; }
    double sc = 1.0 / NB;
    for (int v = 0; v < NB; v++) g[v] *= sc;
    u32 ones = (u32)NB - 1;
    double Wt = 0;
    std::vector<double> W(NB, 0);
    for (int uu = 0; uu < NB; uu++) {
      if (uu & 1) continue;
      W[uu] = std::norm(g[uu]) + std::norm(g[uu ^ ones]);
      Wt += W[uu];
    }
    if (NB == 1) { W[0] = std::norm(g[0]); Wt = W[0]; }
    double u = rng.unif() * Wt, acc = 0;
    int pick = 0;
    for (int uu = 0; uu < NB; uu++) {
      if (W[uu] <= 0) continue;
      acc += W[uu]; pick = uu;
      if (u < acc) break;
    }
    R.u = (u32)pick;
    R.Pu = W[pick] / Wt;
    cplx g0 = g[pick], g1 = (NB == 1) ? cplx(0, 0) : g[pick ^ ones];
    double nn = std::sqrt(std::norm(g0) + std::norm(g1));
    R.psi_out[0] = g0 / nn;
    R.psi_out[1] = g1 / nn;
    if (NB == 1) {
      // w = 1 is a single column qubit: Zbar = Z on it, branches v = 0, 1 (NB = 2). NB == 1 means w = 0.
    }
    active = false;
    return true;
  }
};
