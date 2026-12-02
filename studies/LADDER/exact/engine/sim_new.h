// sim.h : shot execution (frames, records, Q events, decoders, offline blocks, detectors)
#pragma once
#include "circuit.h"
#include <cstdarg>

enum Status { ST_ACCEPTED = 0, ST_COMPLETED = 1, ST_ABORTED = 2, ST_UNSUPPORTED = 3, ST_OFFLINE_FAIL = 4 };
static const char* STATUS_NAME[] = {"accepted", "completed", "aborted", "unsupported", "offline_fail"};

struct Fault {
  int loc;
  int p[4];
  bool forced;       // Pauli given (trace/single) or sampled (direct/strat)
  int attempt;       // for block locations: attempt number (trace); 0 = any
};

struct Tracer {
  FILE* f = nullptr;
  int seq = 0;
};

struct Sim {
  const Circuit& C;
  Rng rng;
  QState Q;
  int lazy_min = 0;
  long long max_work = 200000000LL;
  bool abort_on_ps = false;
  bool full_from_start = false;
  Tracer* tr = nullptr;
  // shot state
  std::vector<uint8_t> qx, qz, tx, tz;
  std::vector<uint8_t> rec, rec_ideal;
  std::vector<int> group_stamp;
  std::vector<std::vector<int>> group_vals;
  int stamp = 0;
  int open_group = -1, open_group_left = 0;
  // layers (main session: several CC layers may be open at once, pipelined layers; per catalyst qutrit the layers
  // must arrive in opening order, and they close in opening order)
  struct OpenLayer { int r = -1; u32 targeted = 0, X1 = 0; T32 pend_a, pend_b; };
  static const int MAXOPEN = 8;
  OpenLayer lay[MAXOPEN];
  int nopen = 0;
  bool layer_open = false;          // nopen > 0
  // faults
  std::vector<Fault> faults;      // main faults, sorted by loc
  size_t fi = 0;
  std::vector<Fault> trace_faults_all;   // all trace faults (incl. blocks)
  int mode_sample = 0;           // 0 = none (noiseless), 1 = direct sampling, 2 = given list (trace/strat/single)
  // outputs
  Status status;
  int abort_tick = -1;
  std::vector<int> fired_dets;
  bool final_done = false;
  T32 final_rec;
  cplx psi_out[2];
  int lam = -1;
  bool final_syn_zero = false;
  std::string why;
  int nfired = 0;
  bool dirty = false;
  bool any_det = false;
  double Fstrict = -1;
  u64 offline_attempts = 0;
  // counters (aggregate)
  u64 n_lut_miss = 0;
  // per-shot qubit-side decoder flips: (decoder id, qubits flipped)
  std::vector<std::pair<int, std::vector<int>>> rt_flips;
  bool record_rt = false;
  // LADDER exact (private copy): path probability and hash of the engine's random choices, footprint of Q events
  double logP = 0;
  u64 phash = 1469598103934665603ULL;
  bool foot = false;
  std::string footstr;
  std::vector<int> fired_vals;
  int cur_tick = 0;
  // tl2s early abort (LADDER exact): det -> catalyst series id (-1 none); a shot aborts when a series fires twice
  std::vector<int> det_series;
  std::vector<int> series_cnt;
  bool abort_tl2 = false;
  void choice(double p, u64 v) { logP += std::log(p > 0 ? p : 1e-300); phash = (phash ^ (v + 0x9e3779b97f4a7c15ULL)) * 1099511628211ULL; }

  explicit Sim(const Circuit& c, u64 seed) : C(c), rng(seed) {
    qx.assign(C.nq, 0); qz.assign(C.nq, 0); tx.assign(C.nt, 0); tz.assign(C.nt, 0);
    rec.assign(C.nrec, 0); rec_ideal.assign(C.nrec, 0);
    group_stamp.assign(C.groups.size(), -1);
    group_vals.assign(C.groups.size(), {});
    if (C.has_cat) Q.setup(&C.code, C.w);
  }

  // ------------------------------------------------------------------ helpers
  void trace(const char* fmt, ...) __attribute__((format(printf, 2, 3))) {
    if (!tr) return;
    va_list ap;
    va_start(ap, fmt);
    vfprintf(tr->f, fmt, ap);
    va_end(ap);
  }

  void reset_shot() {
    std::fill(qx.begin(), qx.end(), 0); std::fill(qz.begin(), qz.end(), 0);
    std::fill(tx.begin(), tx.end(), 0); std::fill(tz.begin(), tz.end(), 0);
    std::fill(rec.begin(), rec.end(), 0);
    if (tr) std::fill(rec_ideal.begin(), rec_ideal.end(), 0);
    stamp++;
    open_group = -1; open_group_left = 0;
    win_until = -1;
    layer_open = false; nopen = 0;
    if (C.has_cat) { Q.lazy_min = lazy_min; Q.reset(C.init_kind); }
    status = ST_COMPLETED; abort_tick = -1; fired_dets.clear();
    final_done = false; lam = -1; final_syn_zero = false; why.clear();
    psi_out[0] = psi_out[1] = 0;
    fi = 0; nfired = 0; dirty = false; any_det = false; Fstrict = -1;
    rt_flips.clear();
    logP = 0; phash = 1469598103934665603ULL; footstr.clear(); fired_vals.clear(); rec_flips.clear();
    if (abort_tl2) std::fill(series_cnt.begin(), series_cnt.end(), 0);
  }

  inline T32 cat_frame_x() const { T32 a; for (int i = 0; i < C.code.n; i++) a.set(i, tx[C.cat_data[i]]); return a; }
  inline T32 cat_frame_z() const { T32 b; for (int i = 0; i < C.code.n; i++) b.set(i, tz[C.cat_data[i]]); return b; }

  void unsupported(const std::string& reason) {
    if (status == ST_UNSUPPORTED) return;
    status = ST_UNSUPPORTED;
    why = reason;
    trace("INFO unsupported %s\n", reason.c_str());
  }

  // ------------------------------------------------------------------ layers
  // close the oldest open layer (it must be complete)
  void close_front_layer() {
    const CatCode& cc = C.code;
    OpenLayer& L = lay[0];
    if (L.targeted != cc.allmask) FAIL("CC layer does not target every catalyst qutrit exactly once");
    int r = L.r;
    trace("INFO layer_close r=%d X1=%s pending_x=%s pending_z=%s\n", r, t_str(T32(L.X1, 0), cc.n).c_str(),
          t_str(L.pend_a, cc.n).c_str(), t_str(L.pend_b, cc.n).c_str());
    // 1. common C_{X1}
    Q.lazyB ^= L.X1;
    // 2. C_L on branches with v_r = 1
    Q.cl_branch(r);
    // 3. pending Paulis: v_r = 0 -> negated on X1; v_r = 1 -> negated on complement of X1
    if (!L.pend_a.zero() || !L.pend_b.zero()) {
      T32 a0 = t_negmask(L.pend_a, L.X1), b0 = t_negmask(L.pend_b, L.X1);
      T32 a1 = t_neg(a0), b1 = t_neg(b0);
      Q.pauli_branch(r, a0, b0, a1, b1);
    }
    Q.maybe_expand();
    Q.gc();
    for (int i = 1; i < nopen; i++) lay[i - 1] = lay[i];
    nopen--;
    layer_open = nopen > 0;
  }

  void close_layer() {          // close every open layer, oldest first
    while (nopen > 0) close_front_layer();
    layer_open = false;
  }

  void q_event_prelude() {
    if (layer_open) close_layer();
    if (open_group >= 0) FAIL("Q event while catalyst group " + C.groups[open_group].name + " is incomplete");
  }

  void fold_frame() {
    T32 a = cat_frame_x(), b = cat_frame_z();
    if (a.zero() && b.zero()) return;
    trace("INFO fold x=%s z=%s\n", t_str(a, C.code.n).c_str(), t_str(b, C.code.n).c_str());
    if (foot) footstr += "F" + std::to_string(cur_tick) + ":" + t_str(a, C.code.n) + ":" + t_str(b, C.code.n) + " ";
    Q.pauli_all(a, b);
    for (int i = 0; i < C.code.n; i++) { tx[C.cat_data[i]] = 0; tz[C.cat_data[i]] = 0; }
  }

  void do_cc(const Ins& in) {
    const CatCode& cc = C.code;
    for (int k = 0; k < in.nt; k += 3) {
      int r = C.tg[in.t0 + k], q = C.tg[in.t0 + k + 1], t = C.tg[in.t0 + k + 2];
      int pos = C.cat_pos[t];
      u32 bit = 1u << pos;
      if (!Q.active) FAIL("CC after the final check");
      int li = -1;
      for (int i = 0; i < nopen; i++) if (lay[i].r == r) { li = i; break; }
      if (li >= 0 && (lay[li].targeted & bit)) {
        // a new layer with the same branch bit while the old one is still open: close everything first
        close_layer();
        li = -1;
      }
      if (li < 0) {
        if (nopen == 0) {
          if (open_group >= 0) FAIL("CC inside an incomplete catalyst group");
          fold_frame();
        }
        if (nopen >= MAXOPEN) FAIL("too many open CC layers");
        li = nopen++;
        lay[li] = OpenLayer();
        lay[li].r = r;
        layer_open = true;
      }
      // per-qutrit order: every older open layer must already have targeted this qutrit
      for (int i = 0; i < li; i++)
        if (!(lay[i].targeted & bit)) FAIL("pipelined CC layers reach a catalyst qutrit out of opening order");
      OpenLayer& L = lay[li];
      if (qx[q]) L.X1 |= bit;
      if (foot && qx[q]) footstr += "C" + std::to_string(cur_tick) + ":" + std::to_string(pos) + ":" + std::to_string(q) + " ";
      if (foot && (tx[t] || tz[t])) footstr += "P" + std::to_string(cur_tick) + ":" + std::to_string(pos) + ":" + std::to_string((int)tx[t]) + std::to_string((int)tz[t]) + " ";
      L.pend_a.set(pos, tx[t]); L.pend_b.set(pos, tz[t]);
      tx[t] = 0; tz[t] = 0;
      L.targeted |= bit;
      while (nopen > 0 && lay[0].targeted == cc.allmask) close_front_layer();
    }
  }

  // ------------------------------------------------------------------ noise
  void apply_fault(const Ins& in, int k, const int* p) {
    int op = in.op;
    if (noise_arity(op) == 1) {
      int v = C.tg[in.t0 + k];
      if (op <= N_QZERR) { qx[v] ^= p[0]; qz[v] ^= p[1]; }
      else { tx[v] = (tx[v] + p[0]) % 3; tz[v] = (tz[v] + p[1]) % 3; }
    } else {
      int a = C.tg[in.t0 + 2 * k], b = C.tg[in.t0 + 2 * k + 1];
      if (op == N_QDEP2) { qx[a] ^= p[0]; qz[a] ^= p[1]; qx[b] ^= p[2]; qz[b] ^= p[3]; }
      else if (op == N_TDEP2) {
        tx[a] = (tx[a] + p[0]) % 3; tz[a] = (tz[a] + p[1]) % 3; tx[b] = (tx[b] + p[2]) % 3; tz[b] = (tz[b] + p[3]) % 3;
      } else { qx[a] ^= p[0]; qz[a] ^= p[1]; tx[b] = (tx[b] + p[2]) % 3; tz[b] = (tz[b] + p[3]) % 3; }
    }
    dirty = true;
  }
  void sample_pauli(int op, int* p) { noise_pauli(op, (int)rng.below((u64)noise_npauli(op)), p); }

  void do_noise(const Ins& in, std::vector<Fault>& fl, size_t& ptr, int attempt) {
    int nl = in.nt / noise_arity(in.op);
    int hi = in.loc0 + nl;
    while (ptr < fl.size() && fl[ptr].loc < hi) {
      Fault& f = fl[ptr];
      if (f.loc >= in.loc0 && (f.attempt == 0 || f.attempt == attempt)) {
        int p[4];
        if (f.forced) { for (int j = 0; j < 4; j++) p[j] = f.p[j]; }
        else { sample_pauli(in.op, p); for (int j = 0; j < 4; j++) f.p[j] = (noise_arity(in.op) == 1 && j >= 2) ? 0 : p[j]; }
        int k = f.loc - in.loc0;
        if (tr) {
          int line = C.loc_line[f.loc];
          int ar = noise_arity(in.op);
          bool off = false;
          {
            int np = noise_npauli(in.op);
            off = true;
            int q[4];
            for (int kk = 0; kk < np; kk++) {
              noise_pauli(in.op, kk, q);
              if (q[0] == p[0] && q[1] == p[1] && (ar == 1 || (q[2] == p[2] && q[3] == p[3]))) off = false;
            }
          }
          if (ar == 1) trace("FAULT loc=%d line=%d target=%d op=%s tick=%d paulis=%d %d%s\n", f.loc, line, k, OPNAMES[in.op], in.tick, p[0], p[1], attempt ? (" attempt=" + std::to_string(attempt)).c_str() : "");
          else trace("FAULT loc=%d line=%d target=%d op=%s tick=%d paulis=%d %d %d %d%s\n", f.loc, line, k, OPNAMES[in.op], in.tick, p[0], p[1], p[2], p[3], attempt ? (" attempt=" + std::to_string(attempt)).c_str() : "");
          if (off) trace("INFO offchannel loc=%d\n", f.loc);
        }
        // a Pauli of all-zero exponents is the identity: still counts as fired for stratified bookkeeping
        apply_fault(in, k, p);
        nfired++;
      }
      ptr++;
    }
  }

  // ------------------------------------------------------------------ expressions and decoders
  int eval_expr(int node, int mod) const {
    const Expr& e = C.exprs[node];
    if (e.t == 'r') return rec[e.rec] % mod;
    if (e.t == 'L') {
      int s = 0;
      for (auto& cl : e.lin) s += cl.first * eval_expr(cl.second, mod);
      s %= mod; if (s < 0) s += mod;
      return s;
    }
    int cnt[3] = {0, 0, 0};
    std::vector<int> vals;
    vals.reserve(e.kids.size());
    for (int k : e.kids) { int v = eval_expr(k, mod); vals.push_back(v); cnt[v]++; }
    int best = 0;
    for (int v = 0; v < mod; v++) best = std::max(best, cnt[v]);
    int ntied = 0, tv = 0;
    for (int v = 0; v < mod; v++) if (cnt[v] == best) { ntied++; tv = v; }
    if (ntied == 1) return tv;
    for (int i = (int)vals.size() - 1; i >= 0; i--) if (cnt[vals[i]] == best) return vals[i];
    return tv;
  }

  void do_rtdec(const Ins& in) {
    const Decoder& D = C.decs[in.aux];
    std::string synstr, corrstr;
    bool applied = false;
    std::vector<int> flipped;
    bool blocked = false;
    for (int e : D.req) if (eval_expr(e, D.kind)) { blocked = true; break; }
    if (blocked) {
      trace("RTDEC id=%d tick=%d kind=%s syndrome=blocked correction=-\n", D.id, in.tick, D.kind == 3 ? "LUT3" : "LUT2");
      return;
    }
    if (D.kind == 3 || D.kind == 2) {
      const Lut& L = C.luts[D.lut];
      int base = D.kind;
      u64 idx = 0, pw = 1;
      for (size_t i = 0; i < D.syn.size(); i++) {
        int s = eval_expr(D.syn[i], base);
        if (tr) synstr += char('0' + s);
        idx += (u64)s * pw; pw *= base;
      }
      const uint8_t* c = nullptr;
      if (L.dense) c = &L.table[idx * L.n];
      else {
        auto it = L.sparse.find(idx);
        if (it != L.sparse.end()) c = it->second.data(); else n_lut_miss++;
      }
      if (c) {
        for (int j = 0; j < L.n; j++) {
          int v = c[j];
          if (!v) continue;
          int t = D.targets[j];
          applied = true;
          if (D.kind == 3) {
            if (L.corrects_z) tz[t] = (tz[t] + v) % 3; else tx[t] = (tx[t] + v) % 3;
            // R12R: log LUT3 corrections of decoders with id >= 900 as 3*t + v (t = qutrit id, v = exponent)
            if (record_rt && D.id >= 900) flipped.push_back(3 * t + v);
            if (tr) corrstr += (corrstr.empty() ? "" : ",") + std::to_string(t) + ":" + std::to_string(L.corrects_z ? 0 : v) + ":" + std::to_string(L.corrects_z ? v : 0);
          } else {
            if (L.corrects_z) qz[t] ^= (v & 1); else qx[t] ^= (v & 1);
            if (record_rt && (v & 1)) flipped.push_back(t);
            if (tr) corrstr += (corrstr.empty() ? "" : ",") + std::to_string(t) + ":" + std::to_string(L.corrects_z ? 0 : 1) + ":" + std::to_string(L.corrects_z ? 1 : 0);
          }
        }
      }
    } else {
      for (auto& B : D.blocks) {
        int n = (int)B.qubits.size();
        std::vector<int> p(n, 0);
        int sum = 0;
        for (int i = 1; i < n; i++) {
          int s = eval_expr(B.checks[i - 1], 2);
          if (tr) synstr += char('0' + s);
          p[i] = p[i - 1] ^ s;
          sum += p[i];
        }
        int flipval = 1;
        if (D.maj && 2 * sum > n) flipval = 0;
        for (int i = 0; i < n; i++) {
          if (p[i] == flipval) {
            int q = B.qubits[i];
            qx[q] ^= 1;
            applied = true;
            if (record_rt) flipped.push_back(q);
            if (tr) corrstr += (corrstr.empty() ? "" : ",") + std::to_string(q) + ":1:0";
          }
        }
        if (tr) synstr += '|';
      }
    }
    if (applied) dirty = true;
    if (foot && applied) footstr += "R" + std::to_string(D.id) + " ";
    if (record_rt && !flipped.empty()) rt_flips.push_back({D.id, flipped});
    trace("RTDEC id=%d tick=%d kind=%s syndrome=%s correction=%s\n", D.id, in.tick,
          D.kind == 3 ? "LUT3" : (D.kind == 2 ? "LUT2" : "REPMAJ"), synstr.empty() ? "-" : synstr.c_str(),
          corrstr.empty() ? "-" : corrstr.c_str());
  }

  // ------------------------------------------------------------------ measurements
  std::vector<std::pair<int, int>> rec_flips;   // LADDER exact: (record, flip) for every record with a frame flip
  void put_rec(int r, int ideal, int flip, int mod, const char* kind, int tick) {
    rec[r] = (uint8_t)((ideal + flip) % mod);
    if (flip % mod) rec_flips.push_back({r, flip % mod});
    if (tr) {
      rec_ideal[r] = (uint8_t)ideal;
      trace("REC %d tick=%d value=%d ideal=%d flip=%d kind=%s\n", r, tick, rec[r], ideal, flip, kind);
    }
  }

  // a pending C_B resolved jointly over a full window: report one CATWIN choice covering every record of it
  bool window_full_here() const {
    if (!Q.lazyB) return false;
    auto it = C.windows.find(cur_pc);
    return it != C.windows.end() && it->second.full;
  }
  void report_window(double pT, int tick) {
    const Window& W = C.windows.at(cur_pc);
    win_until = W.end;
    if (!tr) return;
    double lp = std::log(pT) - (W.nblockZ * (double)C.code.kerZ.size() + W.nblockX * (double)C.code.kerX.size()) * std::log(3.0);
    std::string rs;
    for (size_t i = 0; i < W.recs.size(); i++) rs += (i ? "," : "") + std::to_string(W.recs[i]);
    trace("CHOICE %d kind=CATWIN tick=%d recs=%s P=%s\n", tr->seq++, tick, rs.c_str(), fmt17(std::exp(lp)).c_str());
    trace("INFO CATWIN lazy C_B resolved by the coset method; the window's CAT/CATBLOCK choices are included\n");
  }

  void do_meas(const Ins& in) {
    bool qutrit = in.op == O_TM || in.op == O_TMX;
    bool xb = in.op == O_MX || in.op == O_TMX;
    const Link* L = in.link >= 0 ? &C.links[in.link] : nullptr;
    int mod = qutrit ? 3 : 2;
    if (!L || (L->kind == L_OUTX && (!Q.active || L->mask == 0))) {
      for (int k = 0; k < in.nt; k++) {
        int v = C.tg[in.t0 + k];
        int flip = qutrit ? (xb ? tz[v] : tx[v]) : (xb ? qz[v] : qx[v]);
        put_rec(in.rec0 + k, 0, flip, mod, L ? "OUTX" : "unlinked", in.tick);
      }
      return;
    }
    if (L->kind == L_CAT) {
      int g = L->group;
      if (group_stamp[g] != stamp) {
        q_event_prelude();
        if (!Q.active) FAIL("catalyst group measured after the final check");
        std::vector<int> out;
        double prob;
        std::string why_;
        bool fa = window_full_here();
        if (!Q.measure(C.groups[g].F, rng, out, prob, why_, max_work, fa)) { unsupported(why_); return; }
        if (fa) report_window(prob, in.tick);
        { u64 hv = 7; for (int o : out) hv = hv * 3 + (u64)o; choice(prob, hv); }
        group_vals[g] = out;
        group_stamp[g] = stamp;
        if (tr && cur_pc > win_until) {
          std::string rs, vs;
          for (size_t i = 0; i < out.size(); i++) {
            rs += (i ? "," : "") + std::to_string(C.groups[g].recs[i]);
            vs += (i ? "," : "") + std::to_string(out[i]);
          }
          trace("CHOICE %d kind=CAT tick=%d group=%s recs=%s ideal=%s P=%s\n", tr->seq++, in.tick, C.groups[g].name.c_str(),
                rs.c_str(), vs.c_str(), fmt17(prob).c_str());
        }
        open_group = g;
        open_group_left = (int)C.groups[g].recs.size();
      }
      // find index of this record in the group
      const Group& G = C.groups[g];
      int idx = -1;
      for (size_t i = 0; i < G.recs.size(); i++) if (G.recs[i] == in.rec0) { idx = (int)i; break; }
      int v = C.tg[in.t0];
      int flip = xb ? tz[v] : tx[v];
      put_rec(in.rec0, group_vals[g][idx], flip, 3, "CAT", in.tick);
      if (open_group == g) { open_group_left--; if (open_group_left == 0) open_group = -1; }
      return;
    }
    if (L->kind == L_CATBLOCK) {
      q_event_prelude();
      if (!Q.active) FAIL("CATBLOCK after the final check");
      const CatCode& cc = C.code;
      std::vector<T32> F;
      int r = L->ztype ? cc.rZ : cc.rX;
      for (int i = 0; i < r; i++) {
        T32 f;
        if (L->ztype) f.set(i, 1); else f.set(cc.rZ + i, 1);
        F.push_back(f);
      }
      std::vector<int> out;
      double prob;
      std::string why_;
      bool fa = window_full_here();
      if (!Q.measure(F, rng, out, prob, why_, max_work, fa)) { unsupported(why_); return; }
      if (fa) report_window(prob, in.tick);
      T32 s;
      for (int i = 0; i < r; i++) s.set(i, out[i]);
      const std::vector<T32>& ker = L->ztype ? cc.kerZ : cc.kerX;
      T32 cvec, ccoef;
      for (size_t i = 0; i < ker.size(); i++) {
        int cf = (int)rng.below(3);
        ccoef.set((int)i, cf);
        cvec = t_add(cvec, t_mul(ker[i], cf));
      }
      T32 ideal = L->ztype ? t_add(cc.repx(s), cvec) : t_add(t_neg(cc.repz(s)), cvec);
      choice(prob * std::pow(3.0, -(double)ker.size()), ideal.key());
      if (tr && cur_pc > win_until) {
        double pc = std::pow(3.0, -(double)ker.size());
        trace("CHOICE %d kind=CATBLOCK tick=%d type=%s recs=%d..%d sigma=%s P_sigma=%s coset=%s P_coset=%s P=%s\n",
              tr->seq++, in.tick, L->ztype ? "Z" : "X", in.rec0, in.rec0 + cc.n - 1, t_str(s, r).c_str(),
              fmt17(prob).c_str(), t_str(ccoef, (int)ker.size()).c_str(), fmt17(pc).c_str(), fmt17(prob * pc).c_str());
      }
      for (int k = 0; k < in.nt; k++) {
        int v = C.tg[in.t0 + k];
        int flip = xb ? tz[v] : tx[v];
        put_rec(in.rec0 + k, ideal.get(k), flip, 3, "CATBLOCK", in.tick);
      }
      return;
    }
    if (L->kind == L_OUTX) {
      q_event_prelude();
      double prob;
      int s = Q.outx(L->mask, rng, prob);
      choice(prob, (u64)s + 11);
      trace("CHOICE %d kind=OUTX tick=%d rec=%d mask=%s ideal=%d P=%s\n", tr ? tr->seq++ : 0, in.tick, in.rec0,
            [&]() { std::string m; for (int r = 0; r < C.w; r++) m += char('0' + ((L->mask >> r) & 1)); return m; }().c_str(),
            s, fmt17(prob).c_str());
      int v = C.tg[in.t0];
      int flip = xb ? qz[v] : qx[v];
      put_rec(in.rec0, s, flip, 2, "OUTX", in.tick);
      return;
    }
    if (L->kind == L_FINAL) {
      q_event_prelude();
      if (!Q.active) FAIL("second final check");
      QState::FinalResult R;
      std::string why_;
      if (!Q.final_check(rng, R, why_, max_work)) { unsupported(why_); return; }
      const CatCode& cc = C.code;
      choice(R.Pm, R.m_true.key()); choice(R.Pu, (u64)R.u + 1000003ULL);
      if (tr) {
        trace("CHOICE %d kind=FINAL tick=%d recs=%d..%d ideal=%s P=%s\n", tr->seq++, in.tick, in.rec0, in.rec0 + cc.n - 1,
              t_str(R.m_true, cc.n).c_str(), fmt17(R.Pm).c_str());
        std::string us;
        for (int r = 0; r < C.w; r++) us += char('0' + ((R.u >> r) & 1));
        trace("CHOICE %d kind=COSET tick=%d u=%s P=%s\n", tr->seq++, in.tick, us.c_str(), fmt17(R.Pu).c_str());
      }
      T32 recv;
      for (int k = 0; k < in.nt; k++) {
        int v = C.tg[in.t0 + k];
        int flip = xb ? tz[v] : tx[v];
        put_rec(in.rec0 + k, R.m_true.get(k), flip, 3, "FINAL", in.tick);
        recv.set(k, rec[in.rec0 + k]);
      }
      for (int r = 0; r < C.w; r++) if ((R.u >> r) & 1) { qz[C.branchq[r]] ^= 1; dirty = true; }
      psi_out[0] = R.psi_out[0]; psi_out[1] = R.psi_out[1];
      final_done = true;
      final_rec = recv;
      final_syn_zero = cc.synz(recv).zero();
      lam = t_dot(recv, cc.xL);
      return;
    }
  }

  // ------------------------------------------------------------------ gates
  void do_gate(const Ins& in) {
    const int* t = &C.tg[in.t0];
    int n = in.nt;
    switch (in.op) {
      case O_H: for (int k = 0; k < n; k++) std::swap(qx[t[k]], qz[t[k]]); break;
      case O_X: for (int k = 0; k < n; k++) qx[t[k]] ^= 1; dirty = true; break;
      case O_Z: for (int k = 0; k < n; k++) qz[t[k]] ^= 1; dirty = true; break;
      case O_I: case O_TI: break;
      case O_CX: for (int k = 0; k < n; k += 2) { qx[t[k + 1]] ^= qx[t[k]]; qz[t[k]] ^= qz[t[k + 1]]; } break;
      case O_CZ: for (int k = 0; k < n; k += 2) { qz[t[k]] ^= qx[t[k + 1]]; qz[t[k + 1]] ^= qx[t[k]]; } break;
      case O_R: case O_RX: for (int k = 0; k < n; k++) { qx[t[k]] = 0; qz[t[k]] = 0; } break;
      case O_TF: for (int k = 0; k < n; k++) { int x = tx[t[k]], z = tz[t[k]]; tx[t[k]] = (3 - z) % 3; tz[t[k]] = x; } break;
      case O_TFI: for (int k = 0; k < n; k++) { int x = tx[t[k]], z = tz[t[k]]; tx[t[k]] = z; tz[t[k]] = (3 - x) % 3; } break;
      case O_TX: case O_TXI: case O_TZ: case O_TZI: case O_TC: {
        bool any_cat = false;
        for (int k = 0; k < n; k++) if (C.has_cat && in.block < 0 && C.cat_pos[t[k]] >= 0 && Q.active) any_cat = true;
        if (any_cat) {
          q_event_prelude();
          u32 S = 0;
          T32 a, b;
          for (int k = 0; k < n; k++) {
            int v = t[k], pos = C.cat_pos[v];
            if (pos >= 0) {
              if (in.op == O_TX) a.set(pos, 1); else if (in.op == O_TXI) a.set(pos, 2);
              else if (in.op == O_TZ) b.set(pos, 1); else if (in.op == O_TZI) b.set(pos, 2);
              else { S |= 1u << pos; tx[v] = (3 - tx[v]) % 3; tz[v] = (3 - tz[v]) % 3; }
            } else frame_pauli(in.op, v);
          }
          if (in.op == O_TC) { Q.cb_common(S); trace("INFO TC on catalyst set=%s lazyB=%s\n", t_str(T32(S, 0), C.code.n).c_str(), t_str(T32(Q.lazyB, 0), C.code.n).c_str()); }
          else Q.pauli_all(a, b);
        } else {
          for (int k = 0; k < n; k++) frame_pauli(in.op, t[k]);
        }
        break;
      }
      case O_TSUM: for (int k = 0; k < n; k += 2) { int c = t[k], g = t[k + 1]; tx[g] = (tx[g] + tx[c]) % 3; tz[c] = (tz[c] + 3 - tz[g]) % 3; } break;
      case O_TSUMI: for (int k = 0; k < n; k += 2) { int c = t[k], g = t[k + 1]; tx[g] = (tx[g] + 3 - tx[c]) % 3; tz[c] = (tz[c] + tz[g]) % 3; } break;
      case O_TCZ: for (int k = 0; k < n; k += 2) { int a = t[k], b = t[k + 1]; tz[a] = (tz[a] + tx[b]) % 3; tz[b] = (tz[b] + tx[a]) % 3; } break;
      case O_TCZI: for (int k = 0; k < n; k += 2) { int a = t[k], b = t[k + 1]; tz[a] = (tz[a] + 3 - tx[b]) % 3; tz[b] = (tz[b] + 3 - tx[a]) % 3; } break;
      case O_TR: case O_TRX: for (int k = 0; k < n; k++) { tx[t[k]] = 0; tz[t[k]] = 0; } break;
      default: FAIL("do_gate: bad op");
    }
  }
  inline void frame_pauli(int op, int v) {
    switch (op) {
      case O_TX: tx[v] = (tx[v] + 1) % 3; break;
      case O_TXI: tx[v] = (tx[v] + 2) % 3; break;
      case O_TZ: tz[v] = (tz[v] + 1) % 3; break;
      case O_TZI: tz[v] = (tz[v] + 2) % 3; break;
      case O_TC: tx[v] = (3 - tx[v]) % 3; tz[v] = (3 - tz[v]) % 3; break;
    }
    if (op != O_TC) dirty = true;
  }

  // ------------------------------------------------------------------ detectors
  bool do_det(const Ins& in) {   // returns true if the shot must abort
    const Detector& d = C.dets[in.aux];
    int s = 0;
    for (auto& t : d.terms) s += t.first * rec[t.second];
    s %= d.mod; if (s < 0) s += d.mod;
    trace("DET %d tick=%d value=%d\n", d.id, in.tick, s);
    if (s) {
      fired_dets.push_back(d.id);
      fired_vals.push_back(s);
      any_det = true;
      if (d.ps && abort_on_ps) { status = ST_ABORTED; abort_tick = in.tick; return true; }
      if (abort_tl2 && d.id < (int)det_series.size() && det_series[d.id] >= 0) {
        if (++series_cnt[det_series[d.id]] >= 2) { status = ST_ABORTED; abort_tick = in.tick; return true; }
      }
    }
    return false;
  }

  // ------------------------------------------------------------------ offline blocks
  bool run_block(int bi, int tick) {   // returns false if exhausted
    const Block& B = C.blocks[bi];
    for (int att = 1; att <= B.max_att; att++) {
      offline_attempts++;
      for (int q : B.qubits) { qx[q] = 0; qz[q] = 0; }
      for (int q : B.qutrits) { tx[q] = 0; tz[q] = 0; }
      for (int r = B.rec_lo; r < B.rec_hi; r++) rec[r] = 0;
      std::vector<Fault> bf;
      if (mode_sample == 1) {
        for (const RateGroup& g : B.groups) {
          long long n = (long long)g.locs.size(), pos = -1;
          while (true) {
            if (g.p >= 1) pos += 1;
            else { double v = std::floor(std::log(rng.unif()) * g.ilq); if (v >= (double)n) break; pos += 1 + (long long)v; }
            if (pos >= n) break;
            Fault f; f.loc = g.locs[pos]; f.forced = false; f.attempt = 0;
            bf.push_back(f);
          }
        }
        std::sort(bf.begin(), bf.end(), [](const Fault& a, const Fault& b) { return a.loc < b.loc; });
      } else if (mode_sample == 2) {
        for (auto& f : trace_faults_all) if (f.loc >= B.loc_lo && f.loc < B.loc_hi && (f.attempt == att || (f.attempt == 0 && att == 1))) {
          Fault g = f; g.attempt = 0; bf.push_back(g);
        }
        std::sort(bf.begin(), bf.end(), [](const Fault& a, const Fault& b) { return a.loc < b.loc; });
      }
      size_t ptr = 0;
      int nf0 = nfired;
      for (int i = B.ins_begin + 1; i < B.ins_end; i++) {
        const Ins& in = C.ins[i];
        if (in.op == O_TICK) continue;
        if (is_noise(in.op)) { do_noise(in, bf, ptr, att); continue; }
        if (in.op == O_M || in.op == O_MX || in.op == O_TM || in.op == O_TMX) {
          bool qutrit = in.op == O_TM || in.op == O_TMX, xb = in.op == O_MX || in.op == O_TMX;
          for (int k = 0; k < in.nt; k++) {
            int v = C.tg[in.t0 + k];
            int flip = qutrit ? (xb ? tz[v] : tx[v]) : (xb ? qz[v] : qx[v]);
            put_rec(in.rec0 + k, 0, flip, qutrit ? 3 : 2, "unlinked", tick);
          }
          continue;
        }
        if (in.op == O_TX || in.op == O_TXI || in.op == O_TZ || in.op == O_TZI || in.op == O_TC) {
          for (int k = 0; k < in.nt; k++) frame_pauli(in.op, C.tg[in.t0 + k]);
          continue;
        }
        if (in.op == O_CQZ || in.op == O_CQX || in.op == O_CC) FAIL("illegal op inside an offline block");
        do_gate(in);
      }
      bool ok = true;
      for (auto& cd : B.conds) {
        int s = 0;
        for (auto& t : cd.second) s += t.first * rec[t.second];
        if (s % cd.first) { ok = false; break; }
      }
      trace("OFFLINE id=%d tick=%d attempt=%d accepted=%d\n", B.id, tick, att, ok ? 1 : 0);
      if (ok) {
        if (nfired > nf0) dirty = true;
        return true;
      }
      nfired = nf0;   // faults of rejected attempts do not count as fired locations of the shot
    }
    return false;
  }

  // ------------------------------------------------------------------ one shot
  // faults must be set (sorted by loc) and mode_sample set before calling
  void run_shot() {
    const int N = (int)C.ins.size();
    bool full = full_from_start;
    size_t ev = 0;
    int pc = 0;
    while (pc < N) {
      if (status == ST_UNSUPPORTED || status == ST_ABORTED || status == ST_OFFLINE_FAIL) break;
      if (!full) {
        int next_noise = fi < faults.size() ? C.loc_ins[faults[fi].loc] : N;
        while (ev < C.zev.size() && C.zev[ev] < pc) ev++;
        int next_ev = ev < C.zev.size() ? C.zev[ev] : N;
        int nxt = std::min(next_noise, next_ev);
        if (nxt >= N) { pc = N; break; }
        pc = nxt;
        if (pc == next_noise) { full = true; continue; }
        const Ins& in = C.ins[pc];
        if (in.op == O_X || in.op == O_Z || ((in.op == O_TX || in.op == O_TXI || in.op == O_TZ || in.op == O_TZI || in.op == O_TC) && !in.qevent)) {
          full = true; continue;
        }
        exec(pc);
        pc = next_pc;
        if (dirty) full = true;
        continue;
      }
      exec(pc);
      pc = next_pc;
    }
    if (status == ST_COMPLETED) {
      if (layer_open) close_layer();
      if (!any_det && final_done && final_syn_zero && lam == 1) status = ST_ACCEPTED;
      if (final_done && !C.xbar.empty() && !C.zbar.empty()) {
        int a = 0, b = 0;
        for (int q : C.zbar) a ^= qx[q];
        for (int q : C.xbar) b ^= qz[q];
        cplx o0 = psi_out[0], o1 = psi_out[1];
        if (b) std::swap(o0, o1);
        if (a) o1 = -o1;
        cplx c0 = (1.0 + OMEGA[2]) * 0.5, c1 = (1.0 - OMEGA[2]) * 0.5;
        Fstrict = std::norm(std::conj(c0) * o0 + std::conj(c1) * o1);
      }
    }
  }

  int next_pc = 0;
  int cur_pc = 0;
  int win_until = -1;     // trace: per-measurement choices up to this instruction are covered by a CATWIN line
  void exec(int pc) {
    const Ins& in = C.ins[pc];
    next_pc = pc + 1;
    cur_pc = pc;
    cur_tick = in.tick;
    switch (in.op) {
      case O_TICK: return;
      case O_DET: if (do_det(in)) next_pc = (int)C.ins.size(); return;
      case O_RTDEC: do_rtdec(in); return;
      case O_CATLOG: {
        q_event_prelude();
        if (!Q.active) FAIL("CATLOGICAL after the final check");
        int pw = mod3((int)in.rate);
        if (in.aux == 0) Q.pauli_all(t_mul(C.code.xL, pw), T32());
        else if (in.aux == 1) Q.pauli_all(T32(), t_mul(C.code.zL, pw));
        else if ((int)in.rate % 2) {
          // physical noiseless C on every catalyst data qutrit: Q <- C_L Q and the catalyst frame is negated
          Q.cl_all();
          for (int i = 0; i < C.code.n; i++) {
            int v = C.cat_data[i];
            tx[v] = (3 - tx[v]) % 3; tz[v] = (3 - tz[v]) % 3;
          }
        }
        trace("INFO CATLOGICAL %s %d\n", in.aux == 0 ? "XL" : (in.aux == 1 ? "ZL" : "CL"), (int)in.rate);
        return;
      }
      case O_OFFBEGIN: {
        int bi = in.aux;
        if (!run_block(bi, in.tick)) { status = ST_OFFLINE_FAIL; trace("INFO offline block %d exhausted\n", C.blocks[bi].id); }
        next_pc = C.blocks[bi].ins_end + 1;
        return;
      }
      case O_OFFEND: return;
      case O_CQZ: case O_CQX: {
        for (int k = 0; k < in.nt; k += 2) {
          int r = C.tg[in.t0 + k], q = C.tg[in.t0 + k + 1];
          if (rec[r] & 1) { if (in.op == O_CQZ) qz[q] ^= 1; else qx[q] ^= 1; dirty = true; }
        }
        return;
      }
      case O_CC: if (!C.has_cat) FAIL("CC without catalyst"); do_cc(in); return;
      case O_M: case O_MX: case O_TM: case O_TMX: do_meas(in); return;
      default:
        if (is_noise(in.op)) { do_noise(in, faults, fi, 0); return; }
        do_gate(in);
    }
  }
};
