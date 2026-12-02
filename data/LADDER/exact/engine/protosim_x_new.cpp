// protosim: exact circuit-level simulation of a catalysed magic-state pass (spec Sec. 4).
// Build: g++ -O3 -march=native -std=c++17 -o engine/protosim engine/protosim.cpp
// Usage: engine/protosim <file.pir> <mode> key=value ...   (see engine/README.md)
#include "src/sim.h"
#include <fstream>

static std::map<std::string, std::string> parse_kv(int argc, char** argv, int from) {
  std::map<std::string, std::string> kv;
  for (int i = from; i < argc; i++) {
    std::string s = argv[i];
    size_t e = s.find('=');
    if (e == std::string::npos) FAIL("argument without '=': " + s);
    kv[s.substr(0, e)] = s.substr(e + 1);
  }
  return kv;
}
static long long kv_int(std::map<std::string, std::string>& kv, const std::string& k, long long d) {
  auto it = kv.find(k);
  return it == kv.end() ? d : atoll(it->second.c_str());
}
static double kv_dbl(std::map<std::string, std::string>& kv, const std::string& k, double d) {
  auto it = kv.find(k);
  return it == kv.end() ? d : atof(it->second.c_str());
}
static std::string kv_str(std::map<std::string, std::string>& kv, const std::string& k, const std::string& d) {
  auto it = kv.find(k);
  return it == kv.end() ? d : it->second;
}

static std::string bits_str(const std::vector<uint8_t>& v, const std::vector<int>& ids) {
  std::string s;
  for (int q : ids) s += char('0' + v[q]);
  return s;
}

// one JSON line per shot
static int g_logf = 0;   // logf=1: also write the fault list of the shot ("fl": [[loc, p0, p1, p2, p3], ...])
static void write_shot(FILE* f, const Sim& S, u64 shot) {
  const Circuit& C = S.C;
  fprintf(f, "{\"s\":%llu,\"st\":\"%s\",\"nf\":%d,\"at\":%d,\"det\":[", (unsigned long long)shot, STATUS_NAME[S.status], S.nfired,
          S.abort_tick);
  for (size_t i = 0; i < S.fired_dets.size(); i++) fprintf(f, "%s%d", i ? "," : "", S.fired_dets[i]);
  fprintf(f, "]");
  if (!C.outer_data.empty()) fprintf(f, ",\"fx\":\"%s\",\"fz\":\"%s\"", bits_str(S.qx, C.outer_data).c_str(), bits_str(S.qz, C.outer_data).c_str());
  if (S.final_done) {
    fprintf(f, ",\"fin\":\"%s\",\"lam\":%d,\"fs0\":%d,\"psi\":[%s,%s,%s,%s]", t_str(S.final_rec, C.code.n).c_str(), S.lam,
            S.final_syn_zero ? 1 : 0, fmt17(S.psi_out[0].real()).c_str(), fmt17(S.psi_out[0].imag()).c_str(),
            fmt17(S.psi_out[1].real()).c_str(), fmt17(S.psi_out[1].imag()).c_str());
    if (S.Fstrict >= 0) fprintf(f, ",\"F\":%s", fmt17(S.Fstrict).c_str());
  }
  if (S.status == ST_UNSUPPORTED) fprintf(f, ",\"why\":\"%s\"", S.why.c_str());
  if (g_logf) {
    fprintf(f, ",\"fl\":[");
    for (size_t i = 0; i < S.faults.size(); i++)
      fprintf(f, "%s[%d,%d,%d,%d,%d]", i ? "," : "", S.faults[i].loc, S.faults[i].p[0], S.faults[i].p[1], S.faults[i].p[2], S.faults[i].p[3]);
    fprintf(f, "]");
  }
  if (!S.rt_flips.empty()) {
    fprintf(f, ",\"rt\":[");
    for (size_t i = 0; i < S.rt_flips.size(); i++) {
      fprintf(f, "%s[%d,[", i ? "," : "", S.rt_flips[i].first);
      for (size_t k = 0; k < S.rt_flips[i].second.size(); k++) fprintf(f, "%s%d", k ? "," : "", S.rt_flips[i].second[k]);
      fprintf(f, "]]");
    }
    fprintf(f, "]");
  }
  fprintf(f, "}\n");
}

struct Agg {
  u64 shots = 0, counts[5] = {0, 0, 0, 0, 0};
  std::map<int, u64> abort_hist;
  std::map<std::string, u64> unsup;
  double sum_infid_acc = 0, sum_infid2_acc = 0;   // over strict-accepted shots with F
  u64 n_F = 0;
  u64 nfired_tot = 0;
  void add(const Sim& S) {
    shots++;
    counts[S.status]++;
    if (S.status == ST_ABORTED) abort_hist[S.abort_tick]++;
    if (S.status == ST_UNSUPPORTED) unsup[S.why]++;
    if (S.status == ST_ACCEPTED && S.Fstrict >= 0) { double e = 1 - S.Fstrict; sum_infid_acc += e; sum_infid2_acc += e * e; n_F++; }
    nfired_tot += S.nfired;
  }
  void print(FILE* f, const Sim& S, double secs, const char* mode) {
    fprintf(f, "{\"mode\":\"%s\",\"shots\":%llu,\"counts\":{", mode, (unsigned long long)shots);
    for (int i = 0; i < 5; i++) fprintf(f, "%s\"%s\":%llu", i ? "," : "", STATUS_NAME[i], (unsigned long long)counts[i]);
    fprintf(f, "},\"seconds\":%.3f,\"shots_per_s\":%.1f,\"abort_hist\":{", secs, secs > 0 ? shots / secs : 0.0);
    bool first = true;
    for (auto& kv : abort_hist) { fprintf(f, "%s\"%d\":%llu", first ? "" : ",", kv.first, (unsigned long long)kv.second); first = false; }
    fprintf(f, "},\"unsupported\":{");
    first = true;
    for (auto& kv : unsup) { fprintf(f, "%s\"%s\":%llu", first ? "" : ",", kv.first.c_str(), (unsigned long long)kv.second); first = false; }
    fprintf(f, "},\"n_F\":%llu,\"sum_infid\":%s,\"sum_infid2\":%s,\"nfired_total\":%llu,\"offline_attempts\":%llu,\"lut_miss\":%llu",
            (unsigned long long)n_F, fmt17(sum_infid_acc).c_str(), fmt17(sum_infid2_acc).c_str(), (unsigned long long)nfired_tot,
            (unsigned long long)S.offline_attempts, (unsigned long long)S.n_lut_miss);
    fprintf(f, ",\"q_expansions\":%llu,\"q_lazy_resolved\":%llu}\n", (unsigned long long)S.Q.st.expansions,
            (unsigned long long)S.Q.st.lazy_resolved);
  }
};

static void print_rate_hist(FILE* f, const Circuit& C) {
  fprintf(f, "\"rate_hist\":[");
  bool first = true;
  for (auto& g : C.main_groups) {
    fprintf(f, "%s[%s,%zu]", first ? "" : ",", fmt17(g.p).c_str(), g.locs.size());
    first = false;
  }
  fprintf(f, "]");
}

// geometric-skip sampling of the main locations
static void sample_main(Sim& S) {
  S.faults.clear();
  for (const RateGroup& g : S.C.main_groups) {
    long long n = (long long)g.locs.size(), pos = -1;
    while (true) {
      if (g.p >= 1) pos += 1;
      else {
        double v = std::floor(std::log(S.rng.unif()) * g.ilq);
        if (v >= (double)n) break;
        pos += 1 + (long long)v;
      }
      if (pos >= n) break;
      Fault f; f.loc = g.locs[pos]; f.forced = false; f.attempt = 0;
      S.faults.push_back(f);
    }
  }
  if (S.faults.size() > 1)
    std::sort(S.faults.begin(), S.faults.end(), [](const Fault& a, const Fault& b) { return a.loc < b.loc; });
}

static std::vector<Fault> read_faults_is(const Circuit& C, std::istream& is);
static std::vector<Fault> read_faults(const Circuit& C, const std::string& path) {
  std::ifstream is(path);
  if (!is) FAIL("cannot open fault file " + path);
  return read_faults_is(C, is);
}
// forcemulti (main session 2026-10-07): several fault lists in one file, separated by lines holding only '%'
static std::vector<std::vector<Fault>> read_faults_multi(const Circuit& C, const std::string& path) {
  std::ifstream is(path);
  if (!is) FAIL("cannot open fault file " + path);
  std::vector<std::vector<Fault>> out;
  std::string line, chunk;
  while (std::getline(is, line)) {
    if (line == "%") { std::istringstream cs(chunk); out.push_back(read_faults_is(C, cs)); chunk.clear(); continue; }
    chunk += line + "\n";
  }
  if (!chunk.empty()) { std::istringstream cs(chunk); out.push_back(read_faults_is(C, cs)); }
  return out;
}
static std::vector<Fault> read_faults_is(const Circuit& C, std::istream& is) {
  std::vector<Fault> out;
  std::string line;
  while (std::getline(is, line)) {
    size_t h = line.find('#');
    if (h != std::string::npos) line = line.substr(0, h);
    std::istringstream ls(line);
    std::vector<std::string> tok;
    std::string t;
    while (ls >> t) tok.push_back(t);
    if (tok.empty()) continue;
    Fault f;
    f.forced = true; f.attempt = 0;
    for (int j = 0; j < 4; j++) f.p[j] = 0;
    size_t k;
    if (tok[0][0] == '@') { f.loc = atoi(tok[0].c_str() + 1); k = 1; }
    else {
      int line_i = atoi(tok[0].c_str()), target = atoi(tok[1].c_str());
      if (line_i < 0 || line_i >= (int)C.line_loc0.size()) FAIL("fault: noise line out of range");
      f.loc = C.line_loc0[line_i] + target;
      int nl = (line_i + 1 < (int)C.line_loc0.size() ? C.line_loc0[line_i + 1] : C.nloc) - C.line_loc0[line_i];
      if (target < 0 || target >= nl) FAIL("fault: target out of range");
      k = 2;
    }
    if (f.loc < 0 || f.loc >= C.nloc) FAIL("fault: location out of range");
    int ar = noise_arity(C.ins[C.loc_ins[f.loc]].op);
    int np = 0;
    for (; k < tok.size(); k++) {
      if (tok[k].rfind("attempt=", 0) == 0) { f.attempt = atoi(tok[k].c_str() + 8); continue; }
      if (np < 4) f.p[np++] = atoi(tok[k].c_str());
    }
    if (np != 2 * ar) FAIL("fault: expected " + std::to_string(2 * ar) + " Pauli exponents");
    int op = C.ins[C.loc_ins[f.loc]].op;
    bool qub0 = op <= N_QZERR || op == N_QDEP2 || op == N_HDEP2;
    bool qub1 = op == N_QDEP2;
    for (int j = 0; j < np; j++) {
      int modv = (j < 2 ? qub0 : qub1) ? 2 : 3;
      f.p[j] = ((f.p[j] % modv) + modv) % modv;
    }
    out.push_back(f);
  }
  std::sort(out.begin(), out.end(), [](const Fault& a, const Fault& b) { return a.loc < b.loc; });
  return out;
}

static bool loc_in_block(const Circuit& C, int loc) {
  for (auto& b : C.blocks) if (loc >= b.loc_lo && loc < b.loc_hi) return true;
  return false;
}


// ------------------------------------------------------------------ qtest: scripted Q operations (unit tests)
static std::string dump_q(QState& Q, const CatCode& cc) {
  std::string s = "{\"lazyB\":\"" + t_str(T32(Q.lazyB, 0), cc.n) + "\",\"bd\":[";
  for (int v = 0; v < Q.NB; v++) s += (v ? "," : "") + std::to_string(Q.bd[v]);
  s += "],\"dicts\":{";
  Q.used();
  for (size_t i = 0; i < Q.ids.size(); i++) {
    int d = Q.ids[i];
    s += (i ? "," : "") + std::string("\"") + std::to_string(d) + "\":[";
    for (size_t k = 0; k < Q.pool[d].size(); k++) {
      const Entry& e = Q.pool[d][k];
      T32 sig = T32::from_key(e.key);
      s += (k ? "," : "") + std::string("[\"") + t_str(cc.sig_x(sig), cc.rZ) + "\",\"" + t_str(cc.sig_z(sig), cc.rX) + "\"";
      for (int j = 0; j < 3; j++) s += "," + fmt17(e.psi[j].real()) + "," + fmt17(e.psi[j].imag());
      s += "]";
    }
    s += "]";
  }
  s += "}}";
  return s;
}
static T32 parse_trits(const std::string& s) {
  T32 t;
  for (size_t k = 0; k < s.size(); k++) t.set((int)k, s[k] - '0');
  return t;
}
static int run_qtest(const std::string& script, u64 seed) {
  std::ifstream is(script);
  if (!is) FAIL("cannot open " + script);
  CatCode cc;
  QState Q;
  Rng rng(seed);
  int w = 1;
  std::string line;
  while (std::getline(is, line)) {
    std::istringstream ls(line);
    std::vector<std::string> tok;
    std::string t;
    while (ls >> t) tok.push_back(t);
    if (tok.empty() || tok[0][0] == '#') continue;
    const std::string& op = tok[0];
    std::string extra;
    if (op == "code") {
      JVal j = parse_json_file(tok[1]);
      const JVal* e = nullptr;
      if (j.t == JVal::ARR) { for (auto& x : j.arr) if (x.at("name").str == tok[2]) e = &x; } else e = &j;
      if (!e) FAIL("code not found");
      cc.load(*e);
      continue;
    }
    if (op == "w") { w = atoi(tok[1].c_str()); continue; }
    if (op == "seed") { rng.reseed((u64)atoll(tok[1].c_str())); continue; }
    if (op == "init") { Q.setup(&cc, w); Q.reset(tok[1] == "omega" ? 1 : 0); }
    else if (op == "lazy_min") { Q.lazy_min = atoi(tok[1].c_str()); continue; }
    else if (op == "expand_fallback") { Q.expand_fallback = atoi(tok[1].c_str()); continue; }
    else if (op == "pauli") Q.pauli_all(parse_trits(tok[1]), parse_trits(tok[2]));
    else if (op == "paulib") Q.pauli_branch(atoi(tok[1].c_str()), parse_trits(tok[2]), parse_trits(tok[3]), parse_trits(tok[4]), parse_trits(tok[5]));
    else if (op == "cl") Q.cl_all();
    else if (op == "clb") Q.cl_branch(atoi(tok[1].c_str()));
    else if (op == "cb") { Q.cb_common(parse_trits(tok[1]).a); }
    else if (op == "expand") { Q.maybe_expand(99); }
    else if (op == "measure" || op == "measurefull") {
      std::vector<T32> F;
      for (size_t k = 1; k < tok.size(); k++) {
        bool z = tok[k][0] == 'Z';
        T32 f;
        if (!cc.check_functional(parse_trits(tok[k].substr(2)), z, f)) FAIL("functional not in row space");
        F.push_back(f);
      }
      std::vector<int> out; double prob; std::string why;
      if (!Q.measure(F, rng, out, prob, why, 2000000000LL, op == "measurefull")) { printf("{\"op\":\"%s\",\"unsupported\":\"%s\"}\n", op.c_str(), why.c_str()); continue; }
      extra = ",\"outcome\":[";
      for (size_t i = 0; i < out.size(); i++) extra += (i ? "," : "") + std::to_string(out[i]);
      extra += "],\"P\":" + fmt17(prob);
    } else if (op == "outx") {
      u32 mask = 0;
      for (size_t r = 0; r < tok[1].size(); r++) if (tok[1][r] == '1') mask |= 1u << r;
      double prob; int s = Q.outx(mask, rng, prob);
      extra = ",\"outcome\":" + std::to_string(s) + ",\"P\":" + fmt17(prob);
    } else if (op == "final") {
      QState::FinalResult R; std::string why;
      if (!Q.final_check(rng, R, why, 2000000000LL)) { printf("{\"op\":\"final\",\"unsupported\":\"%s\"}\n", why.c_str()); continue; }
      std::string us;
      for (int r = 0; r < w; r++) us += char('0' + ((R.u >> r) & 1));
      printf("{\"op\":\"final\",\"m\":\"%s\",\"Pm\":%s,\"u\":\"%s\",\"Pu\":%s,\"psi\":[%s,%s,%s,%s]}\n", t_str(R.m_true, cc.n).c_str(),
             fmt17(R.Pm).c_str(), us.c_str(), fmt17(R.Pu).c_str(), fmt17(R.psi_out[0].real()).c_str(), fmt17(R.psi_out[0].imag()).c_str(),
             fmt17(R.psi_out[1].real()).c_str(), fmt17(R.psi_out[1].imag()).c_str());
      continue;
    } else if (op == "dump") { }
    else FAIL("qtest: unknown op " + op);
    printf("{\"op\":\"%s\"%s,\"state\":%s}\n", op.c_str(), extra.c_str(), dump_q(Q, cc).c_str());
  }
  return 0;
}

int main(int argc, char** argv) {
  if (argc < 3) {
    fprintf(stderr, "usage: protosim <file.pir> <info|zero|direct|strat|single|trace> key=value ...\n");
    return 2;
  }
  try {
    std::string path = argv[1], mode = argv[2];
    auto kv = parse_kv(argc, argv, 3);
    if (mode == "qtest") return run_qtest(path, (u64)kv_int(kv, "seed", 1));
    Circuit C;
    C.load(path);
    u64 seed = (u64)kv_int(kv, "seed", 1);
    Sim S(C, seed);
    S.lazy_min = (int)kv_int(kv, "lazy_min", 0);
    S.Q.expand_fallback = (int)kv_int(kv, "expand_fallback", 4);
    S.max_work = kv_int(kv, "max_work", 200000000LL);
    S.abort_on_ps = kv_int(kv, "abort", 0) != 0;
    S.full_from_start = kv_int(kv, "fullmode", 0) != 0;
    S.record_rt = kv_int(kv, "rt", 1) != 0;
    std::string outp = kv_str(kv, "out", "");
    FILE* out = nullptr;
    if (!outp.empty()) { out = fopen(outp.c_str(), "w"); if (!out) FAIL("cannot open " + outp); }

    if (mode == "info") {
      printf("{\"nq\":%d,\"nt\":%d,\"nrec\":%d,\"nloc\":%d,\"ntick\":%d,\"ndet\":%zu,\"ninstr\":%zu,\"ngroups\":%zu,\"nblocks\":%zu,"
             "\"ndec\":%zu,\"catalyst\":\"%s\",\"n2\":%d,\"rZ\":%d,\"rX\":%d,\"w\":%d,\"zero_events\":%zu,",
             C.nq, C.nt, C.nrec, C.nloc, C.ntick, C.dets.size(), C.ins.size(), C.groups.size(), C.blocks.size(), C.decs.size(),
             C.has_cat ? C.code.name.c_str() : "", C.has_cat ? C.code.n : 0, C.code.rZ, C.code.rX, C.w, C.zev.size());
      print_rate_hist(stdout, C);
      printf("}\n");
      return 0;
    }

    if (mode == "trace") {
      std::string fpath = kv_str(kv, "faults", "");
      std::vector<Fault> all;
      if (!fpath.empty()) all = read_faults(C, fpath);
      Tracer T;
      T.f = out ? out : stdout;
      S.tr = &T;
      S.full_from_start = true;
      S.mode_sample = 2;
      S.trace_faults_all = all;
      S.reset_shot();
      S.faults.clear();
      for (auto& f : all) if (!loc_in_block(C, f.loc)) S.faults.push_back(f);
      fprintf(T.f, "TRACE 1 seed=%llu pir=%s\n", (unsigned long long)seed, path.c_str());
      S.run_shot();
      fprintf(T.f, "STATUS %s abort_tick=%d lambda=%d\n", STATUS_NAME[S.status], S.abort_tick, S.final_done ? S.lam : -1);
      std::string fx, fz, gx, gz;
      for (int q = 0; q < C.nq; q++) { fx += char('0' + S.qx[q]); fz += char('0' + S.qz[q]); }
      for (int q = 0; q < C.nt; q++) { gx += char('0' + S.tx[q]); gz += char('0' + S.tz[q]); }
      fprintf(T.f, "FRAMEQ x=%s z=%s\n", fx.c_str(), fz.c_str());
      fprintf(T.f, "FRAMET x=%s z=%s\n", gx.c_str(), gz.c_str());
      if (S.final_done)
        fprintf(T.f, "PSI_OUT %s %s %s %s\n", fmt17(S.psi_out[0].real()).c_str(), fmt17(S.psi_out[0].imag()).c_str(),
                fmt17(S.psi_out[1].real()).c_str(), fmt17(S.psi_out[1].imag()).c_str());
      if (S.Fstrict >= 0) fprintf(T.f, "INFO F_strict=%s\n", fmt17(S.Fstrict).c_str());
      fprintf(T.f, "END\n");
      if (out) fclose(out);
      return 0;
    }

    if (mode == "zero") {
      long long shots = kv_int(kv, "shots", 100);
      S.full_from_start = true;
      S.mode_sample = 0;
      long long viol = 0;
      std::vector<std::string> ex;
      Agg A;
      double t0 = now_sec();
      double minF = 1;
      for (long long s = 0; s < shots; s++) {
        S.reset_shot();
        S.faults.clear();
        S.run_shot();
        A.add(S);
        std::string msg;
        if (S.status == ST_UNSUPPORTED) msg = "unsupported: " + S.why;
        else if (S.status == ST_OFFLINE_FAIL) msg = "offline block exhausted";
        else if (!S.fired_dets.empty()) {
          int d = S.fired_dets[0];
          int tick = -1;
          for (auto& in : C.ins) if (in.op == O_DET && C.dets[in.aux].id == d) { tick = in.tick; break; }
          msg = "detector " + std::to_string(d) + " fired (tick " + std::to_string(tick) + ", " +
                std::to_string(S.fired_dets.size()) + " fired in total)";
        } else if (S.final_done && (!S.final_syn_zero || S.lam != 1)) msg = "final check: syndrome " + std::string(S.final_syn_zero ? "0" : "!=0") + ", lambda=" + std::to_string(S.lam);
        else if (S.Fstrict >= 0 && S.Fstrict < 1 - 1e-9) msg = "F=" + fmt17(S.Fstrict);
        if (S.Fstrict >= 0) minF = std::min(minF, S.Fstrict);
        if (!msg.empty()) { viol++; if (ex.size() < 20) ex.push_back("shot " + std::to_string(s) + ": " + msg); }
        if (out) write_shot(out, S, s);
      }
      double dt = now_sec() - t0;
      printf("{\"mode\":\"zero\",\"shots\":%lld,\"violations\":%lld,\"min_F\":%s,\"seconds\":%.3f,\"examples\":[", shots, viol,
             fmt17(minF).c_str(), dt);
      for (size_t i = 0; i < ex.size(); i++) printf("%s\"%s\"", i ? "," : "", ex[i].c_str());
      printf("],\"agg\":");
      A.print(stdout, S, dt, "zero");
      printf("}\n");
      if (out) fclose(out);
      return viol ? 1 : 0;
    }

    if (mode == "direct" || mode == "strat") {
      long long shots = kv_int(kv, "shots", 1000);
      double maxsec = kv_dbl(kv, "maxsec", 1e30);
      int outall = (int)kv_int(kv, "outall", 0);
      g_logf = (int)kv_int(kv, "logf", 0);
      int kfix = (int)kv_int(kv, "k", 1);
      bool strat = mode == "strat";
      // strat needs every fault among the main locations: allowed with OFFLINE blocks only if they are noiseless
      // (main session 2026-10-06: catalyst-only floor runs with ideal ancilla factories)
      // blocks=1 (main session 2026-10-07, full-noise strata of set 1): the k faults are drawn over the main and the block
      // locations together by rate odds; a block fault acts on the first attempt of its block (trace convention) and
      // later attempts run noiseless
      bool sblk = kv_int(kv, "blocks", 0) != 0;
      if (strat && !sblk) for (const auto& b : C.blocks) if (!b.groups.empty()) FAIL("strat mode is not allowed with noisy OFFLINE blocks (blocks=1 includes them)");
      std::vector<char> inblk(C.nloc, 0);
      for (const auto& b : C.blocks) for (int x = b.loc_lo; x < b.loc_hi; x++) inblk[x] = 1;
      S.mode_sample = strat ? 2 : 1;
      // strat: cumulative odds over main locations
      std::vector<int> mlocs;
      std::vector<double> cum;
      double sel_rate = 0;
      if (strat) {
        double acc = 0;
        // locs=<file> (main session 2026-10-07, local strata): only the listed locations are drawn
        std::string locpath = kv_str(kv, "locs", "");
        std::vector<char> allow;
        if (!locpath.empty()) {
          allow.assign(C.nloc, 0);
          std::ifstream lf(locpath);
          if (!lf) FAIL("cannot read locs file " + locpath);
          long long v;
          while (lf >> v) { if (v < 0 || v >= C.nloc) FAIL("locs: location out of range"); allow[v] = 1; }
        }
        for (const RateGroup& g : C.main_groups) {
          double o = g.p / (1 - g.p);
          for (int l : g.locs) { if (!allow.empty() && !allow[l]) continue; acc += o; mlocs.push_back(l); cum.push_back(acc); sel_rate += g.p; }
        }
        if (sblk) for (const auto& b : C.blocks) for (const RateGroup& g : b.groups) {
          double o = g.p / (1 - g.p);
          for (int l : g.locs) { if (!allow.empty() && !allow[l]) continue; acc += o; mlocs.push_back(l); cum.push_back(acc); sel_rate += g.p; }
        }
        if ((long long)mlocs.size() < kfix) FAIL("strat: fewer locations than k");
      }
      // force=<file> (main session): faults added to every shot of direct mode (same format as trace faults=),
      // replacing a sampled fault at the same location
      std::string forcepath = kv_str(kv, "force", "");
      std::vector<Fault> forced;
      if (!forcepath.empty()) forced = read_faults(C, forcepath);
      // forcemulti=<file> per=<n>: fault list j is forced on shots j*n .. j*n+n-1 (direct mode); the run stops after the
      // last list
      std::string fmpath = kv_str(kv, "forcemulti", "");
      std::vector<std::vector<Fault>> fmulti;
      long long fper = kv_int(kv, "per", 1);
      if (!fmpath.empty()) {
        if (strat) FAIL("forcemulti is for direct mode");
        fmulti = read_faults_multi(C, fmpath);
        for (auto& fl : fmulti) for (auto& f : fl) for (const auto& b : C.blocks) if (f.loc >= b.loc_lo && f.loc < b.loc_hi) FAIL("forcemulti: block locations are not supported");
        shots = std::min(shots, (long long)fmulti.size() * fper);
      }
      Agg A;
      double t0 = now_sec();
      long long s;
      for (s = 0; s < shots; s++) {
        if ((s & 255) == 0 && now_sec() - t0 > maxsec) break;
        S.reset_shot();
        if (!strat) sample_main(S);
        else {
          S.faults.clear();
          while (true) {
            std::vector<int> pick;
            bool rep = false;
            for (int i = 0; i < kfix && !rep; i++) {
              double u = S.rng.unif() * cum.back();
              size_t j = std::upper_bound(cum.begin(), cum.end(), u) - cum.begin();
              if (j >= cum.size()) j = cum.size() - 1;
              int l = mlocs[j];
              for (int x : pick) if (x == l) rep = true;
              pick.push_back(l);
            }
            if (rep) continue;
            for (int l : pick) {
              Fault f; f.loc = l; f.forced = true; f.attempt = 0;
              noise_pauli(C.ins[C.loc_ins[l]].op, (int)S.rng.below((u64)noise_npauli(C.ins[C.loc_ins[l]].op)), f.p);
              S.faults.push_back(f);
            }
            break;
          }
          std::sort(S.faults.begin(), S.faults.end(), [](const Fault& a, const Fault& b) { return a.loc < b.loc; });
          if (sblk) {
            S.trace_faults_all.clear();
            std::vector<Fault> mainf;
            for (auto& f : S.faults) { if (inblk[f.loc]) S.trace_faults_all.push_back(f); else mainf.push_back(f); }
            S.faults = mainf;
          }
        }
        if (!fmulti.empty()) forced = fmulti[(size_t)(s / fper)];
        if (!forced.empty() && !strat) {
          std::vector<Fault> keep;
          for (auto& f : S.faults) {
            bool dup = false;
            for (auto& g : forced) if (g.loc == f.loc) dup = true;
            if (!dup) keep.push_back(f);
          }
          for (auto& g : forced) keep.push_back(g);
          std::sort(keep.begin(), keep.end(), [](const Fault& a, const Fault& b) { return a.loc < b.loc; });
          S.faults = keep;
        }
        S.run_shot();
        A.add(S);
        if (out && (outall || S.status != ST_ABORTED)) write_shot(out, S, (u64)s);
      }
      double dt = now_sec() - t0;
      printf("{\"agg\":");
      A.print(stdout, S, dt, mode.c_str());
      printf(",\"k\":%d,\"nloc_main\":%zu,", strat ? kfix : -1, [&]() { size_t n = 0; for (auto& g : C.main_groups) n += g.locs.size(); return n; }());
      if (strat) printf("\"nloc_sel\":%zu,\"L_sel\":%s,", mlocs.size(), fmt17(sel_rate).c_str());
      if (strat && sblk) {
        double ob = 0; size_t nb = 0;
        for (const auto& b : C.blocks) for (const RateGroup& g : b.groups) { nb += g.locs.size(); ob += g.locs.size() * g.p; }
        printf("\"nloc_blk\":%zu,\"L_blk\":%s,", nb, fmt17(ob).c_str());
      }
      print_rate_hist(stdout, C);
      printf("}\n");
      if (out) fclose(out);
      return 0;
    }

    if (mode == "single") {
      // OFFLINE blocks (main session 2026-10-07): a fault at a block location acts on the first attempt of its block
      // (the trace convention), later attempts and every other block run noiseless
      std::vector<char> inblk(C.nloc, 0);
      for (const auto& b : C.blocks) for (int x = b.loc_lo; x < b.loc_hi; x++) inblk[x] = 1;
      int samples = (int)kv_int(kv, "samples", 2);
      int dump = (int)kv_int(kv, "dump", 0);
      long long lo = kv_int(kv, "loc_lo", 0), hi = kv_int(kv, "loc_hi", C.nloc);
      double maxsec = kv_dbl(kv, "maxsec", 1e30);
      S.mode_sample = 2;
      S.abort_on_ps = kv_int(kv, "abort", 0) != 0;
    S.full_from_start = kv_int(kv, "fullmode", 0) != 0;
    S.record_rt = kv_int(kv, "rt", 1) != 0;
      long long nfaults = 0, nbad = 0, nacc = 0, nundet = 0;
      std::map<std::string, long long> st_hist;
      double t0 = now_sec();
      long long l;
      for (l = lo; l < hi; l++) {
        if (now_sec() - t0 > maxsec) break;
        const Ins& in = C.ins[C.loc_ins[l]];
        if (C.loc_rate[l] <= 0) continue;
        int np = noise_npauli(in.op);
        for (int k = 0; k < np; k++) {
          nfaults++;
          int acc = 0, bad = 0, comp = 0, nst[5] = {0, 0, 0, 0, 0};
          double Fmin = 1;
          std::string dets_first;
          for (int smp = 0; smp < samples; smp++) {
            S.reset_shot();
            S.faults.clear();
            S.trace_faults_all.clear();
            Fault f; f.loc = (int)l; f.forced = true; f.attempt = 0;
            noise_pauli(in.op, k, f.p);
            if (inblk[l]) S.trace_faults_all.push_back(f); else S.faults.push_back(f);
            S.run_shot();
            nst[S.status]++;
            if (S.status == ST_ACCEPTED) {
              acc++;
              if (S.Fstrict >= 0 && S.Fstrict < 1 - 1e-9) { bad++; Fmin = std::min(Fmin, S.Fstrict); }
            }
            if (S.status == ST_COMPLETED) comp++;
            if (smp == 0) {
              for (size_t i = 0; i < S.fired_dets.size(); i++) dets_first += (i ? "," : "") + std::to_string(S.fired_dets[i]);
            }
            if (out && dump) {
              fprintf(out, "{\"loc\":%lld,\"k\":%d,\"sample\":%d,\"op\":\"%s\",\"tick\":%d,\"blk\":%d,\"p\":[%d,%d,%d,%d],\"shot\":", l, k, smp,
                      OPNAMES[in.op], in.tick, (int)inblk[l], f.p[0], f.p[1], f.p[2], f.p[3]);
              write_shot(out, S, (u64)smp);
            }
          }
          for (int i = 0; i < 5; i++) if (nst[i]) st_hist[STATUS_NAME[i]] += nst[i];
          if (acc) nacc++;
          if (bad) {
            nbad++;
            int p[4];
            noise_pauli(in.op, k, p);
            if (out && !dump)
              fprintf(out, "{\"loc\":%lld,\"line\":%d,\"target\":%d,\"op\":\"%s\",\"tick\":%d,\"p\":[%d,%d,%d,%d],\"samples\":%d,\"accepted\":%d,\"bad\":%d,\"Fmin\":%s}\n",
                      l, C.loc_line[l], (int)(l - in.loc0), OPNAMES[in.op], in.tick, p[0], p[1], p[2], p[3], samples, acc, bad, fmt17(Fmin).c_str());
          }
          if (acc == samples) nundet++;
        }
      }
      double dt = now_sec() - t0;
      printf("{\"mode\":\"single\",\"locations\":%lld,\"faults\":%lld,\"samples\":%d,\"faults_accepted_some\":%lld,"
             "\"faults_always_accepted\":%lld,\"faults_bad\":%lld,\"seconds\":%.3f,\"status_hist\":{",
             l - lo, nfaults, samples, nacc, nundet, nbad, dt);
      bool first = true;
      for (auto& kv2 : st_hist) { printf("%s\"%s\":%lld", first ? "" : ",", kv2.first.c_str(), kv2.second); first = false; }
      printf("}}\n");
      if (out) fclose(out);
      return 0;
    }
    if (mode == "multi") {
      // LADDER exact (private copy): run many fault lists ('%'-separated, trace fault format) with `per` engine seeds each,
      // no sampled noise. Per shot: list j, sample k, status, fired detectors and their values, frames, final string,
      // psi, strict F, log of the path probability (product of the probabilities of every random choice), a hash of the
      // choice outcomes, and with foot=1 the footprint of Q events (F fold, C control X at a CC, P pending target Pauli,
      // R real-time decoder correction).
      std::string lpath = kv_str(kv, "lists", "");
      std::vector<std::vector<Fault>> FL = read_faults_multi(C, lpath);
      long long per = kv_int(kv, "per", 1);
      long long jlo = kv_int(kv, "jlo", 0), jhi = kv_int(kv, "jhi", (long long)FL.size());
      if (jhi > (long long)FL.size()) jhi = (long long)FL.size();
      S.mode_sample = 2;
      S.foot = kv_int(kv, "foot", 0) != 0;
      bool rawseed = kv_int(kv, "rawseed", 0) != 0;   // rawseed=1: sample k reseeds with seed+k
      bool recf = kv_int(kv, "recf", 0) != 0;   // recf=1: also write the flipped records as a flat list rec,flip,...
      // series=<file> (lines "det series"): with abort=1 also abort a shot when a catalyst series has fired twice (tl2s)
      std::string spath = kv_str(kv, "series", "");
      if (!spath.empty()) {
        std::ifstream sf(spath);
        if (!sf) FAIL("cannot read series file " + spath);
        int dd, ss, smax = -1;
        S.det_series.assign(C.dets.size() + 1000, -1);
        while (sf >> dd >> ss) { if (dd >= (int)S.det_series.size()) S.det_series.resize(dd + 1, -1); S.det_series[dd] = ss; smax = std::max(smax, ss); }
        S.series_cnt.assign(smax + 1, 0);
        S.abort_tl2 = S.abort_on_ps;
      }
      FILE* f = out ? out : stdout;
      Agg A;
      double t0 = now_sec();
      for (long long j = jlo; j < jhi; j++) {
        for (long long k = 0; k < per; k++) {
          if (rawseed) S.rng.reseed(seed + (u64)k); else
            S.rng.reseed(seed * 0x9E3779B97F4A7C15ULL + (u64)j * 1000003ULL + (u64)k * 7919ULL + 17ULL);
          S.reset_shot();
          S.trace_faults_all.clear();
          S.faults = FL[(size_t)j];
          S.run_shot();
          A.add(S);
          fprintf(f, "{\"j\":%lld,\"k\":%lld,\"st\":\"%s\",\"nf\":%d,\"at\":%d,\"det\":[", j, k, STATUS_NAME[S.status], S.nfired, S.abort_tick);
          for (size_t i = 0; i < S.fired_dets.size(); i++) fprintf(f, "%s%d", i ? "," : "", S.fired_dets[i]);
          fprintf(f, "],\"dv\":[");
          for (size_t i = 0; i < S.fired_vals.size(); i++) fprintf(f, "%s%d", i ? "," : "", S.fired_vals[i]);
          fprintf(f, "]");
          if (!C.outer_data.empty()) fprintf(f, ",\"fx\":\"%s\",\"fz\":\"%s\"", bits_str(S.qx, C.outer_data).c_str(), bits_str(S.qz, C.outer_data).c_str());
          if (S.final_done) {
            fprintf(f, ",\"fin\":\"%s\",\"lam\":%d,\"fs0\":%d,\"psi\":[%s,%s,%s,%s]", t_str(S.final_rec, C.code.n).c_str(), S.lam,
                    S.final_syn_zero ? 1 : 0, fmt17(S.psi_out[0].real()).c_str(), fmt17(S.psi_out[0].imag()).c_str(),
                    fmt17(S.psi_out[1].real()).c_str(), fmt17(S.psi_out[1].imag()).c_str());
            if (S.Fstrict >= 0) fprintf(f, ",\"F\":%s", fmt17(S.Fstrict).c_str());
          }
          fprintf(f, ",\"lp\":%s,\"ph\":\"%016llx\"", fmt17(S.logP).c_str(), (unsigned long long)S.phash);
          if (S.foot) fprintf(f, ",\"ft\":\"%s\"", S.footstr.c_str());
          if (recf) {
            fprintf(f, ",\"rf\":[");
            for (size_t i = 0; i < S.rec_flips.size(); i++) fprintf(f, "%s%d,%d", i ? "," : "", S.rec_flips[i].first, S.rec_flips[i].second);
            fprintf(f, "]");
          }
          if (!S.rt_flips.empty()) {
            fprintf(f, ",\"rt\":[");
            for (size_t i = 0; i < S.rt_flips.size(); i++) {
              fprintf(f, "%s[%d,[", i ? "," : "", S.rt_flips[i].first);
              for (size_t q = 0; q < S.rt_flips[i].second.size(); q++) fprintf(f, "%s%d", q ? "," : "", S.rt_flips[i].second[q]);
              fprintf(f, "]]");
            }
            fprintf(f, "]");
          }
          if (S.status == ST_UNSUPPORTED) fprintf(f, ",\"why\":\"%s\"", S.why.c_str());
          fprintf(f, "}\n");
        }
      }
      double dt = now_sec() - t0;
      A.print(stdout, S, dt, "multi");
      if (out) fclose(out);
      return 0;
    }
    FAIL("unknown mode " + mode);
  } catch (Fatal& e) {
    fprintf(stderr, "protosim error: %s\n", e.what());
    return 3;
  }
}
