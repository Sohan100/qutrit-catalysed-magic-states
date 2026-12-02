// circuit.h : PIR parser -> instruction stream (protosim engine)
#pragma once
#include "qstate.h"
#include <sstream>

// qcat: absolute paths are /... on POSIX and X:/... or X:\\... on Windows
static inline bool qcat_is_abs(const std::string& p) {
  if (!p.empty() && (p[0] == '/' || p[0] == '\\')) return true;
  return p.size() > 2 && p[1] == ':' && (p[2] == '/' || p[2] == '\\');
}

enum Opc {
  O_H, O_X, O_Z, O_I, O_CX, O_CZ, O_R, O_RX, O_M, O_MX,
  O_TF, O_TFI, O_TX, O_TXI, O_TZ, O_TZI, O_TC, O_TI, O_TSUM, O_TSUMI, O_TCZ, O_TCZI, O_TR, O_TRX, O_TM, O_TMX,
  O_CC, O_CQZ, O_CQX,
  N_QDEP1, N_QDEP2, N_QXERR, N_QZERR, N_TDEP1, N_TDEP2, N_TXERR, N_TZERR, N_HDEP2,
  O_TICK, O_DET, O_RTDEC, O_CATLOG, O_OFFBEGIN, O_OFFEND, O_NOP
};
static const char* OPNAMES[] = {
  "H", "X", "Z", "I", "CX", "CZ", "R", "RX", "M", "MX",
  "TF", "TFI", "TX", "TXI", "TZ", "TZI", "TC", "TI", "TSUM", "TSUMI", "TCZ", "TCZI", "TR", "TRX", "TM", "TMX",
  "CC", "CQZ", "CQX",
  "QDEP1", "QDEP2", "QXERR", "QZERR", "TDEP1", "TDEP2", "TXERR", "TZERR", "HDEP2",
  "TICK", "DET", "RTDEC", "CATLOGICAL", "OFFLINE_BEGIN", "OFFLINE_END", "NOP"};
static inline bool is_noise(int op) { return op >= N_QDEP1 && op <= N_HDEP2; }
static inline int noise_arity(int op) { return (op == N_QDEP2 || op == N_TDEP2 || op == N_HDEP2) ? 2 : 1; }
static inline int noise_npauli(int op) {
  switch (op) {
    case N_QDEP1: return 3; case N_QDEP2: return 15; case N_QXERR: return 1; case N_QZERR: return 1;
    case N_TDEP1: return 8; case N_TDEP2: return 80; case N_TXERR: return 2; case N_TZERR: return 2;
    case N_HDEP2: return 35;
  }
  return 0;
}
// k-th Pauli (0-based) of a channel -> exponents p[4]
static inline void noise_pauli(int op, int k, int* p) {
  p[0] = p[1] = p[2] = p[3] = 0;
  int q;
  switch (op) {
    case N_QDEP1: q = k + 1; p[0] = q & 1; p[1] = q >> 1; break;
    case N_QDEP2: q = k + 1; p[0] = q & 1; p[1] = (q >> 1) & 1; p[2] = (q >> 2) & 1; p[3] = (q >> 3) & 1; break;
    case N_QXERR: p[0] = 1; break;
    case N_QZERR: p[1] = 1; break;
    case N_TDEP1: q = k + 1; p[0] = q % 3; p[1] = q / 3; break;
    case N_TDEP2: q = k + 1; p[0] = q % 3; p[1] = (q / 3) % 3; p[2] = (q / 9) % 3; p[3] = (q / 27) % 3; break;
    case N_TXERR: p[0] = 1 + k; break;
    case N_TZERR: p[1] = 1 + k; break;
    case N_HDEP2: q = k + 1; p[0] = (q % 4) & 1; p[1] = (q % 4) >> 1; p[2] = (q / 4) % 3; p[3] = (q / 4) / 3; break;
  }
}

enum LinkKind { L_CAT, L_CATBLOCK, L_OUTX, L_FINAL };
struct Link {
  int kind;
  int group = -1;
  bool ztype = true;
  T32 func;          // CAT: functional on packed sigma
  u32 mask = 0;      // OUTX
};
struct Group {
  std::string name;
  std::vector<int> recs;    // records in order
  std::vector<T32> F;       // functionals, same order
  int first_ins = -1, last_ins = -1;
};
struct Expr {
  char t;           // 'r', 'L', 'M'
  int rec = -1;
  std::vector<std::pair<int, int>> lin;   // (coef, child)
  std::vector<int> kids;
};
struct Lut {
  int base = 3, n = 0, r = 0;
  bool corrects_z = false, dense = true;
  std::vector<uint8_t> table;
  std::unordered_map<u64, std::vector<uint8_t>> sparse;
};
struct DecBlock { std::vector<int> qubits; std::vector<int> checks; };
struct Decoder {
  int kind;          // 3 = LUT3, 2 = LUT2, 1 = REPMAJ
  int id;
  int lut = -1;
  std::vector<int> targets;
  std::vector<int> syn;     // expression roots
  std::vector<int> req;     // require_zero expression roots
  bool maj = false;         // REPMAJ mode
  std::vector<DecBlock> blocks;
};
struct Detector {
  int id;
  bool ps;
  int mod;
  std::string tags;
  std::vector<std::pair<int, int>> terms;   // (coef, rec)
};
struct RateGroup { double p; double ilq; std::vector<int> locs; };
struct Block {
  int id, max_att;
  int ins_begin, ins_end;    // indices of OFFLINE_BEGIN / OFFLINE_END
  std::vector<int> qubits, qutrits;
  int rec_lo = 0, rec_hi = 0;
  std::vector<std::pair<int, std::vector<std::pair<int, int>>>> conds;   // (mod, terms)
  std::vector<RateGroup> groups;
  int loc_lo = 0, loc_hi = 0;
};
// linked measurements from one instruction up to the next Q event that cannot commute with catalyst checks
struct Window {
  bool full = false;          // their functionals span the whole syndrome space
  int end = -1;               // last instruction of the window
  std::vector<int> recs;      // records covered (all records of every group and block in the window)
  int nblockZ = 0, nblockX = 0;
};
// incremental reduced echelon basis over Z3 (vectors as T32)
struct Ech {
  std::vector<T32> rows;
  std::vector<int> piv;
  bool add(T32 v) {
    for (size_t i = 0; i < rows.size(); i++) { int cf = v.get(piv[i]); if (cf) v = t_sub(v, t_mul(rows[i], cf)); }
    if (v.zero()) return false;
    int p = __builtin_ctz(v.supp());
    if (v.get(p) == 2) v = t_neg(v);
    for (size_t i = 0; i < rows.size(); i++) { int cf = rows[i].get(p); if (cf) rows[i] = t_sub(rows[i], t_mul(v, cf)); }
    rows.push_back(v); piv.push_back(p);
    return true;
  }
};

struct Ins {
  int op;
  int t0 = 0, nt = 0;
  int rec0 = -1;
  int link = -1;
  int aux = -1;
  double rate = 0;
  int loc0 = -1;
  int tick = 0;
  int block = -1;
  bool qevent = false;       // touches Q (catalyst Paulis/TC on data, CC, links)
};

static inline std::string dirname_of(const std::string& p) {
  size_t k = p.find_last_of('/');
  return k == std::string::npos ? std::string(".") : p.substr(0, k);
}

struct Circuit {
  std::string path, dir;
  int nq = 0, nt = 0;
  bool has_cat = false;
  CatCode code;
  int init_kind = 0;
  std::vector<int> cat_data;     // position -> qutrit
  std::vector<int> cat_pos;      // qutrit -> position or -1
  int w = 0;
  std::vector<int> branchq;
  std::vector<int> outer_data, xbar, zbar;
  std::vector<Ins> ins;
  std::vector<int> tg;
  std::vector<Link> links;
  std::vector<Group> groups;
  std::vector<Expr> exprs;
  std::vector<Lut> luts;
  std::vector<Decoder> decs;
  std::vector<Detector> dets;
  std::vector<Block> blocks;
  int nrec = 0, nloc = 0, ntick = 0;
  std::vector<int> rec_ins;      // record -> instruction
  std::vector<char> rec_kind;    // 'Q' / 'T'
  std::vector<int> loc_ins;      // location -> instruction
  std::vector<double> loc_rate;
  std::vector<int> loc_line;     // location -> noise line index
  std::vector<int> line_loc0;    // noise line -> first location
  std::vector<RateGroup> main_groups;
  std::vector<int> zev;          // instructions to run in the zero phase
  std::map<std::string, int> lut_index;
  std::map<int, Window> windows;   // keyed by instruction index (first record of a CAT group, CATBLOCK)

  void build_windows() {
    if (!has_cat) return;
    int D = code.rZ + code.rX;
    int N = (int)ins.size();
    for (int i = 0; i < N; i++) {
      const Ins& x = ins[i];
      if (x.link < 0) continue;
      const Link& L = links[x.link];
      bool start = (L.kind == L_CATBLOCK) || (L.kind == L_CAT && groups[L.group].first_ins == i);
      if (!start) continue;
      Window W;
      Ech E;
      std::vector<char> gseen(groups.size(), 0);
      for (int j = i; j < N; j++) {
        const Ins& y = ins[j];
        if (y.link >= 0) {
          const Link& M = links[y.link];
          if (M.kind == L_CAT) {
            int g = M.group;
            if (!gseen[g]) {
              gseen[g] = 1;
              const Group& G = groups[g];
              for (size_t k = 0; k < G.recs.size(); k++) { E.add(G.F[k]); W.recs.push_back(G.recs[k]); }
              W.end = std::max(W.end, G.last_ins);
            }
          } else if (M.kind == L_CATBLOCK) {
            int r = M.ztype ? code.rZ : code.rX;
            for (int k = 0; k < r; k++) { T32 f; f.set(M.ztype ? k : code.rZ + k, 1); E.add(f); }
            for (int k = 0; k < y.nt; k++) W.recs.push_back(y.rec0 + k);
            if (M.ztype) W.nblockZ++; else W.nblockX++;
            W.end = std::max(W.end, j);
          } else if (M.kind == L_FINAL) break;
          // OUTX commutes with catalyst projections: continue
          if ((int)E.rows.size() == D) { W.full = true; break; }
          continue;
        }
        if (y.qevent || y.op == O_CATLOG) break;
      }
      if (D == 0) W.full = true;
      windows[i] = W;
    }
  }

  int parse_expr_tok(const std::vector<std::string>& tok, size_t& pos) {
    REQUIRE(pos < tok.size(), "expression truncated");
    const std::string& s = tok[pos];
    Expr e;
    e.t = s[0];
    if (e.t == 'r') { e.rec = atoi(s.c_str() + 1); pos++; REQUIRE(e.rec >= 0 && e.rec < nrec, "expression record out of range"); }
    else if (e.t == 'L') {
      int n = atoi(s.c_str() + 1); pos++;
      for (int i = 0; i < n; i++) { int cf = atoi(tok[pos].c_str()); pos++; int k = parse_expr_tok(tok, pos); e.lin.push_back({cf, k}); }
    } else if (e.t == 'M') {
      int n = atoi(s.c_str() + 1); pos++;
      for (int i = 0; i < n; i++) e.kids.push_back(parse_expr_tok(tok, pos));
    } else FAIL("bad expression token " + s);
    exprs.push_back(e);
    return (int)exprs.size() - 1;
  }

  int load_lut(const std::string& p0, int base) {
    std::string p = qcat_is_abs(p0) ? p0 : dir + "/" + p0;
    std::string key = p + "#" + std::to_string(base);
    auto it = lut_index.find(key);
    if (it != lut_index.end()) return it->second;
    JVal j = parse_json_file(p);
    Lut L;
    L.base = base;
    L.n = (int)j.at("n").as_int();
    L.r = (int)j.at("r").as_int();
    const JVal* cz = j.get("corrects");
    L.corrects_z = cz && cz->str == "Z";
    const JVal* dn = j.get("dense");
    L.dense = !dn || dn->b;
    if (L.dense) {
      const std::string& s = j.at("table").str;
      double sz = std::pow((double)base, L.r) * L.n;
      REQUIRE((double)s.size() == sz, "LUT " + p + ": dense table has wrong length");
      L.table.resize(s.size());
      for (size_t i = 0; i < s.size(); i++) L.table[i] = (uint8_t)(s[i] - '0');
    } else {
      for (auto& kv : j.at("entries").obj) {
        REQUIRE((int)kv.first.size() == L.r, "LUT sparse key length");
        u64 idx = 0, pw = 1;
        for (int i = 0; i < L.r; i++) { idx += (u64)(kv.first[i] - '0') * pw; pw *= base; }
        std::vector<uint8_t> c(L.n);
        REQUIRE((int)kv.second.str.size() == L.n, "LUT sparse entry length");
        for (int i = 0; i < L.n; i++) c[i] = (uint8_t)(kv.second.str[i] - '0');
        L.sparse[idx] = c;
      }
    }
    luts.push_back(std::move(L));
    lut_index[key] = (int)luts.size() - 1;
    return (int)luts.size() - 1;
  }

  void load(const std::string& p) {
    path = p;
    dir = dirname_of(p);
    std::string text = read_file(p);
    std::istringstream is(text);
    std::string raw;
    int tick = -1, cur_block = -1, lineno = 0, nnoise = 0;
    int pending_link = -1;
    std::map<std::string, int> gidx;
    while (std::getline(is, raw)) {
      lineno++;
      size_t hp = raw.find('#');
      std::string line = hp == std::string::npos ? raw : raw.substr(0, hp);
      std::istringstream ls(line);
      std::vector<std::string> tok;
      std::string t;
      while (ls >> t) tok.push_back(t);
      if (tok.empty()) continue;
      const std::string& h = tok[0];
      auto bad = [&](const std::string& m) { FAIL("PIR line " + std::to_string(lineno) + ": " + m); };
      if (h == "PIR") continue;
      if (h == "QUBITS") { nq = atoi(tok[1].c_str()); continue; }
      if (h == "QUTRITS") { nt = atoi(tok[1].c_str()); cat_pos.assign(nt, -1); continue; }
      if (h == "CATALYST") {
        std::string cp = qcat_is_abs(tok[1]) ? tok[1] : dir + "/" + tok[1];
        JVal j = parse_json_file(cp);
        const JVal* e = nullptr;
        if (j.t == JVal::ARR) { for (auto& x : j.arr) if (x.at("name").str == tok[2]) e = &x; }
        else e = &j;
        if (!e) bad("catalyst code " + tok[2] + " not found in " + cp);
        code.load(*e);
        has_cat = true;
        size_t k = 3;
        if (tok[k].rfind("init=", 0) == 0) {
          std::string iv = tok[k].substr(5);
          init_kind = iv == "omega" ? 1 : 0;
          if (iv != "omega" && iv != "plus") bad("init must be plus or omega");
          k++;
        }
        for (; k < tok.size(); k++) cat_data.push_back(atoi(tok[k].c_str()));
        if ((int)cat_data.size() != code.n) bad("catalyst data count != n");
        for (int i = 0; i < code.n; i++) {
          REQUIRE(cat_data[i] >= 0 && cat_data[i] < nt, "catalyst qutrit out of range (QUTRITS must come first)");
          cat_pos[cat_data[i]] = i;
        }
        continue;
      }
      if (h == "BRANCHES") { w = atoi(tok[1].c_str()); branchq.assign(w, -1); REQUIRE(w >= 1 && w <= 16, "BRANCHES must be 1..16"); continue; }
      if (h == "BRANCHQ") { int r = atoi(tok[1].c_str()); REQUIRE(r >= 0 && r < w, "BRANCHQ bit out of range"); branchq[r] = atoi(tok[2].c_str()); continue; }
      if (h == "OUTER") continue;
      if (h == "OUTERDATA") { for (size_t k = 1; k < tok.size(); k++) outer_data.push_back(atoi(tok[k].c_str())); continue; }
      if (h == "XBAR") { for (size_t k = 1; k < tok.size(); k++) xbar.push_back(atoi(tok[k].c_str())); continue; }
      if (h == "ZBAR") { for (size_t k = 1; k < tok.size(); k++) zbar.push_back(atoi(tok[k].c_str())); continue; }
      Ins in;
      in.tick = tick < 0 ? 0 : tick;
      in.block = cur_block;
      if (h == "TICK") {
        if (cur_block < 0) tick++;
        in.op = O_TICK; in.tick = tick < 0 ? 0 : tick;
        ins.push_back(in);
        continue;
      }
      if (h.rfind("QLINK_", 0) == 0) {
        std::string k = h.substr(6);
        Link L;
        if (k == "CAT") {
          L.kind = L_CAT;
          if (!has_cat) bad("QLINK_CAT without CATALYST");
          auto it = gidx.find(tok[1]);
          if (it == gidx.end()) { gidx[tok[1]] = (int)groups.size(); Group g; g.name = tok[1]; groups.push_back(g); it = gidx.find(tok[1]); }
          L.group = it->second;
          L.ztype = tok[2] == "Z";
          if (tok[2] != "Z" && tok[2] != "X") bad("QLINK_CAT type");
          T32 hv;
          for (size_t q = 3; q < tok.size(); q++) {
            size_t c = tok[q].find(':');
            int pos = atoi(tok[q].substr(0, c).c_str()), cf = atoi(tok[q].substr(c + 1).c_str());
            if (pos < 0 || pos >= code.n) bad("QLINK_CAT position out of range");
            hv.set(pos, mod3(hv.get(pos) + cf));
          }
          if (!code.check_functional(hv, L.ztype, L.func)) bad("QLINK_CAT check not in the row space of H_" + tok[2]);
        } else if (k == "CATBLOCK") {
          L.kind = L_CATBLOCK; L.ztype = tok[1] == "Z";
          if (!has_cat) bad("QLINK_CATBLOCK without CATALYST");
        } else if (k == "OUTX") {
          L.kind = L_OUTX;
          if ((int)tok.size() - 1 != w) bad("QLINK_OUTX needs w bits");
          for (int r = 0; r < w; r++) if (atoi(tok[1 + r].c_str()) & 1) L.mask |= 1u << r;
        } else if (k == "FINAL") {
          L.kind = L_FINAL;
          if (!has_cat) bad("QLINK_FINAL without CATALYST");
        } else bad("unknown link " + h);
        if (cur_block >= 0) bad("links are not allowed inside offline blocks");
        links.push_back(L);
        pending_link = (int)links.size() - 1;
        continue;
      }
      static std::map<std::string, int> opmap;
      if (opmap.empty()) for (int o = 0; o <= O_NOP; o++) opmap[OPNAMES[o]] = o;
      auto oit = opmap.find(h);
      if (oit == opmap.end()) bad("unknown op " + h);
      int op = oit->second;
      in.op = op;
      if (op == O_DET) {
        Detector d;
        d.id = atoi(tok[1].c_str());
        d.tags = tok[2];
        d.ps = false;
        {
          std::string tg_ = tok[2];
          size_t s = 0;
          while (s <= tg_.size()) {
            size_t e = tg_.find(',', s);
            if (e == std::string::npos) e = tg_.size();
            if (tg_.substr(s, e - s) == "PS") d.ps = true;
            s = e + 1;
          }
        }
        d.mod = tok[3] == "T" ? 3 : 2;
        for (size_t k = 4; k < tok.size(); k++) {
          size_t c = tok[k].find(':');
          int cf = atoi(tok[k].substr(0, c).c_str()), r = atoi(tok[k].substr(c + 1).c_str());
          if (r < 0 || r >= nrec) bad("DET refers to a record not yet measured");
          d.terms.push_back({cf, r});
        }
        in.aux = (int)dets.size();
        dets.push_back(d);
        ins.push_back(in);
        continue;
      }
      if (op == O_CATLOG) {
        int kind = tok[1] == "XL" ? 0 : (tok[1] == "ZL" ? 1 : (tok[1] == "CL" ? 2 : -1));
        if (kind < 0) bad("CATLOGICAL kind");
        in.aux = kind;
        in.rate = atoi(tok[2].c_str());
        in.qevent = true;
        ins.push_back(in);
        continue;
      }
      if (op == O_OFFBEGIN) {
        Block b;
        b.id = atoi(tok[1].c_str());
        b.max_att = atoi(tok[2].c_str());
        b.ins_begin = (int)ins.size();
        b.rec_lo = nrec;
        b.loc_lo = nloc;
        cur_block = (int)blocks.size();
        in.aux = cur_block;
        in.block = -1;
        blocks.push_back(b);
        ins.push_back(in);
        continue;
      }
      if (op == O_OFFEND) {
        if (cur_block < 0) bad("OFFLINE_END without BEGIN");
        Block& b = blocks[cur_block];
        int ncond = atoi(tok[2].c_str());
        size_t k = 3;
        for (int i = 0; i < ncond; i++) {
          int mod = tok[k] == "T" ? 3 : 2;
          int nterm = atoi(tok[k + 1].c_str());
          k += 2;
          std::vector<std::pair<int, int>> terms;
          for (int q = 0; q < nterm; q++, k++) {
            size_t c = tok[k].find(':');
            int cf = atoi(tok[k].substr(0, c).c_str()), r = atoi(tok[k].substr(c + 1).c_str());
            if (r < b.rec_lo || r >= nrec) bad("OFFLINE_END condition uses a record outside the block");
            terms.push_back({cf, r});
          }
          b.conds.push_back({mod, terms});
        }
        b.ins_end = (int)ins.size();
        b.rec_hi = nrec;
        b.loc_hi = nloc;
        in.aux = cur_block;
        in.block = -1;
        cur_block = -1;
        ins.push_back(in);
        continue;
      }
      if (op == O_RTDEC) {
        Decoder D;
        D.id = atoi(tok[2].c_str());
        if (tok[1] == "LUT3" || tok[1] == "LUT2") {
          D.kind = tok[1] == "LUT3" ? 3 : 2;
          size_t k = 3;
          if (tok[k] != "TABLE") bad("RTDEC: expected TABLE");
          D.lut = load_lut(tok[k + 1], D.kind);
          k += 2;
          if (tok[k] != "TARGETS") bad("RTDEC: expected TARGETS");
          int n = atoi(tok[k + 1].c_str());
          k += 2;
          for (int i = 0; i < n; i++) D.targets.push_back(atoi(tok[k + i].c_str()));
          k += n;
          if (tok[k] != "SYN") bad("RTDEC: expected SYN");
          int r = atoi(tok[k + 1].c_str());
          k += 2;
          for (int i = 0; i < r; i++) D.syn.push_back(parse_expr_tok(tok, k));
          if (k < tok.size() && tok[k] == "REQ") {
            int nr = atoi(tok[k + 1].c_str());
            k += 2;
            for (int i = 0; i < nr; i++) D.req.push_back(parse_expr_tok(tok, k));
          }
          if (luts[D.lut].n != n) bad("RTDEC: table n != number of targets");
          if (luts[D.lut].r != r) bad("RTDEC: table r != number of syndrome digits");
        } else if (tok[1] == "REPMAJ") {
          D.kind = 1;
          size_t k = 3;
          if (tok[k] != "MODE") bad("REPMAJ: expected MODE");
          D.maj = tok[k + 1] == "maj";
          k += 2;
          if (tok[k] != "NB") bad("REPMAJ: expected NB");
          int nb = atoi(tok[k + 1].c_str());
          k += 2;
          for (int b = 0; b < nb; b++) {
            if (tok[k] != "BLOCK") bad("REPMAJ: expected BLOCK");
            int n = atoi(tok[k + 1].c_str());
            k += 2;
            DecBlock B;
            for (int i = 0; i < n; i++) B.qubits.push_back(atoi(tok[k + i].c_str()));
            k += n;
            for (int i = 0; i < n - 1; i++) B.checks.push_back(parse_expr_tok(tok, k));
            D.blocks.push_back(B);
          }
        } else bad("unknown RTDEC kind");
        in.aux = (int)decs.size();
        decs.push_back(D);
        ins.push_back(in);
        continue;
      }
      // ops and noise with integer targets
      in.t0 = (int)tg.size();
      size_t k0 = 1;
      if (is_noise(op)) { in.rate = atof(tok[1].c_str()); k0 = 2; }
      for (size_t k = k0; k < tok.size(); k++) tg.push_back(atoi(tok[k].c_str()));
      in.nt = (int)tg.size() - in.t0;
      // validate ranges
      auto chkq = [&](int q) { if (q < 0 || q >= nq) bad("qubit out of range"); };
      auto chkt = [&](int q) { if (q < 0 || q >= nt) bad("qutrit out of range"); };
      if (is_noise(op)) {
        int ar = noise_arity(op);
        if (in.nt % ar) bad("noise target count");
        for (int i = 0; i < in.nt; i++) {
          int v = tg[in.t0 + i];
          bool qub = (op == N_QDEP1 || op == N_QDEP2 || op == N_QXERR || op == N_QZERR || (op == N_HDEP2 && i % 2 == 0));
          if (qub) chkq(v); else chkt(v);
        }
        in.loc0 = nloc;
        int nl = in.nt / ar;
        for (int i = 0; i < nl; i++) {
          loc_ins.push_back((int)ins.size());
          loc_rate.push_back(in.rate);
          loc_line.push_back(nnoise);
        }
        line_loc0.push_back(nloc);
        nloc += nl;
        nnoise++;
      } else if (op == O_CC) {
        if (in.nt % 3) bad("CC needs triples");
        for (int i = 0; i < in.nt; i += 3) {
          int r = tg[in.t0 + i];
          if (r < 0 || r >= w) bad("CC branch bit out of range");
          chkq(tg[in.t0 + i + 1]); chkt(tg[in.t0 + i + 2]);
          if (!has_cat || cat_pos[tg[in.t0 + i + 2]] < 0) bad("CC target is not catalyst data");
        }
        if (cur_block >= 0) bad("CC inside an offline block");
        in.qevent = true;
      } else if (op == O_CQZ || op == O_CQX) {
        if (in.nt % 2) bad("CQZ/CQX need pairs");
        for (int i = 0; i < in.nt; i += 2) {
          int r = tg[in.t0 + i];
          if (r < 0 || r >= nrec) bad("CQZ/CQX record out of range");
          chkq(tg[in.t0 + i + 1]);
        }
      } else {
        bool qutrit = op >= O_TF && op <= O_TMX;
        bool two = (op == O_CX || op == O_CZ || op == O_TSUM || op == O_TSUMI || op == O_TCZ || op == O_TCZI);
        if (two && in.nt % 2) bad("two-qudit op needs pairs");
        for (int i = 0; i < in.nt; i++) { if (qutrit) chkt(tg[in.t0 + i]); else chkq(tg[in.t0 + i]); }
        if (op == O_M || op == O_MX || op == O_TM || op == O_TMX) {
          in.rec0 = nrec;
          for (int i = 0; i < in.nt; i++) { rec_ins.push_back((int)ins.size()); rec_kind.push_back(qutrit ? 'T' : 'Q'); }
          nrec += in.nt;
          if (pending_link >= 0) {
            in.link = pending_link;
            Link& L = links[pending_link];
            bool tm = (op == O_TM || op == O_TMX);
            if (L.kind == L_CAT) {
              if (!tm || in.nt != 1) bad("QLINK_CAT needs a single-target TM/TMX");
              Group& g = groups[L.group];
              g.recs.push_back(in.rec0);
              g.F.push_back(L.func);
              if (g.first_ins < 0) g.first_ins = (int)ins.size();
              g.last_ins = (int)ins.size();
            } else if (L.kind == L_CATBLOCK) {
              if (!tm || in.nt != code.n) bad("QLINK_CATBLOCK needs TM/TMX on n2 qutrits");
            } else if (L.kind == L_OUTX) {
              if (tm || in.nt != 1) bad("QLINK_OUTX needs a single-target M/MX");
            } else if (L.kind == L_FINAL) {
              if (!tm || in.nt != code.n) bad("QLINK_FINAL needs TM/TMX on the catalyst data");
              for (int i = 0; i < code.n; i++) if (tg[in.t0 + i] != cat_data[i]) bad("QLINK_FINAL targets must be the catalyst data in code order");
            }
            in.qevent = !(L.kind == L_OUTX && L.mask == 0);
            pending_link = -1;
          }
        } else if (pending_link >= 0) bad("a QLINK must be followed by a measurement");
        if (has_cat && cur_block < 0 && (op == O_TX || op == O_TXI || op == O_TZ || op == O_TZI || op == O_TC)) {
          for (int i = 0; i < in.nt; i++) if (cat_pos[tg[in.t0 + i]] >= 0) in.qevent = true;
        }
      }
      ins.push_back(in);
    }
    if (cur_block >= 0) FAIL("unterminated OFFLINE block");
    ntick = tick + 1;
    // block qudits
    for (auto& b : blocks) {
      std::vector<char> sq(nq, 0), st(nt, 0);
      for (int i = b.ins_begin + 1; i < b.ins_end; i++) {
        const Ins& x = ins[i];
        if (x.op == O_TICK || x.op == O_DET || x.op == O_RTDEC || x.op == O_CATLOG) {
          if (x.op != O_TICK) FAIL("DET/RTDEC/CATLOGICAL inside an offline block");
          continue;
        }
        bool qutrit = (x.op >= O_TF && x.op <= O_TMX) || x.op == N_TDEP1 || x.op == N_TDEP2 || x.op == N_TXERR || x.op == N_TZERR;
        for (int k = 0; k < x.nt; k++) {
          int v = tg[x.t0 + k];
          bool isq = x.op == N_HDEP2 ? (k % 2 == 0) : !qutrit;
          if (isq) sq[v] = 1; else st[v] = 1;
        }
      }
      for (int q = 0; q < nq; q++) if (sq[q]) b.qubits.push_back(q);
      for (int q = 0; q < nt; q++) if (st[q]) b.qutrits.push_back(q);
      std::map<double, std::vector<int>> g;
      for (int l = b.loc_lo; l < b.loc_hi; l++) if (loc_rate[l] > 0) g[loc_rate[l]].push_back(l);
      for (auto& kv : g) { RateGroup rg; rg.p = kv.first; rg.ilq = kv.first < 1 ? 1.0 / std::log1p(-kv.first) : 0; rg.locs = kv.second; b.groups.push_back(rg); }
    }
    // main rate groups (locations outside blocks)
    {
      std::vector<char> inb(nloc, 0);
      for (auto& b : blocks) for (int l = b.loc_lo; l < b.loc_hi; l++) inb[l] = 1;
      std::map<double, std::vector<int>> g;
      for (int l = 0; l < nloc; l++) if (!inb[l] && loc_rate[l] > 0) g[loc_rate[l]].push_back(l);
      for (auto& kv : g) { RateGroup rg; rg.p = kv.first; rg.ilq = kv.first < 1 ? 1.0 / std::log1p(-kv.first) : 0; rg.locs = kv.second; main_groups.push_back(rg); }
    }
    // zero-phase events (main instructions only; blocks are entered through OFFLINE_BEGIN)
    {
      int depth = 0;
      for (int i = 0; i < (int)ins.size(); i++) {
        const Ins& x = ins[i];
        if (x.op == O_OFFBEGIN) { zev.push_back(i); depth++; continue; }
        if (x.op == O_OFFEND) { depth--; continue; }
        if (depth) continue;
        bool ev = x.qevent || x.op == O_RTDEC || x.op == O_CQZ || x.op == O_CQX || x.op == O_CATLOG ||
                  x.op == O_X || x.op == O_Z ||
                  ((x.op == O_TX || x.op == O_TXI || x.op == O_TZ || x.op == O_TZI || x.op == O_TC));
        if (ev) zev.push_back(i);
      }
    }
    // groups: no other Q event between first and last record
    for (auto& g : groups) {
      for (int i = g.first_ins; i <= g.last_ins; i++) {
        const Ins& x = ins[i];
        if (!x.qevent) continue;
        if (x.link >= 0 && links[x.link].kind == L_CAT && links[x.link].group == (int)(&g - &groups[0])) continue;
        FAIL("Q event inside catalyst group " + g.name + " (instruction " + std::to_string(i) + ")");
      }
    }
    build_windows();
    if (has_cat && w == 0) FAIL("a catalyst needs BRANCHES >= 1");
    for (int r = 0; r < w; r++) REQUIRE(branchq[r] >= 0 && branchq[r] < nq, "missing BRANCHQ");
  }
};
