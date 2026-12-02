// util.h : RNG, timing, errors, a minimal JSON reader, Z3 bit-sliced vectors (protosim engine)
#pragma once
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

typedef uint64_t u64;
typedef uint32_t u32;
typedef int64_t i64;
typedef std::complex<double> cplx;

static inline double now_sec() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

struct Fatal : std::runtime_error {
  explicit Fatal(const std::string& s) : std::runtime_error(s) {}
};
#define FAIL(msg) throw Fatal(std::string(msg))
#define REQUIRE(c, msg) do { if (!(c)) throw Fatal(std::string(msg)); } while (0)

// ------------------------------------------------------------------ rng (xoshiro256**, splitmix seeding)
struct Rng {
  u64 s[4];
  static u64 splitmix(u64& x) {
    u64 z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
  explicit Rng(u64 seed = 1) { reseed(seed); }
  void reseed(u64 seed) { u64 x = seed; for (int i = 0; i < 4; i++) s[i] = splitmix(x); }
  static inline u64 rotl(u64 x, int k) { return (x << k) | (x >> (64 - k)); }
  inline u64 next() {
    u64 r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
    return r;
  }
  inline double unif() { return ((next() >> 11) + 0.5) * 0x1.0p-53; }   // in (0,1)
  inline u64 below(u64 n) { return (u64)(((__uint128_t)next() * n) >> 64); }
};

// ------------------------------------------------------------------ minimal JSON
struct JVal {
  enum T { NUL, BOOL, NUM, STR, ARR, OBJ } t = NUL;
  double num = 0;
  bool b = false;
  std::string str;
  std::vector<JVal> arr;
  std::vector<std::pair<std::string, JVal>> obj;
  const JVal* get(const std::string& k) const {
    for (auto& kv : obj) if (kv.first == k) return &kv.second;
    return nullptr;
  }
  const JVal& at(const std::string& k) const {
    const JVal* v = get(k);
    if (!v) FAIL("json: missing key " + k);
    return *v;
  }
  long long as_int() const { REQUIRE(t == NUM, "json: not a number"); return (long long)llround(num); }
};

struct JParser {
  const char* p;
  const char* e;
  JParser(const char* b, const char* e_) : p(b), e(e_) {}
  void ws() { while (p < e && (*p == ' ' || *p == '\n' || *p == '\r' || *p == '\t')) p++; }
  JVal parse() {
    ws();
    REQUIRE(p < e, "json: unexpected end");
    JVal v;
    char c = *p;
    if (c == '{') {
      v.t = JVal::OBJ; p++; ws();
      if (*p == '}') { p++; return v; }
      while (true) {
        ws(); JVal k = parse(); REQUIRE(k.t == JVal::STR, "json: key not string");
        ws(); REQUIRE(*p == ':', "json: expected :"); p++;
        JVal x = parse();
        v.obj.emplace_back(k.str, std::move(x));
        ws();
        if (*p == ',') { p++; continue; }
        REQUIRE(*p == '}', "json: expected }"); p++; break;
      }
    } else if (c == '[') {
      v.t = JVal::ARR; p++; ws();
      if (*p == ']') { p++; return v; }
      while (true) {
        v.arr.push_back(parse()); ws();
        if (*p == ',') { p++; continue; }
        REQUIRE(*p == ']', "json: expected ]"); p++; break;
      }
    } else if (c == '"') {
      v.t = JVal::STR; p++;
      while (p < e && *p != '"') {
        if (*p == '\\') {
          p++;
          char q = *p;
          if (q == 'n') v.str += '\n'; else if (q == 't') v.str += '\t'; else if (q == 'u') { v.str += '?'; p += 4; }
          else v.str += q;
          p++;
        } else v.str += *p++;
      }
      REQUIRE(p < e, "json: unterminated string");
      p++;
    } else if (c == 't') { v.t = JVal::BOOL; v.b = true; p += 4; }
    else if (c == 'f') { v.t = JVal::BOOL; v.b = false; p += 5; }
    else if (c == 'n') { v.t = JVal::NUL; p += 4; }
    else {
      v.t = JVal::NUM;
      char* end;
      v.num = strtod(p, &end);
      REQUIRE(end != p, "json: bad number");
      p = end;
    }
    return v;
  }
};

static inline std::string read_file(const std::string& path) {
  FILE* f = fopen(path.c_str(), "rb");
  if (!f) FAIL("cannot open " + path);
  std::string s;
  char buf[1 << 16];
  size_t n;
  while ((n = fread(buf, 1, sizeof buf, f)) > 0) s.append(buf, n);
  fclose(f);
  return s;
}

static inline JVal parse_json_file(const std::string& path) {
  std::string s = read_file(path);
  JParser jp(s.data(), s.data() + s.size());
  return jp.parse();
}

// ------------------------------------------------------------------ Z3 vectors of length <= 32, bit-sliced
// bit k of a set iff entry k == 1, bit k of b set iff entry k == 2
struct T32 {
  u32 a = 0, b = 0;
  T32() {}
  T32(u32 a_, u32 b_) : a(a_), b(b_) {}
  inline int get(int k) const { return (int)((a >> k) & 1) | (int)(((b >> k) & 1) << 1); }
  inline void set(int k, int v) {
    u32 m = 1u << k;
    a &= ~m; b &= ~m;
    v %= 3; if (v < 0) v += 3;
    if (v == 1) a |= m; else if (v == 2) b |= m;
  }
  inline bool zero() const { return (a | b) == 0; }
  inline u32 supp() const { return a | b; }
  inline u64 key() const { return (u64)a | ((u64)b << 32); }
  static inline T32 from_key(u64 k) { return T32((u32)k, (u32)(k >> 32)); }
  bool operator==(const T32& o) const { return a == o.a && b == o.b; }
  bool operator!=(const T32& o) const { return !(*this == o); }
};
static inline T32 t_add(T32 x, T32 y) {
  u32 t = (x.a | y.b) ^ (x.b | y.a);
  return T32((x.b | y.b) ^ t, (x.a | y.a) ^ t);
}
static inline T32 t_neg(T32 x) { return T32(x.b, x.a); }
static inline T32 t_sub(T32 x, T32 y) { return t_add(x, t_neg(y)); }
static inline T32 t_mul(T32 x, int c) { c %= 3; if (c < 0) c += 3; return c == 0 ? T32() : (c == 1 ? x : t_neg(x)); }
// negate entries on mask B
static inline T32 t_negmask(T32 x, u32 B) {
  u32 na = (x.a & ~B) | (x.b & B), nb = (x.b & ~B) | (x.a & B);
  return T32(na, nb);
}
static inline T32 t_restrict(T32 x, u32 B) { return T32(x.a & B, x.b & B); }
static inline int t_dot(T32 x, T32 y) {
  int c1 = __builtin_popcount((x.a & y.a) | (x.b & y.b));
  int c2 = __builtin_popcount((x.a & y.b) | (x.b & y.a));
  return (c1 + 2 * c2) % 3;
}
static inline std::string t_str(T32 x, int n) {
  std::string s;
  for (int k = 0; k < n; k++) s += char('0' + x.get(k));
  return s;
}
static inline int mod3(int v) { v %= 3; return v < 0 ? v + 3 : v; }

static const double PI_ = 3.14159265358979323846;
static const cplx OMEGA[3] = {cplx(1, 0), cplx(-0.5, 0.86602540378443864676), cplx(-0.5, -0.86602540378443864676)};
static inline cplx wpow(int e) { return OMEGA[mod3(e)]; }

static inline std::string fmt17(double x) {
  char buf[64];
  snprintf(buf, sizeof buf, "%.17g", x);
  return buf;
}
