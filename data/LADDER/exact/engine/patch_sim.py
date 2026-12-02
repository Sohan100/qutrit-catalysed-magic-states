import sys
p = sys.argv[1]
s = open(p).read()


def rep(a, b, cnt=1):
    global s
    assert s.count(a) == cnt, (a, s.count(a))
    s = s.replace(a, b)


rep("  bool record_rt = false;\n",
    "  bool record_rt = false;\n"
    "  // LADDER exact (private copy): path probability and hash of the engine's random choices, footprint of Q events\n"
    "  double logP = 0;\n"
    "  u64 phash = 1469598103934665603ULL;\n"
    "  bool foot = false;\n"
    "  std::string footstr;\n"
    "  std::vector<int> fired_vals;\n"
    "  int cur_tick = 0;\n"
    "  void choice(double p, u64 v) { logP += std::log(p > 0 ? p : 1e-300); "
    "phash = (phash ^ (v + 0x9e3779b97f4a7c15ULL)) * 1099511628211ULL; }\n")
rep("    rt_flips.clear();\n  }\n",
    "    rt_flips.clear();\n    logP = 0; phash = 1469598103934665603ULL; footstr.clear(); fired_vals.clear();\n  }\n")
FOLD = '    trace("INFO fold x=%s z=%s\\n", t_str(a, C.code.n).c_str(), t_str(b, C.code.n).c_str());\n'
rep(FOLD, FOLD + '    if (foot) footstr += "F" + std::to_string(cur_tick) + ":" + t_str(a, C.code.n) + ":" + t_str(b, C.code.n) + " ";\n')
rep("      if (qx[q]) L.X1 |= bit;\n",
    "      if (qx[q]) L.X1 |= bit;\n"
    '      if (foot && qx[q]) footstr += "C" + std::to_string(cur_tick) + ":" + std::to_string(pos) + " ";\n'
    '      if (foot && (tx[t] || tz[t])) footstr += "P" + std::to_string(cur_tick) + ":" + std::to_string(pos) + ":" + '
    'std::to_string((int)tx[t]) + std::to_string((int)tz[t]) + " ";\n')
rep("    if (applied) dirty = true;\n    if (record_rt && !flipped.empty())",
    '    if (applied) dirty = true;\n    if (foot && applied) footstr += "R" + std::to_string(D.id) + " ";\n'
    "    if (record_rt && !flipped.empty())")
rep("        if (fa) report_window(prob, in.tick);\n        group_vals[g] = out;\n",
    "        if (fa) report_window(prob, in.tick);\n"
    "        { u64 hv = 7; for (int o : out) hv = hv * 3 + (u64)o; choice(prob, hv); }\n"
    "        group_vals[g] = out;\n")
rep("      T32 ideal = L->ztype ? t_add(cc.repx(s), cvec) : t_add(t_neg(cc.repz(s)), cvec);\n",
    "      T32 ideal = L->ztype ? t_add(cc.repx(s), cvec) : t_add(t_neg(cc.repz(s)), cvec);\n"
    "      choice(prob * std::pow(3.0, -(double)ker.size()), ideal.key());\n")
rep("      int s = Q.outx(L->mask, rng, prob);\n",
    "      int s = Q.outx(L->mask, rng, prob);\n      choice(prob, (u64)s + 11);\n")
rep("      if (!Q.final_check(rng, R, why_, max_work)) { unsupported(why_); return; }\n      const CatCode& cc = C.code;\n",
    "      if (!Q.final_check(rng, R, why_, max_work)) { unsupported(why_); return; }\n      const CatCode& cc = C.code;\n"
    "      choice(R.Pm, R.m_true.key()); choice(R.Pu, (u64)R.u + 1000003ULL);\n")
rep("      fired_dets.push_back(d.id);\n", "      fired_dets.push_back(d.id);\n      fired_vals.push_back(s);\n")
rep("    next_pc = pc + 1;\n    cur_pc = pc;\n", "    next_pc = pc + 1;\n    cur_pc = pc;\n    cur_tick = in.tick;\n")
open(p, 'w', newline='\n').write(s)
print('patched', p)
