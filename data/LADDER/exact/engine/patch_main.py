import sys
p = sys.argv[1]
s = open(p).read()
anchor = '    FAIL("unknown mode " + mode);\n'
assert s.count(anchor) == 1
add = r'''    if (mode == "multi") {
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
      FILE* f = out ? out : stdout;
      Agg A;
      double t0 = now_sec();
      for (long long j = jlo; j < jhi; j++) {
        for (long long k = 0; k < per; k++) {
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
'''
s = s.replace(anchor, add + anchor)
open(p, 'w', newline='\n').write(s)
print('ok')
