#!/bin/bash
# Checks a run tree made by scripts/install.sh, from fastest to slowest:
#   1. build_sweep.py verify: the circuit builders rebuild the four final circuits byte for byte
#   2. the engine's zero mode on those circuits: noiseless shots, every detector 0, F = 1
#   3. the four final boards of notes/HANDOFF.md, which must come out exactly as recorded there
#   4. with --strat-smoke: one 2000-attempt fault-order chunk (k = 2, SD6, p = 1e-5) through the whole pipeline
#      (engine, pass decoding, growth, rcest, flagged rows) and its board, in out/sw/smoke
#   bash tests/check_install.sh <run dir> [--strat-smoke]
set -u
RUN=$(cd "${1:?usage: check_install.sh <run dir> [--strat-smoke]}" && pwd); shift
SMOKE=0; [ "${1:-}" = --strat-smoke ] && SMOKE=1
[ -x "$RUN/venv/bin/python" ] && source "$RUN/venv/bin/activate"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
S=$RUN/studies; E=$S/R12R_rtcorr/engine/protosim_r12; SW=$S/ORCH/cc/sweep
FAIL=0
pass() { echo "PASS  $1"; }
fail() { echo "FAIL  $1"; FAIL=1; }

echo "== 1. the builders rebuild the four final circuits"
rm -rf "$SW/verify"   # the previous check's rebuilds; build_sweep.py refuses to write over them
if python3 "$SW/build_sweep.py" verify > "$RUN/out_check_verify.log" 2>&1; then pass "build_sweep.py verify"
else fail "build_sweep.py verify (log: $RUN/out_check_verify.log)"; fi

echo "== 2. zero mode"
cd "$RUN/src/protosim"
for pir in R11Y_yield/pir/s10qP2/s10qcrx_SI1000_0.001.pir R12R_rtcorr/pir/s10qR25/s10qrx_SI1000_0.0005.pir \
           R12R_rtcorr/pir/s8fP2I_0.001/s8frx_SD6_0.001.pir R12R_rtcorr/pir/s8fP2IRA/s8frx_SD6_0.0005.pir; do
  if "$E" "$S/$pir" zero shots=50 > /dev/null 2>&1; then pass "zero mode $pir"; else fail "zero mode $pir"; fi
done

echo "== 3. the four final boards (yield per attempt at P <= 1e-5, 3e-6, 1e-6)"
board() {   # name, three expected row prefixes ("0.4300 (k24"), then the scoring command
  local name=$1 r1=$2 r2=$3 r3=$4; shift 4
  local out; out=$("$@" 2>&1)
  for r in "$r1" "$r2" "$r3"; do
    grep -qF -- "$r" <<< "$out" || { fail "$name: expected '$r'"; echo "$out" | sed -n 1,6p | sed 's/^/        /'; return; }
  done
  pass "$name: $r1 / $r2 / $r3"
}
C=$S/R8C_confirm
board "SI1000 1e-3" "0.4300 (k24" "0.3906 (k6" "0.3555 (k2" \
  python3 "$S/R10A_si1000g/code/score10.py" 'grow:ZM+C' "$S/R12R_rtcorr/data/histSF0cap53_P_1e3.json"
board "SD6 1e-3" "0.4356 (k15" "0.3499 (k3" "0.2881 (k1" \
  python3 "$S/R10A_si1000g/code/score10.py" 'grow:ZM+C' "$S/R12R_rtcorr/data/sd6/hist_ho1e3_PIG0_SF0c53.json"
board "SI1000 5e-4" "0.6998 (k53" "0.6939 (k15" "0.6530 (k4" \
  python3 "$C/code/score8c.py" --ours "$S/R12R_rtcorr/data/histSF0c53_R2_5.json" \
    --c3 "$C/data/cult/c3_SI1000_d3_p0.0005.json" --c5 "$C/data/cult/c3_SI1000_d5_p0.0005.json" --finj3 0.077 --finj5 0.077
board "SD6 5e-4" "0.7231 (k56" "0.6853 (k11" "0.6743 (k4" \
  python3 "$C/code/score8c.py" --ours "$S/R12R_rtcorr/data/sd6/hist_hoRAc33_PIG0_SF0c53.json" \
    --c3 "$C/data/cult/c3_uniform_d3_p0.0005.json" --c5 "$C/data/cult/c3_uniform_d5_p0.0005.json" --finj3 0.0934 --finj5 0.0936

if [ $SMOKE = 1 ]; then
  echo "== 4. one fault-order chunk end to end"
  P=0.00001; PIR=$SW/pir/sd6P_$P/s8frx_SD6_$P.pir
  [ -f "$PIR" ] || python3 "$SW/build_sweep.py" SD6 $P > "$RUN/out_check_build.log" 2>&1
  W=$S/R12R_rtcorr/out/sw/smoke/k2/sd6P_$P/q9e-07
  rm -rf "$W" "${W}f" "${W}_hoF"; mkdir -p "$W"
  STRAT_K=2 STRAT_SHOTS=2000 bash "$SW/strat/stratloop.sh" "$PIR" s8frx SD6 $P 9e-07 "$W" "${W}_hoF" none 1 \
    > "$RUN/out_check_smoke.log" 2>&1
  if bash "$SW/swboard.sh" smoke/k2 sd6P $P 9e-07 >> "$RUN/out_check_smoke.log" 2>&1 && \
     python3 -c "import json,sys; h=json.load(open(sys.argv[1])); sys.exit(0 if h['n_total']==2000 else 1)" \
       "$SW/hist/smoke/k2/sd6P_${P}_q9e-07_SF0c53.json"; then
    pass "strat chunk k=2, 2000 attempts, board built"
  else fail "strat chunk (log: $RUN/out_check_smoke.log)"; fi
fi

[ $FAIL = 0 ] && echo "ALL CHECKS PASSED" || { echo "SOME CHECKS FAILED"; exit 1; }
