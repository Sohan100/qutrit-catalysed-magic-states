# cloud batch of forced-core IS chunks (agent R7F_lowP): cloudrun.sh <tag> <pir> <key> <q> <n per chunk> <seed0> <nchunks> <beta>
set -u
tag=$1; pir=$2; key=$3; q=$4; n=$5; s0=$6; nc=$7; beta=$8
R=@QCAT_ROOT@/data/R7F_lowP; E=@QCAT_ROOT@/root/home/claude/work/protosim/engine/protosim_v9
mkdir -p $R/cout
for i in $(seq 0 $((nc - 1))); do
  s=$((s0 + i)); pre=$R/cout/${tag}_s$s
  [ -f $pre.w.npz ] && continue
  nice -n 10 python3 $R/code/isgen.py $R/fam/$key.fam.json $pir $n $s $beta $pre > /dev/null || exit 1
  nice -n 10 $E $pir direct shots=$n seed=$s abort=1 logf=1 forcemulti=$pre.force per=1 out=$pre.jsonl > $pre.engine.json || exit 1
  nice -n 10 python3 $R/code/dec_is.py $pir $pre.jsonl $q $R/fam/$key.f1.json $pre.dec.npz > $pre.dec.log 2>&1 || exit 1
  nice -n 10 python3 $R/code/isw.py $R/fam/$key.fam.json $pir $pre.gen.json $pre.jsonl $pre.dec.npz $pre.w.npz > $pre.w.log 2>&1 || exit 1
  rm -f $pre.jsonl $pre.force $pre.cores.jsonl
done
echo finished > $R/cout/${tag}.done
