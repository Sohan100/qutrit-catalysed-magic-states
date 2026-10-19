"""R5F: does stim's seeded FlipSimulator give the same bits on this machine as elsewhere?  python stim_check.py"""
import hashlib, platform, sys
import numpy as np
import stim
print('stim', stim.__version__, 'numpy', np.__version__, 'python', sys.version.split()[0], platform.platform(), platform.machine())
print('stim modules', sorted(m for m in sys.modules if m.startswith('stim')))
c = stim.Circuit.generated('surface_code:rotated_memory_z', distance=3, rounds=3, after_clifford_depolarization=0.01,
                           before_measure_flip_probability=0.01, after_reset_flip_probability=0.01)
for bs in (64, 256, 1024, 16384):
    sim = stim.FlipSimulator(batch_size=bs, disable_stabilizer_randomization=True, num_qubits=c.num_qubits, seed=12345)
    sim.do(c)
    d = sim.get_detector_flips()
    print('flipsim batch %5d' % bs, hashlib.md5(np.packbits(d).tobytes()).hexdigest(), int(d.sum()))
s = c.compile_detector_sampler(seed=12345).sample(1024)
print('detsampler 1024', hashlib.md5(np.packbits(s).tobytes()).hexdigest(), int(s.sum()))
ss = np.random.SeedSequence([1, 3, 1000000, 0, 0]).generate_state(2)
print('seedseq', ss)
