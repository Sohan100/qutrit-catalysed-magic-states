import stim, numpy as np, hashlib
c = stim.Circuit()
c.append('R', range(20))
c.append('DEPOLARIZE1', range(20), 0.01)
c.append('X_ERROR', range(20), 0.003)
c.append('DEPOLARIZE2', range(20), 0.002)
c.append('M', range(20))
for i in range(20):
    c.append('DETECTOR', [stim.target_rec(-1 - i)])
sim = stim.FlipSimulator(batch_size=4096, disable_stabilizer_randomization=True, num_qubits=20, seed=574050 * 1000003 + 1)
sim.do(c)
d = sim.get_detector_flips()
print(stim.__version__, d.sum(), hashlib.md5(np.packbits(d).tobytes()).hexdigest())
