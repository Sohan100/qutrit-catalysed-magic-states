"""Memory-mapped slice tables for post.slicedec.SliceDecoder (agent R3S, from R2K ktables.py).

Production caches are uncompressed .npz files (np.savez): their S.npy and M.npy members are memory-mapped in place
(zip offset + npy header), so a decoder process does not load 0.5 GB of tables into its heap.  Missing tables are
built as .npy files under the given cache path and memory-mapped afterwards.  Import before building BBPass."""
import math
import os
import zipfile

import numpy as np
import post.slicedec


def _npz_member_memmap(path, name):
    z = zipfile.ZipFile(path)
    info = z.getinfo(name)
    if info.compress_type != 0:
        raise RuntimeError('compressed member')
    with open(path, 'rb') as fh:
        fh.seek(info.header_offset)
        hdr = fh.read(30)
        n_name = int.from_bytes(hdr[26:28], 'little')
        n_extra = int.from_bytes(hdr[28:30], 'little')
        start = info.header_offset + 30 + n_name + n_extra
        fh.seek(start)
        version = np.lib.format.read_magic(fh)
        if version == (1, 0):
            shape, fortran, dtype = np.lib.format.read_array_header_1_0(fh)
        else:
            shape, fortran, dtype = np.lib.format.read_array_header_2_0(fh)
        off = fh.tell()
    return np.memmap(path, dtype=dtype, mode='r', offset=off, shape=shape, order='F' if fortran else 'C')


def _tables(self, cache_path=None, verbose=True):
    self.S = []
    self.M = []
    for r in range(self.R):
        n = self.nbits[r]
        size = (1 << n) * self.nlab
        fz = '%s.r%d.npz' % (cache_path, r)
        if os.path.exists(fz):
            try:
                self.S.append(_npz_member_memmap(fz, 'S.npy'))
                self.M.append(_npz_member_memmap(fz, 'M.npy'))
                continue
            except Exception:
                z = np.load(fz)
                self.S.append(z['S'])
                self.M.append(z['M'])
                continue
        alt = os.environ.get('R3S_TABLE_DIR')
        if alt:
            cache_path = os.path.join(alt, os.path.basename(cache_path))
        fS = '%s.r%d.S.npy' % (cache_path, r)
        fM = '%s.r%d.M.npy' % (cache_path, r)
        if not (os.path.exists(fS) and os.path.exists(fM)):
            S = np.zeros(size)
            M = np.full(size, np.float32(1e30), dtype=np.float32)
            S[0] = 1.0
            M[0] = 0.0
            ar = np.arange(size, dtype=np.int64)
            for (j, fpv, lab) in self.single[r]:
                idx = (fpv * self.nlab) | lab
                perm = ar ^ idx
                odds = math.exp(self.lo[j])
                S = S + odds * S[perm]
                np.minimum(M, M[perm] + np.float32(self.w[j]), out=M)
            del ar, perm
            tag = '.tmp%d.npy' % os.getpid()
            np.save(fS + tag, S)
            np.save(fM + tag, M)
            os.replace(fS + tag, fS)
            os.replace(fM + tag, fM)
            del S, M
        self.S.append(np.load(fS, mmap_mode='r'))
        self.M.append(np.load(fM, mmap_mode='r'))


post.slicedec.SliceDecoder.tables = _tables
