"""Verify 45 polynomial identities by multiplication after rebuilding the entries."""
from pathlib import Path
import numpy as np
import verifier
import jets

if not __debug__:
    raise RuntimeError("Enable assertions.")
PRIME = 1297
FILE = Path(__file__).with_name('products.npz')

def coefficients(rows, precision):
    """Integer coefficient matrices from a rectangular list of nmod_poly."""
    w = len(rows[0])
    Y = np.zeros((len(rows), w, precision), dtype=np.int64)
    for i, row in enumerate(rows):
        assert len(row) == w
        for j, entry in enumerate(row):
            a = entry.truncate(precision).coeffs()
            Y[i, j, :len(a)] = list(map(int, a))
    assert Y.min() >= 0 and Y.max() < PRIME
    return np.ascontiguousarray(Y.transpose(2, 0, 1))

def check(rows, d, r, indices, C):
    """For the indicated rows verify A C = delta^h I modulo delta^(h+1)."""
    h = len(C) - 1
    w = len(rows[0])
    assert 0 <= h < d and len(set(indices.tolist())) == r == len(indices)
    assert min(indices) >= 0 and max(indices) < len(rows)
    assert indices.dtype.kind in "iu" and C.dtype.kind in "iu"
    assert C.shape == (h+1, w, r) and C.min() >= 0 and C.max() < PRIME
    assert (h+1)*w*PRIME**2 < 2**63
    C = np.ascontiguousarray(C, dtype=np.int64)
    A = coefficients([rows[i] for i in indices], h+1)
    for k in range(h+1):
        product = sum(A[j] @ C[k-j] for j in range(k+1))
        expected = np.eye(r, dtype=np.int64) if k == h else 0
        assert np.all((product - expected) % PRIME == 0), k
    return h

def run():
    assert jets.p == PRIME
    seen = set()
    with np.load(FILE,allow_pickle=False) as archive:
        def witness(p, name, rows, d, target):
            key = str(p)+'_'+name
            assert key not in seen
            h = check(rows,d,target,archive[key+'_rows'],archive[key+'_C'])
            seen.add(key)
            print('product',key,'size',target,'exponent',h,flush=True)
        for p in range(25,30):
            verifier.controle(p,witness=witness)
        assert len(seen)==45 and len(archive.files)==90
    print('45 polynomial identities verified')

if __name__ == '__main__':
    run()
