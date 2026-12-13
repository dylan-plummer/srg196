"""Own graph6 decoder and srg test, independent of the other scripts."""
import numpy as np

def read_g6(path):
    """Own graph6 decoder (handles n<63 and 63<=n<258047)."""
    data = open(path, 'rb').read()
    lines = data.split(b'\n')
    assert len(lines) == 2 and lines[1] == b'', f'{path}: expected exactly one line + trailing newline, got {len(lines)} parts'
    s = lines[0]
    assert not s.startswith(b'>>graph6<<')
    v = [c - 63 for c in s]
    assert all(0 <= x < 64 for x in v), 'bad char'
    if v[0] == 63:
        assert v[1] != 63
        n = (v[1] << 12) | (v[2] << 6) | v[3]
        body = v[4:]
    else:
        n = v[0]
        body = v[1:]
    m = n * (n - 1) // 2
    assert len(body) == (m + 5) // 6, (len(body), (m + 5) // 6)
    bits = np.unpackbits(np.array(body, dtype=np.uint8)[:, None], axis=1)[:, 2:].ravel()
    assert not bits[m:].any(), 'nonzero padding'
    bits = bits[:m]
    A = np.zeros((n, n), dtype=np.int64)
    iu = [(i, j) for j in range(1, n) for i in range(j)]
    I = np.fromiter((i for i, j in iu), dtype=np.int64, count=m)
    J = np.fromiter((j for i, j in iu), dtype=np.int64, count=m)
    A[I, J] = bits
    A[J, I] = bits
    return A

def is_srg(A, v, k, l, mu):
    n = len(A)
    if n != v: return False
    if (np.diag(A) != 0).any() or (A != A.T).any(): return False
    if not set(np.unique(A)) <= {0, 1}: return False
    if (A.sum(1) != k).any(): return False
    I = np.eye(n, dtype=np.int64); J = np.ones((n, n), dtype=np.int64)
    return bool((A @ A == k * I + l * A + mu * (J - I - A)).all())
