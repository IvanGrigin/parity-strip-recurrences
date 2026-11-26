"""Modular certificates of exact rational recurrence order; requires NumPy."""
import sys
import numpy as np

PRIME = 65521


def prefix(width, prime):
    size = 1 << width
    v = np.zeros(size, dtype=np.int64)
    v[0] = 1
    terms = []
    for _ in range(2 * size):
        terms.append(int(v.sum()) % prime)
        even, odd = v, np.zeros_like(v)
        for bit in range(width):
            e = even.reshape(-1, 2, 1 << bit)
            o = odd.reshape(e.shape)
            new_even = o[:, ::-1, :].copy()
            new_even[:, 0, :] += e[:, 0, :]
            odd = e[:, ::-1, :].copy().ravel()
            even = new_even.ravel()
        v = (even + odd) % prime
    return terms


def complexity(terms, prime):
    # Berlekamp-Massey over F_p, C[0]=1. B is the last saved connection polynomial.
    seq = np.array(terms, dtype=np.int64)
    capacity = len(terms)+1
    c = np.zeros(capacity, dtype=np.int64)
    c[0] = 1
    b = c.copy()
    length, shift, previous = 0, 1, 1
    for n in range(len(seq)):
        delta = int(c[:length+1] @ seq[n-length:n+1][::-1]) % prime
        if not delta:
            shift += 1
            continue
        old = c.copy() if 2*length <= n else None
        factor = delta * pow(previous, -1, prime) % prime
        c[shift:] = (c[shift:] - factor*b[:-shift]) % prime
        if old is not None:
            length, b, previous, shift = n+1-length, old, delta, 1
        else:
            shift += 1
    return length


if __name__ == '__main__':
    for w in map(int, sys.argv[1:] or range(1, 11)):
        if not 1 <= w <= 14:
            raise ValueError("published certificates cover widths 1 through 14")
        terms = prefix(w, PRIME)
        order = complexity(terms, PRIME)
        assert order == 1 << w, (w, order)
        print(f"Width {w}: minimal order {order}.", flush=True)
