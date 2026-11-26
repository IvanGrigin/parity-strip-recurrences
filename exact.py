"""Build the parity transfer from the row definition. Standard library only."""
from pathlib import Path
import json


def outgoing(width, above):
    # (new vertical mask, parity to the left of this cell)
    partial = [(above, 0)]
    for j in range(width):
        bit = 1 << j
        extended = []
        for mask, left in partial:
            if left == 0 and not (above & bit):
                extended.append((mask, left))
            extended.append((mask ^ bit, 1-left))
        partial = extended
    return [mask for mask, _ in partial]


def counts(width, length):
    edges = [outgoing(width, s) for s in range(1 << width)]
    # Number of length-n suffixes from each mask; first mask is zero.
    suffix = [1]*len(edges)
    terms = [1]
    for _ in range(length):
        suffix = [sum(suffix[t] for t in successors) for successors in edges]
        terms.append(suffix[0])
    return terms


def verify(width):
    dimension = 1 << width
    path = Path(__file__).with_name("fractions") / f"width-{width}.json"
    data = json.loads(path.read_text())
    p, q = data['numerator'], data['denominator']
    assert len(q) == dimension+1 and q[0] == 1 and abs(q[-1]) == 1
    assert len(p) <= dimension
    terms = counts(width, 2*dimension-1)
    for n in range(len(terms)):
        coef = sum(c*terms[n-i] for i,c in enumerate(q[:n+1]))
        assert coef == (p[n] if n<len(p) else 0), (width,n)
    return terms


if __name__ == "__main__":
    for w in range(1,10):
        verify(w)
        print(f"Width {w}: exact rational function verified.")
