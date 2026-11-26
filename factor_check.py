"""Optional exact factorisation check of the nine published denominators."""
import json
from pathlib import Path
from flint import fmpz_poly

for width in range(1, 10):
    path = Path(__file__).with_name("fractions") / f"width-{width}.json"
    denominator = fmpz_poly(json.loads(path.read_text())["denominator"])
    _, factors = denominator.factor()
    assert [(poly.degree(), power) for poly, power in factors] == [(1 << width, 1)]
    print(f"Width {width}: irreducible over Q, degree {1 << width}.")
