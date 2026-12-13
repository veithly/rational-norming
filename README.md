# Rational norming

Decide exactly whether samples on a finite rational grid control the
uniform norm of every polynomial of a given degree on [0, 1]. The tool
uses rational arithmetic, exchanges interpolation contacts and uses
Sturm counts to resolve the interior threshold test.

```python
from fractions import Fraction
from rational_norming import check
ok, records = check([0, Fraction(1, 2), 1], 2, Fraction(5, 4))
assert ok
```

`check(nodes, degree, loss)` returns a Boolean and a list of per-gap
records. The loss must be at least 1. A failure record includes a
rational point, a witness polynomial (ascending coefficient order)
and its value. Points and thresholds should be integers, rational
fractions, or exact decimal strings; binary floats are rejected.

Designed for modest degrees and grid sizes. It does not approximate,
fit noisy observations, or work over multidimensional domains.
Python 3.8+, standard library only.

Run `python3 -B -m unittest -v` for boundary cases, exact Sturm
counts, and exchange-versus-exhaustive comparisons.
