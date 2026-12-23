# Angles between 41, 42 and 43 points

**Theorem.** No N unit vectors in five dimensions have all pairwise inner products at most s:

| N | s | So the largest possible smallest angle is below |
|---|---|---|
| 41 | 48337/100000 | 61.094266° |
| 42 | 24371/50000 | 60.828854° |
| 43 | 24569/50000 | 60.568675° |

These bounds are above 60°, so they say nothing about the kissing number itself.

Record: [10.5281/zenodo.25117968](https://doi.org/10.5281/zenodo.25117968). It explains the method and also has a Lean 4 check of the arithmetic.

- `verify.py` and `audit.py` come with the certificates. `python3 check.py angles-43 angles-42 angles-41` runs the first.
- `independent/ck_angle.py` was written separately. `python3 check.py angles-43-second` runs it.
- `degrees.py` rounds the angles exactly.
