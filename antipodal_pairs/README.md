# Opposite pairs in a configuration of 43 points

**Theorem.** A kissing configuration in five dimensions with at least 6 pairs of opposite points has at most 42 points. So one with 43 or more points has at most 5 such pairs.

Paper: [10.5281/zenodo.24298324](https://doi.org/10.5281/zenodo.24298324). Lean 4 proof: [10.5281/zenodo.24383942](https://doi.org/10.5281/zenodo.24383942).

| Certificate | Proves | Degree | Check |
|---|---|---|---|
| `k6d12_a.json` (A) | the theorem | 12 | `python3 check.py pairs-6`, about 3 minutes |
| `k7d10_bb1.json` (B) | the same with 7 pairs | 10 | `python3 check.py pairs-7b`, under a minute |
| `bv3tm_k7_d8a.json` (C) | the same with 7 pairs | 8 | `python3 check.py pairs-7`, seconds |

- `checker2` uses integers and fractions only. `check.py` runs this one.
- `checker1` was written separately with SymPy. It is much slower: `python3 -I checker1/exact_bv3t_v3.py certificate/k7d10_bb1.json`. Use `exact_bv3tm.py` for certificate C, and `exact_bv3t_v3o2.py` to split certificate A into parts.
- `checker3` handles a slightly stronger statement. It reuses parts of `checker2`, so it is not independent of it.

`checker1` and `checker2` cut boxes in half by the same rule, so their box layouts are not independent.
