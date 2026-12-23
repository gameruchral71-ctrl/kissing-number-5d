# How far the level-2 program can go

The bound 43 in Tomar's preprint comes from a semidefinite program called the level-2 Lasserre program. Its size is set by two kernel degrees. These witnesses prove a floor under the value of the program as defined in the package of de Laat, Leijenhorst and de Muinck Keizer. They use its pointwise version, so any sum-of-squares degree is covered.


| Kernel | Value is at least | So it cannot prove |
|---|---|---|
| (8, 8) | 47.400995 | τ₅ ≤ 46 |
| (10, 10) | 46.059282 | τ₅ ≤ 45 |
| (14, 14) | 44.195008 | τ₅ ≤ 43 |
| (16, 16) | 43.495309 | τ₅ ≤ 42 |

This is a statement about the method, not about τ₅. It says nothing about larger kernels.

Record: [10.5281/zenodo.25132574](https://doi.org/10.5281/zenodo.25132574). The program and the zonal polynomial files are by de Laat, Leijenhorst and de Muinck Keizer ([arXiv:2404.18794](https://arxiv.org/abs/2404.18794)).

- `lb2_check.py` uses the standard library only.
- `lb2_own2.py` was written separately and needs `python-flint`.

```bash
python3 check.py level2-8     # downloads 5 MB, then about 3 minutes
```

To run the second checker, download the files first:

```bash
python3 -c "import fetch; print(fetch.get('25132574', 'witness_8_8.json'), fetch.zonal())"
python3 lasserre_level2/lb2_own2.py data/25132574/witness_8_8.json data/zonal/5
```

`level2-16` can take hours. Setting `LB2_FLINT=1` makes `lb2_check.py` faster if `python-flint` is installed.
