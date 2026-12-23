# Kissing number in five dimensions: certificates and checkers

[![checks](https://github.com/gameruchral71-ctrl/kissing-number-5d/actions/workflows/checks.yml/badge.svg)](https://github.com/gameruchral71-ctrl/kissing-number-5d/actions/workflows/checks.yml) [![License: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)

How many unit balls can touch one unit ball in five-dimensional space without overlapping? This number, τ₅, is not known. It is at least 40. The best published upper bound is 44 (Mittelmann and Vallentin, 2010), and a 2026 preprint by T. S. Tomar ([10.5281/zenodo.23638108](https://doi.org/10.5281/zenodo.23638108)) gives 43.

**Nothing here changes those bounds.** This repository collects our side results about five-dimensional configurations, with the exact certificates behind them and programs that check them on your own computer. Every checker file is an unchanged copy from a public Zenodo record.

The results were found with AI models, in a project directed by Uchral Nyam-Osor. AI checkers reviewed them. No human expert has refereed them. If you find a mistake, please [open an issue](https://github.com/gameruchral71-ctrl/kissing-number-5d/issues).

## Try it

You need Python 3.10 or newer.

```bash
git clone https://github.com/gameruchral71-ctrl/kissing-number-5d && cd kissing-number-5d
pip install -r requirements.txt
python3 check.py            # quick set, about a minute
python3 check.py main       # adds the longer checks, about 10 minutes
python3 check.py --list     # every check and what it shows
```

You should see one `PASS` line per check and `All checks passed.` at the end.

## What is here

"Configuration" means a set of unit vectors in five dimensions with every two at least 60° apart, unless the line says otherwise.

| Folder | Result | How it is checked | Paper |
|---|---|---|---|
| [`antipodal_pairs`](antipodal_pairs) | A configuration of 43 or more points has at most 5 pairs of opposite points. | Exact certificate, separate checkers; also proved in Lean 4 | [note](https://doi.org/10.5281/zenodo.24298324), [Lean](https://doi.org/10.5281/zenodo.24383942) |
| [`angles`](angles) | Any 41, 42 or 43 points on the sphere include two closer than 61.094266°, 60.828854° or 60.568675°. | Exact certificates, two separate checkers; arithmetic also checked in Lean 4 | [record](https://doi.org/10.5281/zenodo.25117968) |
| [`lasserre_level2`](lasserre_level2) | How far one known method can go: the level-2 semidefinite program, as defined in the package of de Laat, Leijenhorst and de Muinck Keizer, cannot prove 43 with kernel (14,14) or 42 with kernel (16,16). | Exact witnesses, two separate checkers | [record](https://doi.org/10.5281/zenodo.25132574), [Lean](https://doi.org/10.5281/zenodo.25460068) for (12,12) |
| [`interval_codes`](interval_codes) | A configuration with no angle strictly between 90° and 120° has at most 40 points, and only the root system D5 reaches 40. (At most 41 is a special case of a theorem of Boyvalenkov, Cherkashin, Dragnev and Grabner, [arXiv:2611.08709](https://arxiv.org/abs/2611.08709). The step to 40 and the uniqueness are ours.) | Written proof; scripts check its finite steps | [paper](https://doi.org/10.5281/zenodo.25527789) |
| [`triangles`](triangles) | A configuration has at most 80 triples of points that add up to zero, and only D5 reaches 80. | Written proof; scripts are numerical sanity checks | [paper](https://doi.org/10.5281/zenodo.25535547) |

Three more results are on Zenodo only:

- [Two translates of a lattice](https://doi.org/10.5281/zenodo.25480821): a sphere packing whose centres are a lattice and one shifted copy of it has at most 40 contacts per sphere. Written proof, no code.
- [Only acute angle 60°](https://doi.org/10.5281/zenodo.25504619): a configuration in which every acute angle is exactly 60° has at most 40 points. Written proof, no code.
- [Inner products in [c, 1/2]](https://doi.org/10.5281/zenodo.25568120): for every c > 0 there are at most 8 such points, while c = 0 allows 10. Its exact scripts come with the record: `python3 fetch.py 25568120`.

The Lean 4 projects are too large to copy here. [`lean`](lean) says what each one proves and how to download and build it.

## Checking a certificate by hand

The programs behind `check.py` can be run directly. For example:

```bash
python3 antipodal_pairs/checker2/ref4_verify_m.py antipodal_pairs/certificate/k6d12_a.json
python3 angles/independent/ck_angle.py angles/43.json 90
```

Read the last line. The first program prints `VERDICT ACCEPT` or `VERDICT REJECT`, and exits with code 0 in both cases. `check.py` looks at the line as well as the exit code.

To see that a checker does reject bad input, damage the certificate on purpose:

```bash
python3 antipodal_pairs/checker2/ref4_verify_m.py antipodal_pairs/certificate/bv3tm_k7_d8a.json --tamper psd
```

## Plans

- Add each new five-dimensional result here when it is published, together with its checker.
- Document one certificate format and write one checker that reads every three-point certificate here.
- Build the Lean projects automatically, so that new Lean and Mathlib versions are tested.
- Add a small tool that checks any list of points exactly.

The long-term aim is to help close the gap between 40 and 43. Bug reports, second implementations and corrections are welcome; see [CONTRIBUTING.md](CONTRIBUTING.md).

## Files

- `check.py` runs the checkers. `fetch.py` downloads the large files from Zenodo and checks their MD5 sums. `records.json` lists them.
- `SOURCES.sha256` has the hash of every file copied from Zenodo, and [SOURCES.md](SOURCES.md) says which record each folder comes from.
- `tests/` checks the hashes and checks that damaged certificates are rejected. Run it with `python3 -m pytest`.

## Credit

- The bound 43 and A(4, arccos 1/3) = 14 are due to T. S. Tomar. We claim no priority for either.
- The three-point bound is due to C. Bachoc and F. Vallentin. The level-2 program and its zonal polynomial files are due to D. de Laat, N. Leijenhorst and W. H. H. de Muinck Keizer ([arXiv:2404.18794](https://arxiv.org/abs/2404.18794)).
- For configurations with no angle strictly between 90° and 120°, the bound 41 is the case k = 0 of a theorem of P. Boyvalenkov, D. Cherkashin, P. Dragnev and P. Grabner ([arXiv:2611.08709](https://arxiv.org/abs/2611.08709)).
- The kernel positivity proofs in two of the Lean projects are adapted from alejandrozarco's development ([10.5281/zenodo.24145124](https://doi.org/10.5281/zenodo.24145124), Apache License 2.0).
- The final angle certificates and the main argument of the triangle theorem were found by Astra 6.3 (OpenAI). Most other code, certificates and text were produced with Claude (Anthropic). Each paper says who did what.

## License

New code in this repository (`check.py`, `fetch.py`, `tests/`) is under the [MIT license](LICENSE). Files copied from Zenodo are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), as in their records. See [SOURCES.md](SOURCES.md).
