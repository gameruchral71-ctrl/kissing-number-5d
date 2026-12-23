# Lean 4 proofs

These projects are too large to copy here, so they stay on Zenodo. `python3 fetch.py <record>` downloads one and checks its MD5 sums. All of them use only the standard axioms (`propext`, `Classical.choice`, `Quot.sound`), with no `sorry` and no `native_decide`.

| Record | What Lean proves | What is not in Lean |
|---|---|---|
| [24383942](https://doi.org/10.5281/zenodo.24383942) | `PC.paircap5R`: a kissing configuration with at least 6 pairs of opposite points has at most 42 points. | Nothing; the theorem has no hypotheses. |
| [24223088](https://doi.org/10.5281/zenodo.24223088) | `CT1.A4_third_eq_14`: at most 14 unit vectors in four dimensions have pairwise inner products at most 1/3. T. S. Tomar proved this first; this is a second proof. | Nothing; the theorem has no hypotheses. |
| [25460068](https://doi.org/10.5281/zenodo.25460068) | `LS.v_las2_12_12`: every feasible point of the level-2 program with kernel (12,12) has value at least 44.195. | That the polynomial tables are the right zonal polynomials. |
| [25117968](https://doi.org/10.5281/zenodo.25117968) | `AL.cert41`, `AL.cert42`, `AL.cert43`: the arithmetic of the angle certificates. | The criterion that turns the arithmetic into a bound. |

Each record has build instructions. The builds need a lot of memory: up to about 10 GB for a single file.

This repository's checks do not build the Lean projects.
