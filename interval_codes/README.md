# Configurations with no angle strictly between 90° and 120°

**Theorem.** Unit vectors in five dimensions whose pairwise inner products all lie in [-1, -1/2] or [0, 1/2] number at most 40. Only the root system D5 reaches 40.

The bound 41 is the case k = 0 of a theorem of Boyvalenkov, Cherkashin, Dragnev and Grabner ([arXiv:2611.08709](https://arxiv.org/abs/2611.08709)). The step to 40 and the uniqueness are ours.

Paper: [10.5281/zenodo.25527789](https://doi.org/10.5281/zenodo.25527789). The proof is written out there. These scripts check its finite steps with exact arithmetic; parts marked "sanity check" in the output use floating point.

`python3 check.py main` runs every script except `s3_cert13.py` and compares the output with the saved `*_output.txt` file. The quick set leaves out `s5_regions.py`, which takes about a minute; its last part samples at random, so that part is not compared. (`s3_cert13.py` is the search that found the certificate g. `s3_bound40.py` checks g.)
