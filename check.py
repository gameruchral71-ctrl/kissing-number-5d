#!/usr/bin/env python3
"""Run the checkers in this repository and report PASS or FAIL.

    python3 check.py                 quick set, about a minute
    python3 check.py main            every headline result, about 10 minutes
    python3 check.py all             everything, including the slow second checkers
    python3 check.py angles-43 ...   only the named checks
    python3 check.py --list          show all checks

A check passes only if the program exits with code 0 AND prints the line that means
"verified". Some of the published checkers exit with 0 even when they reject a
certificate, so the exit code alone is not enough.
"""
import argparse
import subprocess
import sys
import time
from pathlib import Path

import fetch

ROOT = Path(__file__).resolve().parent
PAIRS = "antipodal_pairs"
CERT = PAIRS + "/certificate/"
REF4 = PAIRS + "/checker2/ref4_verify_m.py"
OCTANTS = range(8)


def level2(kernel, checker, line):
    """A level-2 check; its witness and the zonal polynomials come from Zenodo."""
    return dict(cmd=["lasserre_level2/" + checker, "{witness_%s.json}" % kernel, "{zonal}"], expect=line)


# name -> (set, what it shows, command, text that must appear or output file to match)
CHECKS = {
    "pairs-7": ("quick", "43 points: fewer than 7 antipodal pairs (certificate C)",
                dict(cmd=[REF4, CERT + "bv3tm_k7_d8a.json"], expect="VERDICT ACCEPT")),
    "angles-43": ("quick", "43 points: some angle is below 60.568675 degrees",
                  dict(cmd=["angles/verify.py", "angles/43.json"], expect="PASS. No 43 points")),
    "angles-degrees": ("quick", "exact rounding of the three angles",
                       dict(cmd=["angles/degrees.py"], expect="43 arccos")),
    "triangles-counts": ("quick", "triangle counts of D5 and L5", dict(cmd=["triangles/main/counts.py"], same=True)),
    "triangles-referee": ("quick", "second script for the triangle theorem",
                          dict(cmd=["triangles/ref1/check.py"], same=True)),
    "triangles-checker": ("quick", "third script for the triangle theorem",
                          dict(cmd=["triangles/checker/tri.py"], same=True)),
    "pairs-6": ("main", "43 points: fewer than 6 antipodal pairs (certificate A)",
                dict(cmd=[REF4, CERT + "k6d12_a.json"], expect="VERDICT ACCEPT")),
    "pairs-7b": ("main", "43 points: fewer than 7 antipodal pairs (certificate B)",
                 dict(cmd=[PAIRS + "/checker2/ref4_verify.py", CERT + "k7d10_bb1.json"], expect="VERDICT ACCEPT")),
    "angles-42": ("quick", "42 points: some angle is below 60.828854 degrees",
                  dict(cmd=["angles/verify.py", "angles/42.json"], expect="PASS. No 42 points")),
    "angles-41": ("quick", "41 points: some angle is below 61.094266 degrees",
                  dict(cmd=["angles/verify.py", "angles/41.json"], expect="PASS. No 41 points")),
    "level2-8": ("main", "the level-2 program at kernel (8,8) cannot go below 47.4 (downloads 5 MB)",
                 level2("8_8", "lb2_check.py", "PASS: exact.")),
    "triangles-align": ("all", "numerical scan for the alignment lemma",
                        dict(cmd=["triangles/main/align_scan.py"], same=True)),
    "level2-10": ("all", "the level-2 program at kernel (10,10) cannot go below 46.05",
                  level2("10_10", "lb2_check.py", "PASS: exact.")),
    "level2-14": ("all", "the level-2 program at kernel (14,14) cannot go below 44.19",
                  level2("14_14", "lb2_check.py", "PASS: exact.")),
    "level2-16": ("all", "the level-2 program at kernel (16,16) cannot go below 43.49",
                  level2("16_16", "lb2_check.py", "PASS: exact.")),
}
for _s, _what in [("s1_gegenbauer", "Gegenbauer expansions and counts"), ("s2_seidel", "Seidel matrices, Lemma 2.2"),
                  ("s2_links", "links of D5"), ("s3_bound40", "certificate g, Lemmas 3.1 and 3.2"),
                  ("s4_reduction", "constants and root systems of Section 4"),
                  ("s5_lines_exact", "all 2^15 Seidel matrices, Lemma 5.2"),
                  ("s5_regions", "frame choices of Theorem 5.3"), ("s6_weighted", "weighted inequality, Lemma 6.2"),
                  ("independent/recheck_bound", "second script for the bound"),
                  ("independent/recheck_weighted", "second script for the weighted inequality")]:
    CHECKS["interval-" + _s.split("/")[-1].replace("_", "-")] = (
        "main" if _s == "s5_regions" else "quick", _what, dict(cmd=["interval_codes/%s.py" % _s], same=True))
for _n in (43, 42, 41):
    CHECKS["angles-%d-second" % _n] = (
        "all", "second, separately written checker for %d points" % _n,
        dict(cmd=["angles/independent/ck_angle.py", "angles/%d.json" % _n, "90"], expect="RESULT VERIFIED"))

SETS = ["quick", "main", "all"]


def exact_part(text):
    """Drop the part of s5_regions.py that samples at random and is only a sanity check."""
    return text.split("== Part 3: numeric sanity")[0]


def run(name):
    """Run one check. Return (passed, seconds, output)."""
    spec = CHECKS[name][2]
    cmd = []
    for arg in spec["cmd"]:
        if arg == "{zonal}":
            arg = str(fetch.zonal())
        elif arg.startswith("{"):
            arg = str(fetch.get("25132574", arg.strip("{}")))
        cmd.append(arg)
    start = time.time()
    # -I keeps the published scripts from importing anything out of the current directory.
    done = subprocess.run([sys.executable, "-I", *cmd], cwd=ROOT, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    out = done.stdout
    if spec.get("same"):
        saved = (ROOT / spec["cmd"][0].replace(".py", "_output.txt")).read_text()
        good = exact_part(out) == exact_part(saved)
    else:
        good = spec["expect"] in out
    return done.returncode == 0 and good, time.time() - start, out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", nargs="*", default=["quick"], help="quick, main, all, or names of checks")
    ap.add_argument("--list", action="store_true", help="list the checks and stop")
    ap.add_argument("-v", "--verbose", action="store_true", help="print the output of every checker")
    args = ap.parse_args()
    if args.list:
        for name, (group, what, _) in CHECKS.items():
            print("%-26s %-6s %s" % (name, group, what))
        return 0
    names = []
    for w in args.what:
        if w in SETS:
            names += [n for n, c in CHECKS.items() if SETS.index(c[0]) <= SETS.index(w)]
        elif w in CHECKS:
            names.append(w)
        else:
            ap.error("unknown check %r; see --list" % w)
    failed = []
    for name in dict.fromkeys(names):
        ok, secs, out = run(name)
        print("%s  %-26s %6.1f s  %s" % ("PASS" if ok else "FAIL", name, secs, CHECKS[name][1]), flush=True)
        if not ok:
            failed.append(name)
        if args.verbose or not ok:
            print(out, flush=True)
    print("%d failed: %s" % (len(failed), ", ".join(failed)) if failed else "All checks passed.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
