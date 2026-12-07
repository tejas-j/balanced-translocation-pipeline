#!/usr/bin/env python3
"""Check the 1000 Genomes test outputs for known events, and compare against
tests/expected/ when expected tables are present.

Usage: python3 tests/compare.py tests/output
"""
import csv
import os
import sys

EXPECTED_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "expected")


def read_rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def check_known_events(outdir):
    failures = []

    # HG03729: exactly one translocation with deletion, t(3;17)(q24;p13.3)
    rows = read_rows(os.path.join(
        outdir, "1kG/HG03729/HG03729.balanced_translocations_annotated.tsv"))
    twd = [r for r in rows if r["class"] == "INTERCHROM_TRANSLOCATION_WITH_DELETION"]
    if len(twd) != 1 or twd[0]["iscn"] != "t(3;17)(q24;p13.3)":
        failures.append(f"HG03729: expected one TWD event t(3;17)(q24;p13.3), got "
                        f"{[(r['class'], r['iscn']) for r in twd]}")

    # NA20764: reciprocal translocation with near-zero microhomology at one
    # junction must be called a translocation, not an insertion
    rows = read_rows(os.path.join(
        outdir, "1kG/NA20764/NA20764.balanced_translocations_annotated.tsv"))
    hit = [r for r in rows if "DRAGEN:BND:23059:" in r["bnd_ids"]]
    if len(hit) != 1 or hit[0]["class"] != "INTERCHROM_TRANSLOCATION" \
            or hit[0]["iscn"] != "t(2;19)(p11.2;p13.3)":
        failures.append(f"NA20764: expected DRAGEN:BND:23059 as INTERCHROM_TRANSLOCATION "
                        f"t(2;19)(p11.2;p13.3), got {[(r['class'], r['iscn']) for r in hit]}")
    return failures


def compare_expected(outdir):
    # TODO: commit expected tables to tests/expected/ (same relative layout as
    # the output directory) after a reference run.
    failures, n = [], 0
    for root, _, files in os.walk(EXPECTED_DIR):
        for name in files:
            if not name.endswith(".tsv"):
                continue
            exp_path = os.path.join(root, name)
            rel = os.path.relpath(exp_path, EXPECTED_DIR)
            got_path = os.path.join(outdir, rel)
            n += 1
            if not os.path.exists(got_path):
                failures.append(f"missing output: {rel}")
            elif read_rows(exp_path) != read_rows(got_path):
                failures.append(f"differs from expected: {rel}")
    return failures, n


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else "tests/output"
    failures = check_known_events(outdir)
    exp_failures, n_expected = compare_expected(outdir)
    failures += exp_failures
    if n_expected == 0:
        print("note: no expected tables in tests/expected/; checked known events only")
    if failures:
        print("FAILED")
        for f in failures:
            print("  " + f)
        sys.exit(1)
    print(f"PASSED (known events + {n_expected} expected tables)")


if __name__ == "__main__":
    main()
