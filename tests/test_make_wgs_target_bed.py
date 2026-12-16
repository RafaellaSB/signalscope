#!/usr/bin/env python3
"""Tests for make_wgs_target_bed.py on the synthetic GTF of test_region_annotate.py.
  python3 tests/test_make_wgs_target_bed.py
"""
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
sys.path.insert(0, HERE)
import region_annotate as ra  # noqa: E402
from test_region_annotate import GTF  # noqa: E402

SCRIPT = os.path.join(HERE, "..", "scripts", "make_wgs_target_bed.py")
FAIL = []


def check(name, got, want):
    if got != want:
        FAIL.append(name)
        print("FAIL %s: got %r, want %r" % (name, got, want))
    else:
        print("ok   %s" % name)


def run(d, idx, gt, *extra):
    out = os.path.join(d, "t.bed")
    p = subprocess.run([sys.executable, SCRIPT, "--index", idx, "--gene_table", gt, "--out", out] + list(extra),
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    rows = [l.split("\t") for l in open(out).read().splitlines()] if p.returncode == 0 else []
    return p, [(r[0], int(r[1]), int(r[2]), r[3]) for r in rows]


with tempfile.TemporaryDirectory() as d:
    g = os.path.join(d, "t.gtf")
    open(g, "w").write(GTF)
    idx = os.path.join(d, "idx.tsv.gz")
    ra.build_index(g, idx)
    gt = os.path.join(d, "gt.tsv")
    open(gt, "w").write("gene\tconfidence\tmoi\nFWD\tgreen\tAD\nALT\tgreen\tAR\nNOTTHERE\tgreen\tAD\nREV\tred\tAD\n")

    p, rows = run(d, idx, gt, "--regions", "genes", "--flank", "500")
    check("genes: exit 0", p.returncode, 0)
    check("genes: FWD and ALT only (green, found)", [r[3] for r in rows], ["FWD", "ALT"])
    check("genes: FWD span +-500, 0-based start", rows[0][:3], ("chr1", 499, 3700))
    check("genes: ALT whole gene span, not its MANE transcript", rows[1][:3], ("chr1", 19499, 30500))
    check("genes: missing gene reported", "NOTTHERE" in p.stderr, True)

    p, rows = run(d, idx, gt, "--regions", "exons", "--pad", "20")
    check("exons: FWD 3 coding exons + stop codon, ALT 1", [r[3] for r in rows], ["FWD", "FWD", "FWD", "FWD", "ALT"])
    check("exons: first FWD coding exon +-20", rows[0][:3], ("chr1", 1029, 1120))
    check("exons: stop codon +-20 included", ("chr1", 3076, 3119) in [r[:3] for r in rows], True)

    empty = os.path.join(d, "none.tsv")
    open(empty, "w").write("gene\tconfidence\tmoi\nNOTTHERE\tgreen\tAD\n")
    p, rows = run(d, idx, empty)
    check("no gene found: stops", p.returncode != 0, True)

print("\n%d failed" % len(FAIL))
sys.exit(1 if FAIL else 0)
