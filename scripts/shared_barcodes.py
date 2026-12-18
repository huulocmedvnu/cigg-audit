"""Cell barcodes shared between xenograft libraries of one series or of two series with the same model.
usage: shared_barcodes.py <config/pdx_samples.tsv> <xeno dir> <out.tsv> [minimum fraction, default 0.1]
Lists every pair of libraries that shares at least the given fraction of the barcodes of the smaller library."""
import gzip
import itertools
import os
import sys

table, root, out = sys.argv[1:4]
cut = float(sys.argv[4]) if len(sys.argv) > 4 else 0.1
libs = {}
for l in open(table).read().splitlines()[1:]:
    p = l.split("\t")[2].rstrip("_.")
    f = f"{root}/{p}/barcodes.tsv.gz"
    if os.path.exists(f):
        libs[p] = {x.strip().split("-")[0] for x in gzip.open(f, "rt")}
with open(out, "w") as w:
    w.write("library_a\tlibrary_b\tshared_barcodes\tbarcodes_a\tbarcodes_b\tshared_fraction_of_smaller\n")
    for a, b in itertools.combinations(sorted(libs), 2):
        n = len(libs[a] & libs[b])
        s = round(n / min(len(libs[a]), len(libs[b])), 3)
        if s >= cut:
            w.write(f"{a}\t{b}\t{n}\t{len(libs[a])}\t{len(libs[b])}\t{s}\n")
print(len(libs), "libraries")
