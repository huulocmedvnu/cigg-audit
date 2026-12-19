"""Cell lines registered as problematic (contaminated, misidentified or misclassified) in Cellosaurus, and the cell-line
results without them.
Usage: python3 problematic_lines.py CELLOSAURUS_TXT MODEL_LIST_CSV_GZ RESULTS_DIR
CELLOSAURUS_TXT: entries with a "Problematic cell line" comment (fields id, sy, ac, cc, dr), from
https://api.cellosaurus.org/search/cell-line?q=cc:"Problematic cell line"&fields=id,sy,ac,cc,dr&format=txt&rows=2000
Output: RESULTS_DIR/exploratory/problematic_lines.tsv and problematic_lines.txt"""
import csv, gzip, io, math, re, statistics as st, sys

txt, models, R = sys.argv[1:4]
norm = lambda s: re.sub(r"[^A-Z0-9]", "", s.upper())
by_name, by_model = {}, {}
for b in open(txt).read().split("\n//"):
    g = lambda k: re.findall(rf"^{k}   (.*)$", b, re.M)
    c = [x for x in g("CC") if x.startswith("Problematic cell line")]
    if g("ID") and c:
        v = (g("ID")[0], g("AC")[0], c[0].split(": ", 1)[1])
        by_name.setdefault(norm(v[0]), v)
        for m in re.findall(r"SIDM\d+", b):
            by_model[m] = v
name = {r["model_id"]: r["model_name"] for r in csv.DictReader(io.TextIOWrapper(gzip.open(models), errors="ignore"))}
read = lambda p: list(csv.DictReader(open(f"{R}/{p}"), delimiter="\t"))
look = lambda m, n: by_model.get(m) or by_name.get(norm(n))


def rho(x, y):
    def rank(v):
        o, r, i = sorted(range(len(v)), key=v.__getitem__), [0.0] * len(v), 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]: j += 1
            for k in range(i, j + 1): r[o[k]] = (i + j) / 2
            i = j + 1
        return r
    a, b = rank(x), rank(y)
    return st.correlation(a, b)


out = open(f"{R}/exploratory/problematic_lines.tsv", "w")
print("resource\tcell_line\tgroup\tcellosaurus\taccession\tcomment", file=out)
sm = open(f"{R}/exploratory/problematic_lines.txt", "w")
rna, bad = read("cell_lines/rna_lines.tsv"), set()
for r in rna:
    h = look(r["model_id"], name[r["model_id"]])
    if h:
        bad.add(r["model_id"])
        print("CellModelPassports", name[r["model_id"]], r["group"], *h, sep="\t", file=out)
for g in ("Carcinoma", "Myeloma", "BLymphoma"):
    for lab, keep in (("all", lambda r: True), ("without problematic", lambda r: r["model_id"] not in bad)):
        v = [float(r["ig_rna_tpm"]) for r in rna if r["group"] == g and keep(r)]
        print(f"{g} {lab}: lines {len(v)}\tmedian TPM {st.median(v):.2f}\tat least 10 TPM {100 * sum(x >= 10 for x in v) / len(v):.1f}%\tat least 100 TPM {100 * sum(x >= 100 for x in v) / len(v):.1f}%", file=sm)
prot = read("cell_lines/cellline_lines.tsv")
for s in sorted({r["set"] for r in prot}):
    for lab, keep in (("all", lambda r: True), ("without problematic", lambda r: r["model_id"] not in bad)):
        p = [(float(r["ig_rna_tpm"]), float(r["ig_protein_log2"])) for r in prot if r["set"] == s and r["group"] == "Carcinoma" and keep(r) and r["ig_protein_log2"] not in ("", "NaN") and r["ig_rna_tpm"] not in ("", "NaN")]
        print(f"{s} carcinoma {lab}: lines {len(p)}\tRNA-protein rho {rho(*zip(*p)):.3f}", file=sm)
enc = read("chromatin/chromatin_lines.tsv")
n = {}
for r in enc:
    h = look(r["model_id"], r["cell_line"])
    n.setdefault(r["group"], []).append((bool(h), r["active_ig_loci"] == "true"))
    if h: print("ENCODE", r["cell_line"], r["group"], *h, sep="\t", file=out)
for g, v in sorted(n.items()):
    k = [a for b, a in v if not b]
    print(f"ENCODE {g}: lines {len(v)}, both elements accessible {sum(a for _, a in v)}; without problematic {len(k)}, {sum(k)}", file=sm)
sm.close()
print(open(f"{R}/exploratory/problematic_lines.txt").read())
