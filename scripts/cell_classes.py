"""Cell classes of the atlas analyses from cell-type labels, same rules as `classify` in src/lib.rs.

usage: python scripts/cell_classes.py census_labels.tsv config/label_classes.tsv
(input columns cell_type, disease, n: the primary cells of the Census release)
"""
import csv
import re
import sys

PLASMA = ["plasma cell", "plasmablast", "antibody secreting cell"]
OTHER = ["follicular dendritic", "erythroblast", "neuroepithelial"]
MYELOID = ["monocyte", "macrophage", "dendritic", "myeloid", "mast cell", "mast progenitor", "neutrophil", "granulocyte", "myelocyte", "basophil", "eosinophil", "kupffer", "hofbauer", "langerhans", "mononuclear phagocyte", "microglia"]
T_NK = ["t cell", "t-cell", "natural killer", "nk cell", "thymocyte", "t-regulatory", "t regulatory", "t follicular", "t-helper", "tc1 cell", "early t lineage", "gamma-delta", "hepatic pit cell"]
B = ["b cell", "b-cell", "memory b", "naive b", "pre-b-", "be cell", "centroblast", "centrocyte", "lymphocyte of b lineage"]
EPITHELIAL = ["epithelial", "keratinocyte", "hepatocyte", "enterocyte", "alveolar", "basal cell", "club", "goblet", "ductal", "luminal", "tubule", "colonocyte", "cholangiocyte", "pneumocyte", "tuft cell", "ciliated cell", "multiciliated", "deuterosomal cell", "secretory cell", "collecting duct", "intercalated cell", "renal principal cell", "acinar cell", "foveolar cell", "mucous neck cell", "mucous cell", "mucus secreting cell", "serous secreting cell", "serous cell", "urothelial cell", "urothelium", "podocyte", "enteroendocrine cell", "neuroendocrine cell", "enterochromaffin-like cell", "paneth cell", "ionocyte", "hillock cell", "brush cell of trachea", "brush cell of tracheobronchial", "m cell of gut", "microfold cell", "peptic cell", "parietal cell", "peg cell", "thyroid follicular cell", "intestinal crypt stem cell", "transit amplifying cell of", "gip cell", "pp cell", "type b pancreatic cell", "pancreatic a cell", "pancreatic d cell", "pancreatic pp cell", "pancreatic epsilon cell", "pancreatic endocrine cell", "endocrine pancreas", "salivary gland", "glandular cell", "sebocyte", "sebaceous", "merkel cell", "taste receptor cell", "papillary tips cell", "epidermal cell", "of epidermis", "squamous cell", "gut absorptive cell", "lactocyte", "hepatoblast"]
NOT_CARCINOMA = ["lymphoma", "leukemia", "leukaemia", "myeloma", "melanoma", "sarcoma", "glioma", "blastoma"]


def classify_label(label, disease=""):
    c, d = str(label).lower(), str(disease).lower()

    def has(keys):
        return any(k in c for k in keys)

    def word(keys):
        return any(re.search(r"(?<![^\W_])" + re.escape(k), c) for k in keys)

    if has(PLASMA):
        return "pc"
    if has(OTHER):
        return "other"
    if has(MYELOID):
        return "mye"
    if "fibroblast" in c:
        return "fib"
    if "endothelial" in c or "vasa recta" in c:
        return "endo"
    if "intraepithelial lymphocyte" in c or word(T_NK):
        return "tnk"
    if word(B):
        return "b"
    if "malignant" in c or "neoplastic" in c:
        return "epi" if ("carcinoma" in d or "cancer" in d) and not any(k in d for k in NOT_CARCINOMA) else "other"
    if has(EPITHELIAL):
        return "epi"
    return "fib" if "stromal" in c else "other"


if __name__ == "__main__":
    out = {}
    for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
        tumour = "malignant" in r["cell_type"] or "neoplastic" in r["cell_type"]
        key = (r["cell_type"], r["disease"] if tumour else "")
        out[key] = classify_label(*key)
    with open(sys.argv[2], "w") as f:
        f.write("cell_type\tdisease\tclass\n")
        f.writelines(f"{a}\t{b}\t{c}\n" for (a, b), c in sorted(out.items()))
