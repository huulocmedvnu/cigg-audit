"""Rebuild config/datasets.tsv from CELLxGENE Census 2025-11-08.

Selects every dataset with >= 50 primary plasma cells and >= 500 primary epithelial cells (classes of
cell_classes.py), and records the source h5ad version id and size.
Requires: cellxgene-census 1.18.0 (tiledbsoma 2.3.0), pandas; network access; about 10 GB RAM for the obs table.
usage: python scripts/select_datasets.py config/datasets_rebuilt.tsv
"""
import subprocess
import sys
import concurrent.futures as cf

import cellxgene_census

from cell_classes import classify_label


def h5ad_bytes(version_id):
    url = f"https://datasets.cellxgene.cziscience.com/{version_id}.h5ad"
    out = subprocess.run(["curl", "-sI", url], capture_output=True, text=True).stdout
    for line in out.splitlines():
        if line.lower().startswith("content-length"):
            return int(line.split()[1])
    return -1


def main(out_path):
    census = cellxgene_census.open_soma(census_version="2025-11-08")
    obs = (census["census_data"]["homo_sapiens"].obs
           .read(value_filter="is_primary_data == True", column_names=["dataset_id", "cell_type", "disease"])
           .concat().to_pandas())
    ds = census["census_info"]["datasets"].read().concat().to_pandas().set_index("dataset_id")
    key = obs.cell_type.astype(str) + "\t" + obs.disease.astype(str)
    cls = key.map({x: classify_label(*x.split("\t")) for x in key.unique()})
    pc, epi = cls == "pc", cls == "epi"
    g = obs.assign(pc=pc, epi=epi).groupby("dataset_id")[["pc", "epi"]].sum()
    sel = g[(g.pc >= 50) & (g.epi >= 500)].join(
        ds[["dataset_version_id", "dataset_total_cell_count", "collection_name", "dataset_title"]])
    with cf.ThreadPoolExecutor(16) as ex:
        sel["bytes"] = list(ex.map(h5ad_bytes, sel.dataset_version_id))
    sel = sel.sort_values("bytes").reset_index()
    cols = ["dataset_id", "dataset_version_id", "bytes", "pc", "epi", "dataset_total_cell_count",
            "collection_name", "dataset_title"]
    sel[cols].to_csv(out_path, sep="\t", index=False)
    print(f"{len(sel)} datasets, {sel.bytes.sum() / 1e9:.1f} GB", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1])
