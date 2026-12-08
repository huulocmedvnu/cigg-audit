"""Amendment 12: per-cell panel sums for Tabula Sapiens (Smart-seq2 donors) and LuCA from Census 2025-11-08.

Output: one parquet per dataset with donor, tissue, assay, cell_type, raw_sum and per-cell sums of the
Ig constant panel, the plasma markers and the epithelial reference genes.
"""
import sys
import numpy as np
import pandas as pd
import cellxgene_census
import tiledbsoma

IGC = ["IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGHD", "IGHE", "IGKC", "IGLC1",
       "IGLC2", "IGLC3", "IGLC7", "IGLL5"]
PLASMA = ["JCHAIN", "MZB1", "DERL3", "TNFRSF17"]
REF = ["EPCAM", "KRT8", "KRT18", "KRT19"]
SETS = {"ts": "53d208b0-2cfd-4366-9866-c3c6114081bc", "luca": "1e6a6ef9-7ec9-4c90-bbfb-2ad3c3165fd1"}
OBS = ["soma_joinid", "donor_id", "tissue", "tissue_general", "assay", "cell_type", "disease", "raw_sum"]

out = sys.argv[1]
census = cellxgene_census.open_soma(census_version="2025-11-08")
hs = census["census_data"]["homo_sapiens"]
genes = IGC + PLASMA + REF
for name, ds in SETS.items():
    vf = f"dataset_id == '{ds}' and is_primary_data == True"
    if name == "ts":
        obs = hs.obs.read(value_filter=vf, column_names=["donor_id", "assay"]).concat().to_pandas()
        donors = sorted(obs.loc[obs.assay == "Smart-seq2", "donor_id"].astype(str).unique())
        vf += " and donor_id in [" + ",".join(f"'{d}'" for d in donors) + "]"
    with hs.axis_query("RNA", obs_query=tiledbsoma.AxisQuery(value_filter=vf),
                       var_query=tiledbsoma.AxisQuery(
                           value_filter="feature_name in [" + ",".join(f"'{g}'" for g in genes) + "]")) as q:
        ad = q.to_anndata(X_name="raw", column_names={"obs": OBS, "var": ["feature_name"]})
    obs, X = ad.obs.reset_index(drop=True), ad.X.tocsc()
    names = list(ad.var.feature_name)
    col = lambda gs: np.asarray(X[:, [names.index(g) for g in gs if g in names]].sum(axis=1)).ravel()
    for k, gs in {"ig": IGC, "plasma": PLASMA, "ref": REF}.items():
        obs[k] = col(gs)
    obs.to_parquet(f"{out}/{name}_cells.parquet")
    print(name, len(obs), "cells", obs.assay.value_counts().head(8).to_dict(), flush=True)
