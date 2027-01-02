import os
import yaml
import pandas as pd
import scanpy as sc
import scib_metrics as sm
from scib_metrics.nearest_neighbors import pynndescent
from sklearn.decomposition import PCA

folder = os.environ["BIGWORK"] + "/scfm"
cfg = yaml.safe_load(open("configs/preprocessing.yaml"))
dataset = "pbmc12k_filtered"
methods = ["hvg", "scvi","scgpt"]


def load(method):
    adata = sc.read_h5ad(folder + "/embeddings/" + method + "__" + dataset + ".h5ad")
    return adata.obsm["X_emb"], adata.obs["cell_type"].values, adata.obs["batch"].values

def shrink(X):
    n = min(cfg["n_pcs"], X.shape[1])
    return PCA(n_components=n, random_state=cfg["seed"]).fit_transform(X)

reference, _, _ = load("hvg")

def cluster(X, cell_type):
    scores = []
    for seed in range(5):
        knn = pynndescent(X, n_neighbors=cfg["knn_k"], random_state=seed)
        scores.append(sm.nmi_ari_cluster_labels_leiden(knn, cell_type, seed=seed))
    return pd.DataFrame(scores)


rows = []
for method in methods:
    X, cell_type, batch = load(method)
    knn = pynndescent(X, n_neighbors=cfg["knn_k"], random_state=cfg["seed"])
    knn90 = pynndescent(X, n_neighbors=90, random_state=cfg["seed"])
    clusters = cluster(X, cell_type)

    rows.append({
        "method": method,
        "NMI": clusters["nmi"].mean(),
        "NMI std": clusters["nmi"].std(),
        "ARI": clusters["ari"].mean(),
        "ARI std": clusters["ari"].std(),
        "ASW": sm.silhouette_label(X, cell_type),
        "ASW-batch": sm.silhouette_batch(X, cell_type, batch),
        "graph conn": sm.graph_connectivity(knn, cell_type),
        "PCR": sm.pcr_comparison(shrink(reference), shrink(X), batch, categorical=True),
        "BRAS": sm.bras(X, cell_type, batch),
        "sBEE": sm.sbee(knn90, X, batch, cell_type),
    })
    print(method, "done")

table = pd.DataFrame(rows).set_index("method").round(3)
print(table.T)
table.to_csv(folder + "/results/scores__" + dataset + ".csv")
