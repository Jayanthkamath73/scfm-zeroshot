import os
import yaml
import scanpy as sc

name = "hvg__pbmc12k_filtered"
folder = os.environ["BIGWORK"] + "/scfm"
cfg = yaml.safe_load(open("configs/preprocessing.yaml"))

adata = sc.read_h5ad(folder + "/data/processed/pbmc12k_filtered.h5ad")

# 1. make cells comparable
sc.pp.normalize_total(adata, target_sum=cfg["target_sum"])
sc.pp.log1p(adata)

# 2. the HVG embedding
sc.pp.highly_variable_genes(adata, n_top_genes=cfg["n_hvg"])
hvg = adata[:, adata.var["highly_variable"]]
adata.obsm["X_emb"] = hvg.X.toarray()
print("embedding:", adata.obsm["X_emb"].shape)

# 3. the picture
sc.pp.neighbors(adata, use_rep="X_emb", n_neighbors=cfg["knn_k"], random_state=cfg["seed"])
sc.tl.umap(adata, random_state=cfg["seed"])
shuffled = adata.obs.sample(frac=1, random_state=cfg["seed"]).index
fig = sc.pl.umap(adata[shuffled], color=["batch", "cell_type"], return_fig=True)
fig.savefig(folder + "/results/umap_" + name + ".png", dpi=150, bbox_inches="tight")

adata.write_h5ad(folder + "/embeddings/" + name + ".h5ad")
print("saved")
