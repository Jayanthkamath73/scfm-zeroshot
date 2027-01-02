import os
import yaml
import scanpy as sc

folder = os.environ["BIGWORK"] + "/scfm"
cfg = yaml.safe_load(open("configs/preprocessing.yaml"))


def save(adata, name):
    """Draw the UMAP of X_emb and save the embedding file."""
    seed = cfg["seed"]
    print("embedding:", adata.obsm["X_emb"].shape)
    adata.write_h5ad(folder + "/embeddings/" + name + ".h5ad")
    print("embedding saved")

    sc.pp.neighbors(adata, use_rep="X_emb", n_neighbors=cfg["knn_k"], random_state=seed)
    sc.tl.umap(adata, random_state=seed)
    shuffled = adata.obs.sample(frac=1, random_state=seed).index
    fig = sc.pl.umap(adata[shuffled], color=["batch", "cell_type"], return_fig=True)
    fig.savefig(folder + "/results/umap_" + name + ".png", dpi=150, bbox_inches="tight")
    print("picture saved")
