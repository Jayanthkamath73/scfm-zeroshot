import scanpy as sc
import scvi
from common import cfg, folder, save

scvi.settings.seed = cfg["seed"]

adata = sc.read_h5ad(folder + "/data/processed/pbmc12k_filtered.h5ad")

scvi.model.SCVI.setup_anndata(adata, batch_key="batch")
model = scvi.model.SCVI(adata, n_layers=2, n_latent=30, gene_likelihood="nb")
model.train(max_epochs=400)

adata.obsm["X_emb"] = model.get_latent_representation()
save(adata, "scvi__pbmc12k_filtered")
