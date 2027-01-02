import scanpy as sc
import torch
from scgpt.tasks import embed_data
from common import cfg, folder, save

torch.manual_seed(cfg["seed"])
print("GPU:", torch.cuda.is_available())

adata = sc.read_h5ad(folder + "/data/processed/pbmc12k_filtered.h5ad")

result = embed_data(
    adata,
    model_dir=folder + "/models/scgpt_human",
    gene_col="gene_symbols",
    use_fast_transformer=False,
)
print("genes used:", result.n_vars, "of", adata.n_vars)

adata.obsm["X_emb"] = result.obsm["X_scGPT"]
save(adata, "scgpt__pbmc12k_filtered")
