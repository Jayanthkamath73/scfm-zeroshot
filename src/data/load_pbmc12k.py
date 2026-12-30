import os
import scvi

folder = os.environ["BIGWORK"] + "/scfm/data"

adata = scvi.data.pbmc_dataset(save_path=folder + "/raw")
adata.obs["cell_type"] = adata.obs["str_labels"]
adata.obs["batch"] = adata.obs["batch"].astype(str)
del adata.obsm

print(adata)
print(adata.obs["batch"].value_counts())
print(adata.obs["cell_type"].value_counts())

adata.write_h5ad(folder + "/processed/pbmc12k_filtered.h5ad")
print("saved")
