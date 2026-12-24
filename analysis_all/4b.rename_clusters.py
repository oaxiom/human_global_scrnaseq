import logging, matplotlib, os, sys
import scanpy as sc
import scvelo as scv
import scanpy.external as sce
import matplotlib.pyplot as plt

plt.rcParams['figure.figsize']=(8,8) #rescale figures
sc.settings.verbosity = 3
sc.set_figure_params(dpi=200, dpi_save=300)
matplotlib.rcParams['font.size'] = 6
sc.settings.autoshow = False
scv.settings.autoshow = False

# Not used;

if __name__ == '__main__': # This solves a crazy weird bug in the joblib!

    adata = sc.read('./learned-noscvelo.h5ad')
    print(adata)

    clus = 'leiden_r0.20'
    # This needs to be automated somehow...

    old_to_new = {
        '0': 'Neural',
        '1': '1',
        '2': '2',
        '3': 'Fibroblast',
        '4': '4',
        '5': 'CMs',
        '6': 'SMC',
        '7': '7',
        '8': '8',
        '9': 'Myeloid',
        '10': 'Endothelial',
        '11': '11',
        '12': 'Hepatocytes',
        '13': 'Lymphoid',
        '14': '14',
    }

    adata.obs['annotation'] = (
        adata.obs[clus]
        .map(old_to_new)
        .astype('category')
    )

    adata.obs['annotation-disease_state'] = (
            adata.obs["annotation"].astype(str) + "-" + adata.obs["disease_state"].astype(str)
    )
    adata.obs['annotation-disease_label'] = (
            adata.obs["annotation"].astype(str) + "-" + adata.obs["disease_label"].astype(str)
    )
    adata.obs['annotation-disease_state'] = adata.obs['annotation-disease_state'].astype('category')
    adata.obs['annotation-disease_label'] = adata.obs['annotation-disease_label'].astype('category')

    sc.tl.dendrogram(adata, groupby='annotation-disease_state')
    sc.tl.dendrogram(adata, groupby='annotation-disease_label')

    todraw = ['n_counts', 'annotation', 'leiden_r0.20', 'annotation-disease_state',
              'annotation-disease_label']

    #Visualize the clustering and how this is reflected by different technical covariates
    sc.pl.tsne(adata, color=todraw, size=3, legend_loc='on data',save='-tsne-renamed.pdf')
    sc.pl.umap(adata, color=todraw, size=3, legend_loc='on data', save='-umap-renamed.pdf')

    adata.write('./learned-renamed.h5ad')

