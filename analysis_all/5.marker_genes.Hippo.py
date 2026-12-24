import logging, matplotlib, os, sys
import scanpy as sc
import numpy as np
import scipy as sp
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import rcParams
from matplotlib import colors
from glbase3 import glload
import sc_utils

plt.rcParams['figure.figsize']=(8,8) #rescale figures
sc.settings.verbosity = 1
sc.set_figure_params(dpi=200, dpi_save=300)
matplotlib.rcParams['font.size'] = 6

# Markers from Knight-Schrijver HCA paper;

sc.settings.figdir = 'markers-Hippo'

adata = sc.read('learned-renamed.h5ad')

marker_genes_dict = {
    'Hippo-YAP-TAZ': ['YAP1', 'WWTR1', # TAZ
                      'TEAD1', 'TEAD2', 'TEAD3', 'TEAD4',
                      'SAV1', 'LATS1', 'LATS2', 'STK4', # MST1
                      'STK3', # MST2
                        ]
    }

adata = adata[adata.obs['organ'].isin(['Heart'])]

# Will be available once re-generated
adata.obs['tissue-disease_label'] = (
        adata.obs["tissue"].astype(str) + "-" + adata.obs["disease_label"].astype(str)
)
adata.obs['tissue-disease_label'] = adata.obs['tissue-disease_label'].astype('category')

touse = 'tissue-disease_label'

spot_size = 3

sc.pl.dotplot(adata, marker_genes_dict, groupby=touse, use_raw=False, dot_max=0.5, dendrogram=False,
              vmax=2,
              standard_scale=None, show=False, save='markers.pdf')

for k in marker_genes_dict:
    sc.pl.tsne(adata, color=marker_genes_dict[k], use_raw=False, color_map=sc_utils.cmap_grey_red, size=spot_size,
        legend_loc='on data', vmax=3, show=False, save='markers-{0}.pdf'.format(k))
    sc.pl.umap(adata, color=marker_genes_dict[k], use_raw=False, color_map=sc_utils.cmap_grey_red, size=spot_size,
        legend_loc='on data', show=False, save='markers-{0}.pdf'.format(k))

