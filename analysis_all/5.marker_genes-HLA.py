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

sc.settings.figdir = 'markers-hla'

adata = sc.read('learned-noscvelo.h5ad')

marker_genes_dict = {
    'MHC-I': ['HLA-A',
            'HLA-B',
            'HLA-C',
              'HLA-E',
              'HLA-F',
              'HLA-G', ],
    'MHC-II': ['HLA-DMA',
        'HLA-DMB',
        'HLA-DOA',
        'HLA-DOB',
        'HLA-DPA1',
        'HLA-DPB1',
        'HLA-DQA1',
        'HLA-DQA2',
        'HLA-DQB1',
        'HLA-DQB2',
        'HLA-DRA',
        'HLA-DRB1',
        'HLA-DRB5'],
    'Accessories': ['B2M', 'CIITA'],
    'NK-activators': ['MICA', 'MICB',],
    }

touse = 'tissue-disease_state'
# These will be built in in later versions and can be deleted.
adata.obs[touse] = (
    adata.obs["tissue"].astype(str) + "_" + adata.obs["disease_state"].astype(str)
)

spot_size = 5

sc.pl.dotplot(adata, marker_genes_dict, groupby=touse,
              use_raw=False, dot_max=0.8, vmax=3,
              dendrogram=True, standard_scale=None, show=False, save='markers.pdf')

for k in marker_genes_dict:
    sc.pl.tsne(adata, color=marker_genes_dict[k], use_raw=False, color_map=sc_utils.cmap_grey_red, size=spot_size,
        legend_loc='on data', vmax=3, show=False, save='markers-{0}.pdf'.format(k))
    sc.pl.umap(adata, color=marker_genes_dict[k], use_raw=False, color_map=sc_utils.cmap_grey_red, size=spot_size,
        legend_loc='on data', show=False, save='markers-{0}.pdf'.format(k))

