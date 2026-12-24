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

sc.settings.figdir = 'markers-CM'

adata = sc.read('learned-noscvelo.h5ad', backed='r')

marker_genes_dict = {
    #'hPSC': ['NANOG', 'POU5F1', ],
    'Mesoderm': ['EOMES', 'HAND1', 'HAND2',],
    'Fibroblast': ['S100A4'],
    'Cardiac progenitors': ['MEIS1', #'ISL1',
                            'PDGFRA'],
    'Cardiomyocyte': ['TNNT2', 'MYH6', 'MYL3', 'MYL4', 'MYL7', 'ACTC1', 'ACTN2', 'MEF2C', 'MEF2A'],
    'Ectoderm': [#'SOX2',
                 'PAX6',
        #'OTX2',
        ], # Contaminants found in CSC
    'Epithelial': ['EPCAM', #'CDH1',
                   ],
    'Endothelial': ['KDR', 'FLT1', ],
    }

touse = 'organ'

spot_size = 3

sc.pl.dotplot(adata, marker_genes_dict, groupby=touse, use_raw=False, dot_max=0.8, dendrogram=True,
              standard_scale=None, show=False, save='markers.pdf')

for k in marker_genes_dict:
    sc.pl.tsne(adata, color=marker_genes_dict[k], use_raw=False, color_map=sc_utils.cmap_grey_red, size=spot_size,
        legend_loc='on data', vmin=1, vmax=3, show=False, save='markers-{0}.pdf'.format(k))
    sc.pl.umap(adata, color=marker_genes_dict[k], use_raw=False, color_map=sc_utils.cmap_grey_red, size=spot_size,
        legend_loc='on data', vmin=1, vmax=4, show=False, save='markers-{0}.pdf'.format(k))

