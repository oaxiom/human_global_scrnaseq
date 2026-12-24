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

plt.rcParams['figure.figsize'] = (8,8) #rescale figures
sc.settings.verbosity = 1
sc.set_figure_params(dpi=200, dpi_save=300)
matplotlib.rcParams['font.size'] = 6

sc.settings.figdir = 'markers-targets'

adata = sc.read('learned-noscvelo.h5ad', backed='r')

marker_genes_dict = {
    'Target': ['TMEM79', 'KLF4'],
    }

touse = 'organ'

spot_size = 3

sc.pl.dotplot(adata, marker_genes_dict, groupby=touse, use_raw=False, dot_max=1.0,
              vmax=3,
              dendrogram=True, standard_scale=None, show=False, save='markers.pdf')

for k in marker_genes_dict:
    sc.pl.tsne(adata, color=marker_genes_dict[k], use_raw=False, color_map=sc_utils.cmap_grey_red, size=spot_size,
               vmin=1, vmax=10,
               legend_loc='on data', show=False,
               save='markers-{0}.pdf'.format(k))

    sc.pl.umap(adata, color=marker_genes_dict[k], use_raw=False, color_map=sc_utils.cmap_grey_red, size=spot_size,
               vmin=1, vmax=10,
               legend_loc='on data', show=False,
               save='markers-{0}.pdf'.format(k))

