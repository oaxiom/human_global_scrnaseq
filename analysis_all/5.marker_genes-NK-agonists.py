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

sc.settings.figdir = 'markers-nk-kos'

adata = sc.read('learned-renamed.h5ad')

marker_genes_dict = {
    'NK activators': [
        'MICA', 'MICB', 'ULBP1', 'ULBP2', 'ULBP3',
        'RAET1E', # 'ULBP4',
        'RAET1G', # 'ULBP5',
        'RAET1L', # 'ULBP6',
        'CD226',
        'SLAMF6'], #'NTB-A'],
    'NK others': ['KLRK1'], # aka 'NKG2D'
    'Death receptors': ['FAS'], #'FASL'],
    'Perforrin': ['FLNA', 'CD58', 'ICAM1', #'CD54',
        ],
    }

spot_size = 3

sc.pl.dotplot(adata, marker_genes_dict, groupby='organ',
              use_raw=False, dot_max=0.5, vmax=1,
              dendrogram=True, standard_scale=None, show=False, save='markers.organ.pdf')

sc.pl.dotplot(adata, marker_genes_dict, groupby='disease_state',
              use_raw=False, dot_max=0.5, vmax=1,
              dendrogram=True, standard_scale=None, show=False, save='markers.disease_state.pdf')

for k in marker_genes_dict:
    sc.pl.tsne(adata, color=marker_genes_dict[k], use_raw=False, color_map=sc_utils.cmap_grey_red, size=spot_size,
        legend_loc='on data', vmax=2, show=False, save='markers-{0}.pdf'.format(k))

    sc.pl.umap(adata, color=marker_genes_dict[k], use_raw=False, color_map=sc_utils.cmap_grey_red, size=spot_size,
        legend_loc='on data', show=False, save='markers-{0}.pdf'.format(k))

