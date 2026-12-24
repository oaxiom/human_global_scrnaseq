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

sc.settings.figdir = 'markers-markers'

adata = sc.read('learned-noscvelo.h5ad', backed='r')

marker_genes_dict = {
    'CM': ['TTN', 'ANKRD1', 'TNNT2',],
    'SMC': ['ACTA2', 'MYH11',],
    'Epicardium': ['UPK3B',],
    'Endothelial': ['VWF', 'CLEC14A', 'PECAM1', 'CDH5', 'CD93', 'ENG', 'CLEC14A'],
    'Fibroblasts': ['S100A4', 'DCN', 'CFD', 'PRELP', 'MXRA5', 'TIMP3', 'SERPINF1', 'PDGFRA', 'PITX2', 'FOXC1',],
    'Lymphoid': ['CCL5', 'CCL4'],
    'Myeloid': ['S100A9', 'S100A8', 'CD14', 'SPI1', 'PTPRC', 'LYN', 'TYROBP', 'LYZ', 'CYBA', 'CYBB',],
    'NK': ['KLRK1'],
    'Neural': ['OLIG1', 'PAX6', 'SNAP25', 'SYT1', 'DNM1', 'PCLO', 'RIMS2', 'MAP2',
               'NEUROD1', 'NEUROD6',],
    'Neuroepithelial': ['SOX2', 'AQP4', 'TTYH1', 'MSI2', 'METRN', 'CLU', 'PTPRZ1', 'TTYH1',],
    'Mesenchymal stroma': ['PRRX1', 'SOX4', 'ADRA2C', 'TMEM98', 'ANTXR1', ],
    }

touse = 'annotation-disease_label'

spot_size = 3

sc.pl.dotplot(adata, marker_genes_dict, groupby=touse, use_raw=False,
              dot_max=1.0,
              vmax=3,
              dendrogram=True, standard_scale=None, show=False,
              save='markers.pdf')

for k in marker_genes_dict:
    sc.pl.tsne(adata, color=marker_genes_dict[k], use_raw=False, color_map=sc_utils.cmap_grey_red, size=spot_size,
               vmin=1, vmax=10,
               legend_loc='on data', show=False,
               save='markers-{0}.pdf'.format(k))

    sc.pl.umap(adata, color=marker_genes_dict[k], use_raw=False, color_map=sc_utils.cmap_grey_red, size=spot_size,
               vmin=1, vmax=10,
               legend_loc='on data', show=False,
               save='markers-{0}.pdf'.format(k))

