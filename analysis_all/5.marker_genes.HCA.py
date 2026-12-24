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

sc.settings.figdir = 'markers-HCA'

adata = sc.read('learned-renamed.h5ad', backed='r')

marker_genes_dict = {
    'Cardiomyocytes': ['RYR2',
                       'TTN',
                       'FGF12',
                       'ANKRD1',
                       'SLC8A1'],
    'Immature Cardiomyocytes': ['MYL4',
                                'TNNC1',
                                'MYL7',
                                'TNNI1',
                                'MYL3'],
    'Adipocytes': ['GPAM',
                   'G0S2',
                   'SAA1',
                   'PPARG',
                   'ACACB',
                   'DLC1'],
    'Pericytes(Stromal)': [#'HIGD1B',
                    'COX4I2',
                   'GPAT2',
                   'AVPR1A',
                   'AGT',
                   'IFI27',
                   #'FABP4',
                   'FABP5',
                   'NDUFA4L2'],
    'Smooth Muscle Cells': ['TAGLN',
                            'ACTA2',
                            'MYH11',
                            'TPM2',
                            'OGN'],
    'Epicardium': ['ITLN1',
                   'HP',
                   'SLPI',
                   #'PRG4',
                   'PLA2G2A'],
    'Epicardium (FB-like)': ['TFPI2',
                             'TNNT1',
                             #'CPB1',
                             'CA9'],
    'Epicardium (Proliferating)': ['KRT19',
                                   'RARRES2',
                                   'UPK3B',
                                   'NMU',
                                   #'KLK11',
                                   'CENPF',
                                   #'HIST1H4C',
                                   #'H2AFZ',
                                   'HMGB2'],
    'Endothelial (Arterial)': ['HSPG2',
                               'EDN1',
                               'RAMP2',
                               'CLEC14A',
                               'SULF1'],
    'Endothelial (Capillary)': ['TCIM'],
    'Endothelial (Venous)': ['VWF',
                             'ACKR1',
                             'LDB2',
                             #'RAMP3',
                             'CALCRL'],
    'Endocardial': ['POSTN',
                    'CTHRC1',
                    'CDH11',
                    'EMCN',
                    'PLVAP',
                    'TFPI'],
    'Endothelial (Other)': ['CCL21',
                            'MMRN1',
                            'NTS',
                            'TFF3'],
    'Fibroblasts': ['DCN',
                    'CFD',
                    'APOD',
                    'C7'],
    'Pericytes': ['PDGFRB',
                  'ABCC9'],
    'Lymphoid': [#'NKG7',
                 'GNLY',
                 'LTB',
                 'CCL5',
                 'CCL4'],
    'Myeloid': ['S100A9',
                'F13A1',
                'SPP1',
                'S100A8',
                'RBPJ'],
    'Immature (Other)': ['DLK1'],
    'Neuronal': [#'STMN2',
                 'NRXN1',
                 'TUBB3',
                 'XKR4',
                 'TUBB2B']
    }

touse = 'annotation'

spot_size = 25

sc.pl.dotplot(adata, marker_genes_dict, groupby=touse, use_raw=False, dot_max=0.5, dendrogram=True,
              vmax=2,
              standard_scale=None, show=False, save='markers.pdf')

for k in marker_genes_dict:
    sc.pl.tsne(adata, color=marker_genes_dict[k], use_raw=False, color_map=sc_utils.cmap_grey_red, size=spot_size,
        legend_loc='on data', vmax=3, show=False, save='markers-{0}.pdf'.format(k))
    sc.pl.umap(adata, color=marker_genes_dict[k], use_raw=False, color_map=sc_utils.cmap_grey_red, size=spot_size,
        legend_loc='on data', show=False, save='markers-{0}.pdf'.format(k))

