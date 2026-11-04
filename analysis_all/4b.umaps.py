import matplotlib
import scanpy as sc
import matplotlib.pyplot as plt

plt.rcParams['figure.figsize'] = (8,8) #rescale figures
sc.settings.verbosity = 1
sc.set_figure_params(dpi=200, dpi_save=300)
matplotlib.rcParams['font.size'] = 6

sc.settings.figdir = 'figures'

adata = sc.read('learned-noscvelo.h5ad')

# redraws thje UMAPs from script 4a:

spot_size = 3

res = [2.0, 0.8, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05]

todraw = ['replicate', 'n_counts', 'cell_type', ] + ['leiden_r{0:.2f}'.format(r) for r in res]

# Visualize the clustering and how this is reflected by different technical covariates
sc.pl.tsne(adata, color=todraw, size=spot_size, legend_loc='on data', show=False, save='-tsne.pdf')
sc.pl.umap(adata, color=todraw, size=spot_size, legend_loc='on data', show=False, save='-umap.pdf')
