
import matplotlib, os, sys
import scanpy as sc
import numpy as np

import matplotlib.pyplot as plt

plt.rcParams['figure.figsize']=(8,8) #rescale figures
sc.settings.verbosity = 1
sc.set_figure_params(dpi=200, dpi_save=300)
matplotlib.rcParams['font.size'] = 6
sc.settings.autoshow = False

DE = 'annotation'

sc.settings.figdir = f'DE-{DE}'

adata = sc.read('learned-noscvelo.h5ad')

sc.tl.rank_genes_groups(adata, groupby=DE, method="t-test", key_added = "DEGs")

results = adata.uns["DEGs"]
#print(results["names"]) # Names of differentially expressed genes

comparison_names = adata.uns["DEGs"]["names"].dtype.names

# Why the fuck would you store the data like this... I must be doing this wrong somehow.
names = list(np.array([n.tolist() for n in results['names']]).T)
pvals_adj = list(np.array([n.tolist() for n in results['pvals_adj']]).T)
logfoldchanges = list(np.array([n.tolist() for n in results['logfoldchanges']]).T)

print(names)

for cidx, cname in enumerate(comparison_names):
    print(cname)

    cname = cname.replace('/', '.')
    with open(f'DE-{DE}/de.{cname}.tsv', 'wt') as out:
        for gene in zip(names[cidx], pvals_adj[cidx], logfoldchanges[cidx]):
            #print(gene)
            if float(gene[1]) > 0.00001:
                break
            out.write(f'{gene[0]}\t{gene[1]}\t{gene[2]}\n')

# Visualize results (e.g., using a violin plot)
sc.pl.rank_genes_groups_dotplot(adata, n_genes=5, use_raw=False,
                                key="DEGs", groupby=DE, save='-de.pdf')

sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False, key = "DEGs", save='-de.pdf')
