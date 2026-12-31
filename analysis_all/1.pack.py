
"""

Pack the scRNA-seq data using scanpy, prep for scran normalisation

"""

import matplotlib
import os
import glob

import scanpy as sc
import matplotlib.pyplot as plt
from glbase3 import glload
import anndata
import utils

plt.rcParams['figure.figsize'] = (8,8)
sc.settings.verbosity = 3
sc.set_figure_params(dpi=200, dpi_save=200)
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['font.size'] = 10
sc.settings.autoshow = False

import sc_utils

ensg = glload(os.path.expanduser('~/hg38/gencode/hg38_gencode_ensg_tes_v42.glb'))
ensg_to_symbol = {row['ensg']: row['name'] for row in ensg}

samples = []

dummy_run = False

if not dummy_run:
    utils.clean_up_previous_run()


sample_meta_data = {}

for idx, f in enumerate(sorted(list(glob.glob('../tecounts/adult*/tecounts/*.gz')))):
    if 'spliced' in f: continue
    if 'barcode' in f: continue

    bf = os.path.split(f)[1].replace(' ', '_').replace('.tsv.gz', '').replace('ss.', '')

    tissue = 'XXXXXXXXXXXXXXXXXX'
    organ =  'XXXXXXXXXXXXXXXXXX'
    age = '?'
    sex = '?'
    ethnicity = '?'
    method = '?'

    tissue = f.split('/')[2]

    print(f'>>> {bf}')

    if tissue == 'adult_adipose':
        organ = 'Adipose'
        sample_type = 'Adipose'
        if 'WAT' in bf:
            tissue = 'Adipose (White)'
        if 'sub' in bf:
            tissue = f'{tissue} (Subcutaneous)'
        elif 'ome' in bf:
            tissue = f'{tissue} (Omental)'

        disease_state = 'Normal'
        disease_label = "Healthy"
        #age, sex, ethnicity = utils.age_sex_ethnicity_parser(bf.split('_')[3])

    elif tissue == 'adult_bladder':
        organ = 'Bladder'
        sample_type = 'Bladder'
        tissue = 'Bladder'
        disease_state = 'Normal'
        disease_label = "Healthy"
        age, sex, ethnicity = utils.age_sex_ethnicity_parser(bf.split('_')[3])

    elif tissue == 'adult_dorsolateral_prefrontal_cortex':
        organ = 'Brain'
        sample_type = 'Dorsolateral prefrontal cortex'
        tissue = 'Dorsolateral prefrontal cortex'
        if 'Ctrl' in f:
            disease_state = 'Normal'
            disease_label = "Healthy"
        else:
            disease_state = 'Diseased'
            disease_label = "Parkinson's disease"

    elif tissue == 'adult_endometrium':
        organ = 'Endometrium'
        sample_type = 'Endometrium biopsy'
        tissue = 'Endometrium'
        if 'endometriosis' in bf:
            disease_state = 'Diseased'
            disease_label = "Endometriosis"
            age = bf.split('_')[2].replace('Y', '')
        else:
            disease_state = 'Normal'
            disease_label = "Healthy"
            if 'YMA' in bf: # These samples were labelled 18-34Y
                age = '30'
            elif 'AMA' in bf: # Labelled >40Y
                age = '45'
            elif 'endometrium_old' in bf:
                age = '45'
            elif 'endometrium_young' in bf:
                age = '35'
            else:
                t = bf.split('_')
                if 'Y' in t[2]:
                    age, sex, ethnicity = utils.age_sex_ethnicity_parser(bf.split('_')[2])
                elif 'Y' in t[3]:
                    age, sex, ethnicity = utils.age_sex_ethnicity_parser(bf.split('_')[3])
        sex = 'Female'

    elif tissue == 'adult_eye':
        organ = 'Eye'
        sample_type = 'RPE'
        tissue = 'Eye'
        disease_state = 'Normal'
        disease_label = "Healthy"

    elif tissue == 'adult_heart':
        organ = 'Heart'
        sample_type = 'Heart post-mortem sample'
        tissue = 'Heart'
        disease_state = 'Normal'
        disease_label = "Healthy"
        if '_LV' in bf: tissue = 'Heart (Left Ventricle)'
        if '_LA' in bf: tissue = 'Heart (Left Atrium)'
        if '_RV' in bf: tissue = 'Heart (Right Ventricle)'
        if '_RA' in bf: tissue = 'Heart (Right Atrium)'
        if '_AX' in bf: tissue = 'Heart (Apex)'
        if '_SP' in bf: tissue = 'Heart (Septum)'
        if 'cd45' in bf: tissue = f'{tissue} CD45+'

        # This is just a temporary annotation until I get the full dataset done;
        if 'TWCM' in bf:
            if 'male' in bf: sex = 'Male'
            if 'female' in bf: sex = 'Female'
            t = bf.split('_')
            disease_state = 'Diseased'
            disease_label = "Heart Failure (LVAD)"
            age = t[4].replace('age', '')

        if 'cells' in bf: method = 'scRNA-seq'
        elif 'nuclei' in bf: method = 'snRNA-seq'

    elif tissue == 'adult_intestine':
        organ = 'Ileum'
        sample_type = 'Ileum biopsy'
        tissue = 'Ileum'
        if 'inf' in f:
            disease_state = 'Diseased'
            disease_label = "Crohn's disease"
        else:
            disease_state = 'Normal'
            disease_label = "Healthy"

    elif tissue == 'adult_liver':
        organ = 'Liver'
        sample_type = 'Liver biopsy'
        tissue = 'Liver'
        disease_state = 'Normal'
        disease_label = "Healthy"
        if 'fibrosis' in f:
            disease_state = 'Diseased'
            disease_label = 'Fibrosis'
        method = 'snRNA-seq'
        age, sex, ethnicity = utils.age_sex_ethnicity_parser(bf.split('_')[3])

    elif tissue == 'adult_lung':
        organ = 'Lung'
        if '_all_' in f: sample_type = 'Lung CD235a-'
        elif '_linsort_' in f: sample_type = 'Lung CD31+ CD45+ EPCAM+ CD235a-'
        tissue = 'Lung'
        disease_state = 'Normal'
        disease_label = "Healthy"
        if 'IPF.' in f:
            disease_state = 'Diseased'
            disease_label = 'IPF'
        if 'scleroderma' in f:
            disease_state = 'Diseased'
            disease_label = 'Scleroderma'
        method = 'sn'

    elif tissue == 'adult_mouth':
        organ = 'Mouth'
        sample_type = 'Mouth biopsy'
        if 'gingiva' in bf:
            tissue = 'Gingiva'
        if 'periodontitis' in bf:
            disease_state = 'Diseased'
            if 'mild_' in bf:
                disease_label = 'Periodontitis (Severe)'
            elif 'severe_' in bf:
                disease_label = 'Periodontitis (Mild)'
        else:
            disease_state = 'Normal'
            disease_label = "Healthy"

    elif tissue == 'adult_ovary':
        organ = 'Ovary'
        sample_type = 'Ovary'
        tissue = 'Ovary'
        disease_state = 'Normal'
        disease_label = "Healthy"

    elif tissue == 'adult_pancreas':
        organ = 'Pancreas'
        sample_type = 'Pancreas sample'
        tissue = 'Pancreas'
        disease_state = 'Normal'
        disease_label = "Healthy"

    elif tissue == 'adult_pbmc':
        organ = 'Blood'
        sample_type = 'PBMC'
        tissue = 'PBMC'
        disease_state = 'Normal'
        disease_label = "Healthy"

    elif tissue == 'adult_pituitary':
        organ = 'Pituitary'
        sample_type = 'Pituitary sample'
        tissue = 'Pituitary'
        disease_state = 'Normal'
        disease_label = "Healthy"
        # See: https://pmc.ncbi.nlm.nih.gov/articles/PMC8957708/#SM1
        if '_adult' in f:
            if 'rp1' in f: age = '37'
            elif 'rp2' in f: age = '41'
        elif '_aged' in f:
            if 'rp1' in f: age = '85'
            elif 'rp2' in f: age = '90'

    elif tissue == 'adult_skeletal_muscle':
        organ = 'Skeletal Muscle'
        sample_type = 'Skin biopsy'
        tissue = 'Skin'
        disease_state = 'Normal'
        disease_label = "Healthy"
        if 'old' in f: # No other details;
            age = 'Old'
        else:
            age = 'Young'

    elif tissue == 'adult_skin':
        organ = 'Skin'
        sample_type = 'Skin biopsy'
        tissue = 'Skin'
        if '.NS_' in f:
            disease_state = 'Normal'
            disease_label = "Healthy"
        elif '.PNS_' in f: # Psoriasis, but proximal
            disease_state = 'Normal'
            disease_label = "Healthy"
        elif '.PS_' in f:
            disease_state = 'Diseased'
            disease_label = "Psoriasis"

    elif tissue == 'adult_temporal_cortex':
        organ = 'Brain'
        sample_type = 'Temporal Cortex'
        tissue = 'Temporal Cortex'
        disease_state = 'Normal'
        disease_label = "Healthy"
        age, _, _ = utils.age_sex_ethnicity_parser(bf.split('_')[3])

    elif tissue == 'adult_testes':
        organ = 'Testes'
        sample_type = 'Testes'
        tissue = 'Testes'
        disease_state = 'Normal'
        disease_label = "Healthy"
        sex = 'Male'

    else:
        print(f'Unexpected tissue: {tissue}')
        1/0

    obs_add={
        'replicate': bf,
        'sample_type': sample_type,
        'organ': organ,
        'tissue': tissue,
        'disease_state': disease_state,
        'disease_label': disease_label,
        'method': method,
        'age': age,
        'sex': sex,
        'ethnicity': ethnicity,

        # Some extra helper keys:
        'organ-disease_state': f'{organ}-{disease_state}',
        'organ-disease_label': f'{organ}-{disease_label}',
        'tissue-disease_state': f'{tissue}-{disease_state}',
        'tissue-disease_label': f'{tissue}-{disease_label}',
        }

    print(obs_add)
    if 'X' in obs_add.values():
        print('>>> ERROR Values:', obs_add)

    if not dummy_run:
        sam = sc_utils.sparsify(f,
            obs_add=obs_add,
            ensg_to_symbol=ensg_to_symbol,
            drop_fusions=True,
            drop_mir=True,
            drop_tes=False,
            drop_ribosomes=True,
            csv=False,
            )

        # Quick pre-filtering, these should be low, otherwise it can mess up downstream analysis, but also can get rid of trivial
        # uninteresting things and save space.
        sc.pp.filter_cells(sam, min_genes=1000)
        sc.pp.filter_cells(sam, max_genes=8000)
        sc.pp.filter_cells(sam, min_counts=5000)
        sc.pp.filter_cells(sam, max_counts=50000)
        # Do not filter gene here; concatenate joins on the union, so if a gene fails in a single sample, it will also be deleted from all other samples;

        # If the ann data has no cells, don't add it:
        if sam.n_obs > 100: # Remove trivial samples as probable QC fails;
            sample_meta_data[bf] = obs_add
            samples.append(sam)

        #if idx >= 4:
        #    break

if dummy_run:
    1/0

print('Loaded Samples...')

print('Concatenating')
# TODO: Could be done on-disk...
adata = anndata.concat(samples)
del samples

adata.obs_names_make_unique()

adata.X = adata.X.astype('float32', copy=False)

# Base filtering for QC failures:
sc.pp.filter_cells(adata, min_genes=1000)
sc.pp.filter_cells(adata, max_genes=8000)
sc.pp.filter_cells(adata, min_counts=5000)
sc.pp.filter_cells(adata, max_counts=50000)

all_cell_counts = adata.obs['replicate'].value_counts()
for sample_name, sample_values in sorted(sample_meta_data.items()):
    try:
        sample_meta_data[sample_name]['n_cells'] = all_cell_counts[sample_name]
    except KeyError:
        sample_meta_data[sample_name]['n_cells'] = 0

# Add number of cells to the metadata;
# TODO: Add GSE and other sample metadata;
key_order = ['replicate', 'n_cells', 'sample_type',
             'organ', 'tissue', 'disease_state', 'disease_label',
             'method', 'age', 'sex', 'ethnicity']

with open('sample_ids.tsv', 'w') as fh:
    fh.write('{}\n'.format('\t'.join(key_order)))
    for sample_name in sample_meta_data.keys():
        fh.write('\t'.join([str(sample_meta_data[sample_name][s]) for s in key_order]) + '\n')

print(adata)

print('Total number of cells: {:d}'.format(adata.n_obs))
print('Total number of genes: {:d}'.format(adata.n_vars))

adata.write('./raw_data.h5ad')

with open('gene_names.all.tsv', 'w') as oh:
    for g in adata.var_names:
        oh.write('%s\n' % g)
