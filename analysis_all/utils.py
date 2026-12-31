import os


def age_sex_ethnicity_parser(s: str):
    if s.startswith('U'):
        age = 'UU'
    else:
        age = s[0:2]

    sex = 'NA'
    ethnicity = 'NA'

    if 'M' in s: sex = 'Male'
    elif 'F' in s: sex = 'Female'

    if s.endswith('AA'):
        ethnicity = 'African American'
    elif s.endswith('A'):
        ethnicity = 'Asian'
    elif s.endswith('L'):
        ethnicity = 'Latino'
    elif s.endswith('C'):
        ethnicity = 'Caucasian'

    return age, sex, ethnicity

def clean_up_previous_run():
    for (dirpath, dirnames, filenames) in os.walk('.'):
        for filename in filenames:
            if filename.endswith('.pdf'):
                os.remove(f'{dirpath}/{filename}')
            elif filename.endswith('.h5ad'):
                os.remove(f'{dirpath}/{filename}')

