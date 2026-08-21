import pandas as pd
import numpy as np
import myvariant
import pickle
import os


if os.path.exists('data/cleaned_variants.pkl'):
    hg38_data = pd.read_pickle('data/cleaned_variants.pkl')
else:
    selected_cols = ['Type','Name','GeneSymbol','ClinicalSignificance','ClinSigSimple','Assembly','Chromosome',
                    'Start','Stop','ReviewStatus','PositionVCF','ReferenceAlleleVCF','AlternateAlleleVCF']
    data_types = {"ClinicalSignificance":"category","Assembly":"category","Chromosome":"str"}
    full_data = pd.read_csv("data/variant_summary.txt.gz", sep="\t", 
                            usecols=selected_cols,
                            dtype=data_types)
    print("Num rows in full data:", len(full_data),"\n")

    hg38_data = full_data[full_data['Assembly'] == 'GRCh38'] # keep only hg38 data
    print("Num rows in hg38 data:", len(hg38_data),"\n")

    hg38_data = hg38_data.drop_duplicates(subset=['Chromosome','Start','Stop','ReferenceAlleleVCF','AlternateAlleleVCF'], keep='first') # drop duplicates
    print("Num rows after deduplication:", len(hg38_data),"\n")

    hg38_data = hg38_data.dropna(subset=['Chromosome','Start','PositionVCF','ReferenceAlleleVCF','AlternateAlleleVCF']) 
    hg38_data = hg38_data[~((hg38_data['Chromosome'] == 'na') | (hg38_data['Start'] == 'na') | (hg38_data['PositionVCF'] == 'na') | 
                            (hg38_data['ReferenceAlleleVCF'] == 'na') | (hg38_data['AlternateAlleleVCF'] == 'na'))] # drop rows with missing values
    print("Num rows after dropping NAs:", len(hg38_data),"\n")

    hg38_data = hg38_data[hg38_data['ReferenceAlleleVCF'].str.len() < 50] # filter out structural variants & large indels
    hg38_data = hg38_data[hg38_data['AlternateAlleleVCF'].str.len() < 50]
    print('Num rows after filtering out structural variants & large indels:', len(hg38_data),"\n")

    hg38_data = hg38_data[hg38_data['ClinicalSignificance'].str.contains('Pathogenic|Benign', case=False, na=False)]
    hg38_data = hg38_data[~hg38_data['ClinicalSignificance'].str.contains('Conflicting|interpretations|pathogenicity|Uncertain|significance', case=False, na=False)]
    print('Num rows after filtering out VUS & conflicting interpretations:', len(hg38_data),"\n")
    print("percent left of original data after cleaning:", len(hg38_data)/len(full_data) * 100, "%\n")


    conditions = [hg38_data['ClinicalSignificance'].str.contains('Pathogenic', case=False, na=False), 
                hg38_data['ClinicalSignificance'].str.contains('Benign', case=False, na=False)]
    classifications = [1, 0]
    hg38_data["BinarySignificance"] = np.select(conditions, classifications, default=np.nan)
    assert hg38_data['BinarySignificance'].isin([0,1]).all(), "Unexpected value found — check filtering"
    hg38_data['BinarySignificance'] = hg38_data['BinarySignificance'].astype(int)
    print("num of zeros:", len(hg38_data[hg38_data['BinarySignificance'] == 0]),"\n")
    print("num of ones:", len(hg38_data[hg38_data['BinarySignificance'] == 1]),"\n")

    print("All values are either 0 or 1:", len(hg38_data[hg38_data['BinarySignificance'].isin([0,1])]) == len(hg38_data))
    print("Count of Pathogenic AND Benign variants:", (hg38_data['ClinicalSignificance'].str.contains('Pathogenic', case=False, na=False) & hg38_data['ClinicalSignificance'].str.contains('Benign', case=False, na=False)).sum())
    print("Value counts of Clinical Significance:")
    print(hg38_data['ClinicalSignificance'].value_counts().to_string())

    hg38_data.to_pickle('data/cleaned_variants.pkl')

benign_data = hg38_data[hg38_data['BinarySignificance'] == 0]
print("percent benign variants:", percent_benign := len(benign_data)/len(hg38_data) * 100, "%\n")
pathogenic_data = hg38_data[hg38_data['BinarySignificance'] == 1]
print("percent pathogenic variants:", percent_path := len(pathogenic_data)/len(hg38_data) * 100, "%\n")

pathogenic_variants = pathogenic_data.sample(n=2000, random_state=42)
benign_variants = benign_data.sample(n=8000, random_state=42)
final_data = pd.concat([pathogenic_variants, benign_variants], ignore_index=True).sample(frac=1, random_state=42).reset_index(drop=True) # shuffle the data
final_data = final_data.filter(items=['Type','GeneSymbol','Chromosome','PositionVCF','ReferenceAlleleVCF','AlternateAlleleVCF','ClinicalSignificance','BinarySignificance','ReviewStatus'])
print(final_data['BinarySignificance'].value_counts().to_string())
print(final_data['Chromosome'].value_counts().to_string())
print(final_data.dtypes)
print(final_data['Chromosome'].map(type).value_counts())
print(sorted(repr(x) for x in final_data['Chromosome'].unique()))
final_data.to_csv('data/labeled_variants.tsv', sep='\t',index=False)
print(len(final_data), "rows in final data\n")




