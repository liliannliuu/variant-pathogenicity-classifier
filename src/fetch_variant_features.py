import pandas as pd
import numpy as np
import myvariant as mv
import os

labeled_variants = pd.read_csv("data/labeled_variants.tsv", sep="\t", dtype={"Chromosome": str})
print("Num rows in labeled variants:", len(labeled_variants),"\n")
example_id = mv.format_hgvs('11', 126275389, 'C', 'T') # spot check to make sure hgvs formatting is working correctly
print("Example hgvs id:", example_id, "\n")

# retrieve hgvs ids for all variants in the labeled_variants dataframe
labeled_variants['hgvs_id'] = labeled_variants[['Chromosome','PositionVCF','ReferenceAlleleVCF','AlternateAlleleVCF']].apply(lambda x: mv.format_hgvs(x['Chromosome'], x['PositionVCF'], x['ReferenceAlleleVCF'], x['AlternateAlleleVCF']), axis=1) # x represents each row in the df
labeled_variants.to_csv('data/labeled_variants_with_hgvs.tsv', sep='\t',index=False)

pattern = r'^chr(\d{1,2}|X|Y|MT):g\.\d+[ACGT]>[ACGT]$'
matches = labeled_variants['hgvs_id'].str.match(pattern)
print(matches.value_counts())
print(labeled_variants.loc[~matches, 'Type'].value_counts())

