import pandas as pd
import numpy as np
import myvariant
mv = myvariant.MyVariantInfo()
import json

labeled_variants = pd.read_csv("data/labeled_variants.tsv", sep="\t", dtype={"Chromosome": str})
print("Num rows in labeled variants:", len(labeled_variants),"\n")
example_id = mv.format_hgvs('11', 126275389, 'C', 'T') # spot check to make sure hgvs formatting is working correctly
print("Example hgvs id:", example_id, "\n")

# retrieve hgvs ids for all variants in the labeled_variants dataframe
labeled_variants['hgvs_id'] = labeled_variants[['Chromosome','PositionVCF','ReferenceAlleleVCF','AlternateAlleleVCF']].apply(lambda x: mv.format_hgvs(x['Chromosome'], x['PositionVCF'], x['ReferenceAlleleVCF'], x['AlternateAlleleVCF']), axis=1) # x represents each row in the df
labeled_variants.to_csv('data/labeled_variants_with_hgvs.tsv', sep='\t',index=False)

# NOTETOSELF: .groupby creates a df groupby obejct, which if different from a regular df. That's why apply inherently applies to each separated group & you are able to sample from it rather than applying to every row as a series
pilot = labeled_variants.groupby('Type', group_keys=False).apply(lambda g: g.sample(min(len(g), 25), random_state=42)) 
pilot_ids = pilot['hgvs_id'].tolist()
all_ids = labeled_variants['hgvs_id'].tolist()
print(len(pilot_ids))
print("\n\n\n")
# result = mv.getvariant('chr11:g.126275389C>T', assembly='hg38', fields='all')
# print(json.dumps(result, indent=2))
print("\n\n\n")


# 1. Re-run the pilot query with corrected field names
new_result = mv.getvariants(
    all_ids,
    assembly='hg38',
    fields='dbnsfp.cadd.phred, gnomad_genome.af.af, snpeff.ann'
)
print(json.dumps(new_result[0], indent=2)) # prints example variant feature output
print("\n")

# 2. Real notfound count
print('part 2')
notfound_count = sum('notfound' in r for r in new_result)
print("Not found count:", notfound_count)
print("\n")

# 3. Which Types are driving the notfound rate
print('part 3')
print("Breakdown of notfound variants by type")
notfound_ids = [r['query'] for r in new_result if 'notfound' in r]
print(labeled_variants[labeled_variants['hgvs_id'].isin(notfound_ids)]['Type'].value_counts())
print("\n")

# 4. Coverage table: which sources are present, per variant
print('part 4') #  this itself isnt part of the feature matrix code but uses merge() logic that you will need
coverage = pd.DataFrame([
    {
        'id': r.get('_id'),
        'dbnsfp': 'dbnsfp' in r,
        'gnomad_genome': 'gnomad_genome' in r,
        'snpeff': 'snpeff' in r,
    }
    for r in new_result if 'notfound' not in r  # exclude misses from this table
])

labeled_variants_with_meta = labeled_variants[['hgvs_id', 'Type', 'BinarySignificance']].rename(columns={'hgvs_id': 'id'})
coverage = coverage.merge(labeled_variants_with_meta, on='id', how='left') # left df is pilot data, right df if feature data. how='left' keeps all rows on the left and fill in missing right values with NaN --> this same logic will be used with labeled_variants.csv and full feature


# coverage rate by variant Type --> how many of each variant actually had at least partial features returned 
print("Fraction of features available for each type of variant (excluding 43 notfounds --> 112/155)")
print(coverage.groupby('Type')[['dbnsfp', 'gnomad_genome', 'snpeff']].mean())
print("\n")

# gnomad presence by label — checks the rarity/pathogenicity pattern
print("Breakdown of gnomAD availability for pathogenic vs. benign variants")
print(coverage.groupby('BinarySignificance')['gnomad_genome'].mean())
print("\n")

# 5. Check what SNVs missing dbnsfp actually are (consequence-wise)
print('part 5')
print("The functional consequence of SNVs missing CADD phred scores --> expect to be non-missense variants")
for r in new_result:
    if r.get('_id') in labeled_variants[labeled_variants['Type']=='single nucleotide variant']['hgvs_id'].values:
        if 'snpeff' in r and 'dbnsfp' not in r:
            ann = r['snpeff']['ann']
            if isinstance(ann, dict):
                ann = [ann]
            print(ann[0].get('effect'))
print("\n")

# 6. gnomad presence by label for SNVs specifically
print("part 6")
print("gnomad presence by label for SNVs specifically")
snv_coverage = coverage[coverage['Type'] == 'single nucleotide variant']
print(snv_coverage.groupby('BinarySignificance').size())
print(snv_coverage.groupby('BinarySignificance')['gnomad_genome'].mean())
print("\n")

# 7. Variant breakdown info
print("part 7")
print("breakdown of variant types in full 10000 variant data")
print(labeled_variants['Type'].value_counts())
print('breakdown of variant types in queries that returned variant features')
print(coverage['Type'].value_counts())
print("\n")




#impact_order = {'HIGH': 3, 'MODERATE': 2, 'LOW': 1, 'MODIFIER': 0}



