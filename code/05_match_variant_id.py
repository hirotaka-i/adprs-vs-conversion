import pandas as pd

base = "temp/Lake_gwas_qc.txt.gz"
df = pd.read_csv(base, sep='\t', compression='gzip')
output = 'temp/base_gwas.txt.gz'

target = "temp/adni1_qc_final.bim"
bim = pd.read_csv(target, sep='\t', header=None, names=['CHR', 'VID', 'CM', 'BP', 'A1', 'A2'])

# check if the variant ID is unique and CHR BP is unique in the bim file
print("Checking for unique variant IDs in the BIM file...")
if bim['VID'].is_unique:
    print("All variant IDs in the BIM file are unique.")
else:
    print("Warning: There are duplicate variant IDs in the BIM file.")
    print(bim['VID'][bim['VID'].duplicated(keep=False)])

print("\nChecking for unique CHR BP combinations in the BIM file...")
bim['CHR_BP'] = bim['CHR'].astype(str) + ":" + bim['BP'].astype(str)
if bim['CHR_BP'].is_unique:
    print("All CHR BP combinations in the BIM file are unique.")
else:
    print("Warning: There are duplicate CHR BP combinations in the BIM file.")
    print(bim['CHR_BP'][bim['CHR_BP'].duplicated(keep=False)]) 

# inner_join the base and bim files on CHR, BP, A1 and A2
print("\nMerging GWAS summary statistics with BIM file to create variant IDs...")
print(f"Initial number of variants in GWAS summary statistics: {len(df):,}")
print(f"Number of variants in BIM file: {len(bim):,}")

# inner_join the base and bim files on CHR and BP only (ignore A1 and A2)
print("\nMerging GWAS summary statistics with BIM file on CHR and BP only (ignoring A1 and A2 for now)...")
df['CHR'] = df['CHR'].astype(str)
df['BP'] = df['BP'].astype(str)
df['A1'] = df['A1'].astype(str)
df['A2'] = df['A2'].astype(str)
bim['CHR'] = bim['CHR'].astype(str)
bim['BP'] = bim['BP'].astype(str)
bim['A1'] = bim['A1'].astype(str)
bim['A2'] = bim['A2'].astype(str)
merged_chrpos= pd.merge(df, bim, on=['CHR', 'BP'], how='inner')
print(f"Merged dataset on CHR and BP has {len(merged_chrpos):,} variants.")
print("\nChecking allele matches for merged dataset on CHR and BP (A1 and A2 exact match or inverse match)...")
merged_chrpos_match = merged_chrpos[((merged_chrpos['A1_x'] == merged_chrpos['A1_y']) & (merged_chrpos['A2_x'] == merged_chrpos['A2_y'])) | 
                              ((merged_chrpos['A1_x'] == merged_chrpos['A2_y']) & (merged_chrpos['A2_x'] == merged_chrpos['A1_y']))].copy()
print(f"Merged dataset after dropping unmatched alleles has {len(merged_chrpos_match):,} variants.")
print("\nChecking for duplicates in the merged dataset on CHR and BP...")
if merged_chrpos_match.duplicated(subset=['CHR', 'BP']).any():
    print("Warning: There are duplicate CHR BP combinations in the merged dataset on CHR and BP.")
    print(merged_chrpos_match[merged_chrpos_match.duplicated(subset=['CHR', 'BP'], keep=False)])
else:
    print("All CHR BP combinations in the merged dataset on CHR and BP are unique.")    

merged_keep = merged_chrpos_match[['VID', 'CHR', 'BP', 'A1_x', 'A2_x', 'BETA', 'SE', 'P', 'MAF' ,'A1_FREQ']]
merged_keep.rename(columns={'VID': 'SNP', 'A1_x': 'A1', 'A2_x': 'A2'}, inplace=True)
merged_keep.to_csv(output, sep='\t', index=False, compression='gzip')
print(f"\nSaved merged dataset with variant IDs to {output}")  