import pandas as pd
import re
from Bio.SeqUtils import seq1

# Load the raw ClinVar text file
raw_file = "clinvar_result.txt"

print(f"Reading raw ClinVar data from {raw_file}...")
try:
    df = pd.read_csv(raw_file, sep='\t')
except FileNotFoundError:
    print("❌ Cannot find the raw file.")
    exit()

valid_mutations = []

# ClinVar stores the mutation in the 'Name' column (e.g., "NM_000059.3:c.125A>G (p.Tyr42Cys)")
for name in df['Name'].dropna():
    # Look for the pattern p.Xxx123Yyy
    match = re.search(r'p\.\(([a-zA-Z]{3})(\d+)([a-zA-Z]{3})\)', name)
    if not match:
        # Sometimes there are no parentheses
        match = re.search(r'p\.([a-zA-Z]{3})(\d+)([a-zA-Z]{3})', name)
        
    if match:
        wt_3letter = match.group(1)
        pos = match.group(2)
        mut_3letter = match.group(3)
        
        # Convert to 1-letter codes (e.g., Tyr -> Y)
        try:
            wt_1letter = seq1(wt_3letter)
            mut_1letter = seq1(mut_3letter)
            
            # Skip wildcards, stops (*), or identical mutations
            if wt_1letter != 'X' and mut_1letter != 'X' and wt_1letter != mut_1letter:
                valid_mutations.append(f"{wt_1letter}{pos}{mut_1letter}")
        except Exception:
            pass

# Create a clean dataframe and save it
clean_df = pd.DataFrame({'SYMBOL': ['BRCA2'] * len(valid_mutations), 'mutation': valid_mutations})
clean_df = clean_df.drop_duplicates()

output_file = "brca2_clean_mutations.csv"
clean_df.to_csv(output_file, index=False)

print(f"✅ Successfully cleaned and saved {len(clean_df)} unique BRCA2 mutations to {output_file}!")