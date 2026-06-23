import pandas as pd

print("--- 🚀 1. LOADING DATA ---")
# 1. Load all four files
seq_df = pd.read_csv(r"C:\Users\hp\Downloads\preprocessed_dataset.csv", low_memory=False)
key_df = pd.read_csv(r"C:\IBA\FYP\mutation_mapping_key.csv")
brca1_struct = pd.read_csv(r"C:\Users\hp\Downloads\foldx_runs\FINAL_CLINVAR_SUBMISSION_1.csv") 
brca2_struct = pd.read_csv(r"C:\Users\hp\Downloads\foldx_runs\FINAL_BRCA2_SUBMISSION.csv")

print("--- 🧹 2. CLEANING MUTATION NAMES ---")
# 2. Function to clean FoldX names (e.g., converting "CA64G" to "C64G")
def clean_foldx_mut(mut):
    mut = str(mut).strip()
    # If the second character is a letter (the chain), remove it
    if len(mut) > 3 and mut[0].isalpha() and mut[1].isalpha() and mut[2].isdigit():
        return mut[0] + mut[2:] 
    return mut

# Apply the cleaner to the structural files
brca1_struct['Clean_Mutation'] = brca1_struct['Mutation'].apply(clean_foldx_mut)
brca2_struct['Clean_Mutation'] = brca2_struct['Mutation'].apply(clean_foldx_mut)

print("--- 🔗 3. MERGING DATASETS ---")
# Combine BRCA1 and BRCA2 Structure Data
struct_df = pd.concat([brca1_struct, brca2_struct], ignore_index=True)

# Merge Sequence Data with the Key
merged_seq = pd.merge(seq_df, key_df, on='#Uploaded_variation', how='inner')

# Create matching column names for the final merge
merged_seq['Clean_Mutation'] = merged_seq['Mutation']

# Final Grand Merge: Sequence + Structure
final_df = pd.merge(merged_seq, struct_df, on='Clean_Mutation', how='inner')

# Drop any duplicates (in case the sequence data had duplicate VEP transcripts)
final_df = final_df.drop_duplicates(subset=['Clean_Mutation'])

# Remove the redundant "Clean_Mutation" column to keep it tidy
final_df = final_df.drop(columns=['Clean_Mutation'])

print("--- 💾 4. SAVING FINAL DATASET ---")
output_file = 'FINAL_COMBINED_DATASET.csv'
final_df.to_csv(output_file, index=False)

print(f"✅ SUCCESS! Generated {output_file}")
print(f"📊 Final Dataset Shape: {final_df.shape[0]} rows (mutations) x {final_df.shape[1]} columns (features).")