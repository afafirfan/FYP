import pandas as pd

print("--- 🚀 1. LOADING STRUCTURAL DATA ---")
brca1_struct = pd.read_csv(r"C:\Users\hp\Downloads\foldx_runs\FINAL_CLINVAR_SUBMISSION_1.csv") 
brca2_struct = pd.read_csv(r"C:\Users\hp\Downloads\foldx_runs\FINAL_BRCA2_SUBMISSION.csv")

print("--- 🧹 2. CLEANING MUTATION NAMES ---")
# Function to clean FoldX names (e.g., converting "CA64G" to "C64G")
def clean_foldx_mut(mut):
    mut = str(mut).strip()
    # If the second character is a letter (the chain), remove it
    if len(mut) > 3 and mut[0].isalpha() and mut[1].isalpha() and mut[2].isdigit():
        return mut[0] + mut[2:] 
    return mut

# Apply the cleaner so the mutations are perfectly formatted
brca1_struct['Clean_Mutation'] = brca1_struct['Mutation'].apply(clean_foldx_mut)
brca2_struct['Clean_Mutation'] = brca2_struct['Mutation'].apply(clean_foldx_mut)

print("--- 🧬 3. ADDING GENE LABELS ---")
# Add a column so you know which gene the data came from!
brca1_struct.insert(0, 'Gene', 'BRCA1')
brca2_struct.insert(0, 'Gene', 'BRCA2')

print("--- 🔗 4. COMBINING DATASETS ---")
# Stack them on top of each other into one master dataset
combined_struct = pd.concat([brca1_struct, brca2_struct], ignore_index=True)

print("--- 💾 5. SAVING COMBINED FILE ---")
output_file = 'COMBINED_STRUCTURE_DATA.csv'
combined_struct.to_csv(output_file, index=False)

print(f"✅ SUCCESS! Generated {output_file}")
print(f"📊 Combined Dataset Shape: {combined_struct.shape[0]} total structural mutations.")