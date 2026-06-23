import pandas as pd
import numpy as np
from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score, f1_score, roc_auc_score
from sklearn.impute import SimpleImputer
import matplotlib.pyplot as plt
import seaborn as sns
import warnings

# Suppress annoying warnings for a clean output
warnings.filterwarnings('ignore')

print("--- 🚀 1. LOADING & CLEANING DATA ---")
# 1. Load all four files
seq_df = pd.read_csv(r"C:\Users\hp\Downloads\preprocessed_dataset.csv", low_memory=False)
key_df = pd.read_csv(r"C:\IBA\FYP\mutation_mapping_key.csv")
brca1_struct = pd.read_csv(r"C:\Users\hp\Downloads\foldx_runs\FINAL_CLINVAR_SUBMISSION_1.csv") 
brca2_struct = pd.read_csv(r"C:\Users\hp\Downloads\foldx_runs\FINAL_BRCA2_SUBMISSION.csv")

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

print("--- 🔗 2. MERGING DATASETS ---")
# Combine BRCA1 and BRCA2 Structure Data
struct_df = pd.concat([brca1_struct, brca2_struct], ignore_index=True)

# Merge Sequence Data with the Key
merged_seq = pd.merge(seq_df, key_df, on='#Uploaded_variation', how='inner')
merged_seq['Clean_Mutation'] = merged_seq['Mutation'] # Rename to match

# Final Grand Merge: Sequence + Structure
final_df = pd.merge(merged_seq, struct_df, on='Clean_Mutation', how='inner')

# Drop any duplicates and any rows missing the target variable
final_df = final_df.dropna(subset=['PHENO_binary']).drop_duplicates(subset=['Clean_Mutation'])
y = final_df['PHENO_binary'].astype(int)

print(f"✅ Successfully matched {final_df.shape[0]} mutations containing BOTH sequence and structural data.")

print("\n--- ⚙️ 3. PREPARING AI FEATURES ---")
imputer = SimpleImputer(strategy='median')

# --- Feature Set 1: Sequence Only ---
seq_cols = ['EVE_SCORE', 'SIFT_score', 'PolyPhen_score', 'gnomADe_AF', 'LOEUF', 'ClinPred']
X_seq = final_df[seq_cols].copy()
X_seq_imputed = pd.DataFrame(imputer.fit_transform(X_seq), columns=X_seq.columns)

# --- Feature Set 2: Structure Only ---
# Force scores to be numeric, replacing any errors with NaN
final_df['DDG_Stability'] = pd.to_numeric(final_df['DDG_Stability'], errors='coerce')
final_df['SASA_Score'] = pd.to_numeric(final_df['SASA_Score'], errors='coerce')

struct_num = final_df[['DDG_Stability', 'SASA_Score']].copy()
struct_num_imputed = pd.DataFrame(imputer.fit_transform(struct_num), columns=struct_num.columns)

# Convert text categories (Buried/Exposed, Alpha Helix) to binary columns (0s and 1s)
struct_cat = pd.get_dummies(final_df[['Buried_Exposed', 'Secondary_Structure']], drop_first=True)
X_struct = pd.concat([struct_num_imputed, struct_cat.reset_index(drop=True)], axis=1)

# --- Feature Set 3: Combined ---
X_combined = pd.concat([X_seq_imputed, X_struct], axis=1)

print("\n--- 🧠 4. RUNNING RANDOM FOREST EXPERIMENTS ---")
# Split data into 70% Training / 30% Testing
X_train_seq, X_test_seq, y_train, y_test = train_test_split(X_seq_imputed, y, test_size=0.3, random_state=42, stratify=y)
X_train_str, X_test_str, _, _ = train_test_split(X_struct, y, test_size=0.3, random_state=42, stratify=y)
X_train_comb, X_test_comb, _, _ = train_test_split(X_combined, y, test_size=0.3, random_state=42, stratify=y)

def evaluate_model(name, X_train, X_test, y_train, y_test):
    # Initialize Random Forest
    rf = RandomForestClassifier(n_estimators=200, max_depth=5, random_state=42, class_weight='balanced')
    rf.fit(X_train, y_train)
    preds = rf.predict(X_test)
    
    # Calculate metrics
    acc = accuracy_score(y_test, preds)
    f1 = f1_score(y_test, preds, zero_division=0)
    
    print(f"{name: <32} | Accuracy: {acc*100:.1f}% | F1 Score: {f1:.3f}")
    return rf

rf_seq = evaluate_model("Experiment A (Sequence Only)", X_train_seq, X_test_seq, y_train, y_test)
rf_str = evaluate_model("Experiment B (Structure Only)", X_train_str, X_test_str, y_train, y_test)
rf_comb = evaluate_model("Experiment C (Combined Model)", X_train_comb, X_test_comb, y_train, y_test)

print("\n--- 📊 5. GENERATING FEATURE IMPORTANCE PLOT ---")
# Extract what the combined model learned
importances = rf_comb.feature_importances_
feat_df = pd.DataFrame({'Feature': X_combined.columns, 'Importance': importances})
feat_df = feat_df.sort_values('Importance', ascending=False)

# Draw the chart
plt.figure(figsize=(10, 6))
sns.barplot(data=feat_df, x='Importance', y='Feature', palette='magma')
plt.title('What Drives Cancer Prediction? (Combined Model Analysis)', fontsize=14, fontweight='bold')
plt.xlabel('Random Forest Feature Importance')
plt.ylabel('Features (Sequence & Structural)')
plt.tight_layout()

# Save the chart as an image
plt.savefig('Final_Feature_Importance.png', dpi=300)
print("🎉 All done! Saved 'Final_Feature_Importance.png' to your folder!")

# Print the top 3 features to the console
print("\nTop 3 Most Important Features:")
print(feat_df.head(3).to_string(index=False))