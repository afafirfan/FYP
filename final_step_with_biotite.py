import os
import pandas as pd
import re
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
import biotite.structure.io.pdb as pdb_io
import biotite.structure as struc

print("--- 🚀 INITIALIZING FINAL AGGREGATION PIPELINE ---")

base_dir = r"C:\Users\hp\Downloads\foldx_runs"
domains = {
    "1JM7": "1jm7_cleaned_Repair.pdb",
    "1T29": "1t29_cleaned_Repair.pdb"
}

# --- 1. EXTRACT FOLDX SCORES ---
print("\n1. Extracting FoldX Energy Scores...")
results = []

for domain, pdb_filename in domains.items():
    domain_dir = os.path.join(base_dir, domain)
    if not os.path.exists(domain_dir): continue
    
    list_path = os.path.join(domain_dir, "individual_list.txt")
    if not os.path.exists(list_path): continue
    
    with open(list_path, 'r') as f:
        mutations = [m.strip().strip(';') for m in f.readlines() if m.strip()]
        
    fxout_file = None
    for f in os.listdir(domain_dir):
        if f.startswith("Dif_") and f.endswith(".fxout"):
            fxout_file = os.path.join(domain_dir, f)
            break
            
    if fxout_file:
        with open(fxout_file, 'r') as f:
            lines = f.readlines()
            
        data_lines = [line for line in lines if line.strip() and not line.startswith('pdb')]
        
        for i, line in enumerate(data_lines):
            if i < len(mutations):
                mut = mutations[i]
                parts = line.split() 
                
                if len(parts) < 2: 
                    continue
                    
                try:
                    ddg = float(parts[1]) 
                except ValueError:
                    continue
                    
                match = re.search(r'(\d+)', mut)
                res_num = int(match.group(1)) if match else None
                
                results.append({
                    "Domain": domain,
                    "Mutation": mut,
                    "Residue_Num": res_num,
                    "DDG_Stability": ddg
                })

if not results:
    print("❌ ERROR: Collected 0 predictions.")
    exit()

df = pd.DataFrame(results)
print(f"   ✅ Collected {len(df)} FoldX predictions.")

# --- 2. CALCULATE EXPLAINABLE AI FEATURES ---
print("\n2. Calculating Structural Features (SASA & Biotite Secondary Structure)...")
parser = PDBParser(QUIET=True)
sr = ShrakeRupley()

feature_dict = {} 

for domain, pdb_filename in domains.items():
    pdb_path = os.path.join(base_dir, domain, pdb_filename)
    if not os.path.exists(pdb_path): continue
    
    # --- BIOPYTHON FOR SASA ---
    structure = parser.get_structure(domain, pdb_path)
    model = structure[0]
    sr.compute(structure, level="R")
    
    sasa_dict = {}
    if 'A' in model:
        for residue in model['A']:
            if residue.id[0] == ' ':
                sasa_dict[residue.id[1]] = round(residue.sasa, 2)

    # --- BIOTITE FOR SECONDARY STRUCTURE ---
    dssp_dict = {}
    try:
        # Read structure into Biotite
        biotite_file = pdb_io.PDBFile.read(pdb_path)
        atom_array = biotite_file.get_structure(model=1)
        chain_a = atom_array[atom_array.chain_id == 'A']
        
        # Calculate secondary structure elements (returns 'a', 'b', or 'c')
        sse = struc.annotate_sse(chain_a)
        
        # Map the results to residue numbers using Alpha Carbons (CA)
        ca_atoms = chain_a[chain_a.atom_name == 'CA']
        for i, atom in enumerate(ca_atoms):
            res_num = atom.res_id
            code = sse[i] if i < len(sse) else 'c'
            
            if code == 'a': dssp_dict[res_num] = 'Alpha Helix'
            elif code == 'b': dssp_dict[res_num] = 'Beta Strand'
            else: dssp_dict[res_num] = 'Loop/Coil'
    except Exception as e:
        print(f"   [!] Biotite failed for {domain}: {e}")

    # --- COMBINE FEATURES ---
    for res_num, sasa in sasa_dict.items():
        state = "Buried" if sasa < 10 else "Exposed"
        sec_struct = dssp_dict.get(res_num, "Unknown")
        feature_dict[(domain, res_num)] = {"SASA": sasa, "State": state, "DSSP": sec_struct}


df['SASA_Score'] = df.apply(lambda row: feature_dict.get((row['Domain'], row['Residue_Num']), {}).get("SASA", "NA"), axis=1)
df['Buried_Exposed'] = df.apply(lambda row: feature_dict.get((row['Domain'], row['Residue_Num']), {}).get("State", "NA"), axis=1)
df['Secondary_Structure'] = df.apply(lambda row: feature_dict.get((row['Domain'], row['Residue_Num']), {}).get("DSSP", "NA"), axis=1)

print("   ✅ Structural features mapped.")

# --- 3. GENERATE EXPLAINABLE AI REASONING ---
print("\n3. Generating AI Text Reasoning...")

def generate_reasoning(row):
    try:
        ddg = float(row['DDG_Stability'])
        sasa = float(row['SASA_Score'])
        state = row['Buried_Exposed']
        sec_struct = row['Secondary_Structure']
        
        if ddg > 1.6: stability_desc = "significantly destabilizes the protein"
        elif ddg < -1.6: stability_desc = "makes the protein overly rigid (stabilizing)"
        else: stability_desc = "has a neutral effect on stability"
            
        if state == "Buried":
            impact = "disrupting the internal hydrophobic core"
        else:
            impact = "altering the surface chemistry"
            
        return f"FoldX predicts this mutation {stability_desc} (DDG={ddg:.2f}). It is located on a {sec_struct} and is {state.lower()} (SASA {sasa:.2f}), likely {impact}."
        
    except Exception:
        return "Reasoning unavailable due to missing data."

df['AI_Explanation'] = df.apply(generate_reasoning, axis=1)
print("   ✅ AI reasoning generated.")

# --- 4. SAVE FINAL FILE ---
output_file = "FINAL_CLINVAR_SUBMISSION_1.csv"
df.to_csv(output_file, index=False)
print(f"\n🎉 ALL DONE! Your final dataset is saved as: {output_file}")