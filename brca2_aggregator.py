import os
import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
import biotite.structure.io.pdb as pdb_io
import biotite.structure as struc

print("--- 🚀 INITIALIZING BRCA2 FINAL AGGREGATION ---")

base_dir = r"C:\Users\hp\Downloads\foldx_runs"
domains = {
    "3EU7": "3eu7_cleaned_Repair.pdb",
    "1N0W": "1n0w_cleaned_Repair.pdb",
    "1MJE": "1mje_cleaned_Repair.pdb"
}

results = []

# --- 1. EXTRACT SCORES ---
print("\n1. Extracting FoldX Energy Scores...")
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
                if len(parts) < 2: continue
                try:
                    ddg = float(parts[1])
                except ValueError:
                    continue

                # Dynamically extract the specific chain from the FoldX mutation string (e.g., WX31R -> Chain X)
                chain = mut[1]
                res_num = int(mut[2:-1])

                results.append({
                    "Domain": domain,
                    "Mutation": mut,
                    "Chain": chain,
                    "Residue_Num": res_num,
                    "DDG_Stability": ddg
                })

if not results:
    print("❌ ERROR: Collected 0 predictions. Ensure FoldX has finished running!")
    exit()

df = pd.DataFrame(results)
print(f"   ✅ Collected {len(df)} FoldX predictions.")

# --- 2. CALCULATE FEATURES ---
print("\n2. Calculating Structural Features (SASA & Biotite)...")
parser = PDBParser(QUIET=True)
sr = ShrakeRupley()
feature_dict = {}

for domain, pdb_filename in domains.items():
    pdb_path = os.path.join(base_dir, domain, pdb_filename)
    if not os.path.exists(pdb_path): continue

    structure = parser.get_structure(domain, pdb_path)
    model = structure[0]
    sr.compute(structure, level="R")

    # Only look at the chains that actually have our mutations
    relevant_chains = df[df['Domain'] == domain]['Chain'].unique()

    sasa_dict = {}
    for chain_id in relevant_chains:
        if chain_id in model:
            for residue in model[chain_id]:
                if residue.id[0] == ' ':
                    sasa_dict[(chain_id, residue.id[1])] = round(residue.sasa, 2)

    dssp_dict = {}
    try:
        biotite_file = pdb_io.PDBFile.read(pdb_path)
        atom_array = biotite_file.get_structure(model=1)

        for chain_id in relevant_chains:
            chain_atoms = atom_array[atom_array.chain_id == chain_id]
            if len(chain_atoms) == 0: continue
            
            sse = struc.annotate_sse(chain_atoms)
            ca_atoms = chain_atoms[chain_atoms.atom_name == 'CA']
            
            for i, atom in enumerate(ca_atoms):
                res_num = atom.res_id
                code = sse[i] if i < len(sse) else 'c'
                if code == 'a': dssp_dict[(chain_id, res_num)] = 'Alpha Helix'
                elif code == 'b': dssp_dict[(chain_id, res_num)] = 'Beta Strand'
                else: dssp_dict[(chain_id, res_num)] = 'Loop/Coil'
    except Exception as e:
        print(f"   [!] Biotite failed for {domain}: {e}")

    for (chain_id, res_num), sasa in sasa_dict.items():
        state = "Buried" if sasa < 10 else "Exposed"
        sec_struct = dssp_dict.get((chain_id, res_num), "Unknown")
        feature_dict[(domain, chain_id, res_num)] = {"SASA": sasa, "State": state, "DSSP": sec_struct}

df['SASA_Score'] = df.apply(lambda row: feature_dict.get((row['Domain'], row['Chain'], row['Residue_Num']), {}).get("SASA", "NA"), axis=1)
df['Buried_Exposed'] = df.apply(lambda row: feature_dict.get((row['Domain'], row['Chain'], row['Residue_Num']), {}).get("State", "NA"), axis=1)
df['Secondary_Structure'] = df.apply(lambda row: feature_dict.get((row['Domain'], row['Chain'], row['Residue_Num']), {}).get("DSSP", "NA"), axis=1)

# --- 3. REASONING ---
print("\n3. Generating AI Text Reasoning...")
def generate_reasoning(row):
    try:
        ddg = float(row['DDG_Stability'])
        sasa = float(row['SASA_Score'])
        state = row['Buried_Exposed']
        sec_struct = row['Secondary_Structure']

        if ddg > 1.6: stability_desc = "significantly destabilizes the BRCA2 protein complex"
        elif ddg < -1.6: stability_desc = "abnormally stabilizes the complex (making it too rigid)"
        else: stability_desc = "has a neutral effect on complex stability"

        if state == "Buried": impact = "disrupting the internal folding of the chain"
        else: impact = "altering the interaction surface with its binding partner"

        return f"FoldX predicts this mutation {stability_desc} (DDG={ddg:.2f}). Located on a {sec_struct} ({state.lower()}, SASA {sasa:.2f}), likely {impact}."
    except Exception:
        return "Reasoning unavailable."

df['AI_Explanation'] = df.apply(generate_reasoning, axis=1)

# --- 4. SAVE ---
output_file = "FINAL_BRCA2_SUBMISSION.csv"
df.to_csv(output_file, index=False)
print(f"\n🎉 ALL DONE! Your final BRCA2 dataset is saved as: {output_file}")