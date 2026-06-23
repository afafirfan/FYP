import os
import pandas as pd
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

# --- CONFIGURATION ---
clinvar_file = "brca2_clean_mutations.csv" 
base_dir = r"C:\Users\hp\Downloads\foldx_runs"

domains = {
    "3EU7": "3eu7_cleaned_Repair.pdb",
    "1N0W": "1n0w_cleaned_Repair.pdb",
    "1MJE": "1mje_cleaned_Repair.pdb"
}

# 1. Load the Clean BRCA2 Mutations
print(f"Loading mutations from {clinvar_file}...")
try:
    df = pd.read_csv(clinvar_file)
    col_name = 'mutation' if 'mutation' in df.columns else 'Mutation'
    all_muts = df[col_name].dropna().unique()
    print(f"✅ Loaded {len(all_muts)} unique BRCA2 missense mutations.")
except FileNotFoundError:
    print(f"❌ Error: Cannot find {clinvar_file}. Did you run clean_clinvar.py first?")
    exit()

parser = PDBParser(QUIET=True)

# 2. Smart Match against PDBs
for domain, pdb_file in domains.items():
    pdb_path = os.path.join(base_dir, pdb_file)
    if not os.path.exists(pdb_path):
        print(f"⚠️ Could not find {pdb_file}")
        continue
        
    structure = parser.get_structure(domain, pdb_path)
    model = structure[0]
    
    best_chain = None
    best_matches = 0
    valid_lines = []
    
    # Check every chain to see which one matches the BRCA2 ClinVar numbering
    for chain in model:
        matches = 0
        current_valid = []
        
        for m in all_muts:
            m = str(m).strip()
            try:
                wt = m[0]
                mut = m[-1]
                pos = int(m[1:-1])
                
                # If this position exists in this chain, and the amino acid matches
                if pos in chain and chain[pos].id[0] == ' ':
                    pdb_aa = seq1(chain[pos].resname)
                    if pdb_aa == wt:
                        matches += 1
                        current_valid.append(f"{wt}{chain.id}{pos}{mut};")
            except Exception:
                pass
                
        # If this chain has the most matches, it's the BRCA2 chain!
        if matches > best_matches:
            best_matches = matches
            best_chain = chain.id
            valid_lines = current_valid
            
    if best_matches > 0:
        print(f"✅ {domain}: Identified BRCA2 as Chain '{best_chain}' ({best_matches} matching mutations)")
        
        # Save the list directly into the specific folder
        out_dir = os.path.join(base_dir, domain)
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, "individual_list.txt"), "w") as f:
            f.write("\n".join(valid_lines))
    else:
        print(f"❌ {domain}: Could not match any BRCA2 mutations to this structure.")