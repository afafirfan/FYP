import os
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

# Setup
base_dir = r"C:\Users\hp\Downloads\foldx_runs"
domains = {
    "1JM7": "1jm7_cleaned_Repair.pdb",
    "1T29": "1t29_cleaned_Repair.pdb"
}

parser = PDBParser(QUIET=True)

for domain, pdb_filename in domains.items():
    domain_dir = os.path.join(base_dir, domain)
    pdb_path = os.path.join(domain_dir, pdb_filename)
    list_path = os.path.join(domain_dir, "individual_list.txt")
    
    if not os.path.exists(pdb_path) or not os.path.exists(list_path):
        continue
        
    print(f"\n--- Checking {domain} ---")
    
    # 1. Read the PDB sequence
    structure = parser.get_structure(domain, pdb_path)
    pdb_seq = {}
    for model in structure:
        for chain in model:
            if chain.id == 'A':
                for residue in chain:
                    if residue.id[0] == ' ': # Standard amino acid
                        pos = residue.id[1]
                        aa3 = residue.resname
                        aa1 = seq1(aa3) # Converts 'TYR' to 'Y'
                        pdb_seq[pos] = aa1
        break # Only need model 1
        
    # 2. Check the mutations
    with open(list_path, 'r') as f:
        mutations = f.readlines()
        
    valid_muts = []
    errors = 0
    
    for line in mutations:
        line = line.strip()
        if not line: continue
        
        mut_string = line.strip(';')
        wt_aa = mut_string[0]
        pos = int(mut_string[2:-1])
        
        # Check if the position exists in the PDB and matches the Wild-Type amino acid
        if pos in pdb_seq and pdb_seq[pos] == wt_aa:
            valid_muts.append(line)
        else:
            errors += 1
            
    # 3. Overwrite with only the valid ones
    with open(list_path, 'w') as f:
        f.write("\n".join(valid_muts))
        
    print(f"✅ Kept {len(valid_muts)} perfectly matching mutations.")
    print(f"🗑️ Removed {errors} mismatched/missing mutations.")