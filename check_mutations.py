import os

# Files
pdb_file = "Cleaned_pdb7lyb_Repair.pdb"
mut_file = "individual_list.txt"
clean_mut_file = "valid_list.txt"

# 1. Read the PDB file and build a map of (chain, pos) -> amino_acid
pdb_sequence = {}
# Standard 3-letter to 1-letter mapping
aa_map = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
          'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
          'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
          'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'}

print(f"Reading {pdb_file}...")
with open(pdb_file, "r") as f:
    for line in f:
        if line.startswith("ATOM"):
            res_name = line[17:20].strip()
            chain = line[21]
            try:
                # Sometimes PDB files have insertion codes (e.g., 42A), ignoring for now
                pos = int(line[22:26].strip()) 
                
                if res_name in aa_map:
                    # e.g., ('M', 42) -> 'Y'
                    pdb_sequence[(chain, pos)] = aa_map[res_name]
            except ValueError:
                pass # Skip weirdly formatted lines

# 2. Read the mutation list and verify
valid_mutations = []
invalid_mutations = []

print(f"Validating {mut_file}...")
with open(mut_file, "r") as f:
    mutations = f.read().splitlines()

for m in mutations:
    if not m.strip(): continue # Skip empty lines
    m_clean = m.strip(";") # Remove the trailing semicolon
    
    wt = m_clean[0]
    chain = m_clean[1]
    mut = m_clean[-1]
    pos = int(m_clean[2:-1])
    
    # Check if the residue exists in the PDB
    if (chain, pos) in pdb_sequence:
        actual_wt = pdb_sequence[(chain, pos)]
        if wt == actual_wt:
            valid_mutations.append(m)
        else:
            invalid_mutations.append(f"{m} (PDB has {actual_wt}{pos}, not {wt}{pos})")
    else:
         invalid_mutations.append(f"{m} (Position {pos} not found in Chain {chain})")

# 3. Write the clean list
with open(clean_mut_file, "w") as f:
    f.write("\n".join(valid_mutations))

print(f"\n--- Validation Complete ---")
print(f"Valid mutations kept: {len(valid_mutations)}")
print(f"Invalid mutations skipped: {len(invalid_mutations)}")

if len(invalid_mutations) > 0:
    print("\nSkipped Examples:")
    for inv in invalid_mutations[:5]: # Show first 5
        print(f"  - {inv}")
        
print(f"\nSaved valid mutations to {clean_mut_file}. Use this file for FoldX.")