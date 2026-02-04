from pymol import cmd, stored

# Load the structure
cmd.load('/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/ProteinMPNN3_1000designs_15aa_05082024/pdbs/mBG17.pdb', 'mBG17')

# Select Chain B
cmd.select('chainB', 'chain B')
print("Chain B selected.")

# Store the coordinates and residue information of Chain B
stored.residues = []
cmd.iterate_state(1, 'chainB', 'stored.residues.append((chain, resi, resn, index))')
print("Residues stored:", stored.residues)

# Reverse the order of the residues
stored.residues.reverse()
print("Residues reversed:", stored.residues)

# Create a new PDB string with reversed residues
pdb_lines = []
for chain, resi, resn, index in stored.residues:
    atom_selection = f'index {index}'
    pdb_lines.extend(cmd.get_pdbstr(atom_selection).splitlines())

# Save reversed Chain B to a temporary file
with open('temp_reversed_chainB.pdb', 'w') as f:
    for line in pdb_lines:
        f.write(line + '\n')
print("Reversed Chain B saved to temp_reversed_chainB.pdb.")

# Add the remaining lines of the original PDB (excluding Chain B) to pdb_lines
# First, save the original PDB file excluding Chain B
cmd.select('not_chainB', 'not chain B')
cmd.save('temp_not_chainB.pdb', 'not_chainB')
print("Original PDB excluding Chain B saved to temp_not_chainB.pdb.")

# Read the saved PDB file excluding Chain B
with open('temp_not_chainB.pdb', 'r') as f:
    not_chainB_lines = f.readlines()

# Combine the non-Chain B lines with the reversed Chain B lines
combined_pdb_lines = not_chainB_lines + pdb_lines

# Write the combined PDB to a new file
with open('mBG17_1.pdb', 'w') as f:
    for line in combined_pdb_lines:
        f.write(line + '\n')
print("Combined PDB saved to combined_reversed_chainB.pdb.")

# Optional: Load the new PDB file into PyMOL for verification
cmd.load('mBG17_1.pdb', 'mBG17_1')
print("New PDB loaded into PyMOL as reversed_chainB.")