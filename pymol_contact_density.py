from pymol import cmd
import math
import csv
import pandas as pd

def calculate_contact_density(peptide_selection, scfv_selection, cutoff=8.0):
    # Get the beta carbon atoms for both selections
    peptide_cb = cmd.get_model(f"{peptide_selection} and name CB")
    scfv_cb = cmd.get_model(f"{scfv_selection} and name CB")
    
    # Count contacts
    contacts = 0
    for pep_atom in peptide_cb.atom:
        for scfv_atom in scfv_cb.atom:
            distance = math.sqrt(sum((a-b)**2 for a, b in zip(pep_atom.coord, scfv_atom.coord)))
            if distance <= cutoff:
                contacts += 1
    
    # Calculate peptide length
    peptide_length = cmd.count_atoms(f"{peptide_selection} and name CA")
    
    # Calculate and return contact density
    contact_density = contacts / peptide_length
    return contact_density, contacts, peptide_length

def save_to_csv(results, filename):
    with open(filename, 'w', newline='') as csvfile:
        csvwriter = csv.writer(csvfile)
        csvwriter.writerow(['PDB File', 'Peptide Selection', 'scFv Selection', 'Cutoff', 'Contact Density', 'Total Contacts', 'Peptide Length'])
        for result in results:
            csvwriter.writerow(result)

# Usage example
file_name = '/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/ProteinMPNN3_1000designs_15aa_05082024/tables/'
df = pd.read_csv(file_name+'mmalign_3_ansgstrom_alignment_RMSD_10_cutoff_pLDDT_0_all_corrected_seq_direction_v3.csv')
pdb_files = df['Model']

peptide_sel = "chain B"
scfv_sel = "chain A"
cutoff = 8.0
results = []
csv_filename = "/Users/szu-hsuan/Downloads/contact_density_results.csv"

for pdb in pdb_files.to_list():
    #P = PDB('/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/ProteinMPNN4_1000designs_10aa_06032024/pdbs/'+pdb+'.pdb')
    pdb_path = '/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/ProteinMPNN3_1000designs_15aa_05082024/pdbs/'+pdb+'.pdb'
    pdb_name = pdb
    cmd.load(pdb_path, pdb_name)
        
    try:
        # Calculate contact density
        density, total_contacts, pep_length = calculate_contact_density(peptide_sel, scfv_sel, cutoff)
        
        # Prepare results
        results.append([pdb_name, peptide_sel, scfv_sel, cutoff, density, total_contacts, pep_length])
        
        print(f"Processed {pdb_name}: Contact density = {density:.2f}")
    except Exception as e:
        print(f"Error processing {pdb_name}: {str(e)}")
    
    # Clean up - remove the loaded object
    cmd.delete(pdb_name)

    # Save all results to CSV
save_to_csv(results, csv_filename)
print(f"All results saved to {csv_filename}")
