import pymol
from pymol import cmd
import csv

pymol.finish_launching()
# count_sel1 = cmd.select('sel1', 'mBG17_epitope and chain C and name CB')
# print(f"Selected {count_sel1} atoms for sel1 from mBG17_epitope")

# structures = ['10_2_5', '11_1_6', '14_5_2', '14_5_4', '14_5_7'] # List your structure names here

rmsd_results = []
# for i in [8, 9, 10, 11, 12, 13, 14, 15, 16]:
#     for k in [1, 2, 3, 4, 5]:
#         for j in [1, 2, 3, 4, 5, 6, 7]:
structures = cmd.get_names('objects')
for pdb in structures[:-2]:
    print('pdb:',pdb)
    alignment_result = cmd.align(f'{pdb} and chain A', 'mBG17_epitope and chain A')
    if alignment_result[0] > 0:
        # Select Cβ atoms of chain B for each structure after alignment
        
        count_sel1 = cmd.select('sel1', f'{pdb} and chain B and name CB')
        count_sel2 = cmd.select('sel2', 'mBG17_epitope and chain B and name CB')
        
        # Proceed with RMSD calculation for chain B's Cβ atoms only if both selections have atoms
        if count_sel1 > 0 and count_sel2 > 0:
            # Calculate RMSD for Cβ atoms in chain B and store the result
            try:
                rmsd = cmd.rms_cur('sel1', 'sel2', matchmaker=4)
                rmsd_results.append((pdb, 'mBG17_epitope', rmsd))
            except:
                pass
        else:
            print(f"Skipping RMSD calculation for {pdb} and mBG17_epitope due to empty Cβ selection in chain B.")
        
        # Clear selections
        cmd.delete('sel1')
        cmd.delete('sel2')

rmsd_results_sorted = sorted(rmsd_results, key=lambda x: x[2])

file_path = '/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/ashlyn_starter_03202024/ashlyn_starter_ProteinMPNN_pdbs/Helical_peptide/CB_rmsd_results.csv'  # Adjust the path as needed
# Write the RMSD results to a CSV file
with open(file_path, mode='w') as csvfile:
    csvwriter = csv.writer(csvfile)
    csvfile.write('Structure 1, Structure 2, Cβ RMSD\n')  # Writing the header
    csvwriter.writerows(rmsd_results_sorted)

top_10_rmsd = rmsd_results_sorted[:10]
print("Top 10 Best Cβ RMSD Values:")
for i, result in enumerate(top_10_rmsd, start=1):
    print(f"{i}. Between {result[0]} and {result[1]}: {result[2]}")