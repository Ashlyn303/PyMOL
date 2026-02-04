import pymol
from pymol import cmd
import csv

pymol.finish_launching()

# structures = ['10_2_5', '11_1_6', '14_5_2', '14_5_4', '14_5_7'] # List your structure names here

rmsd_results = []
# for i in [8, 9, 10, 11, 12, 13, 14, 15, 16]:
#     for k in [1, 2, 3, 4, 5]:
#         for j in [1, 2, 3, 4, 5, 6, 7]:
structures = cmd.get_names('objects')
for pdb in structures[:-2]:
    #print('pdb:',pdb)
    alignment_result = pymol.cmd.align(pdb, 'mBG17_epitope')
    rmsd = alignment_result[0]  # Extract RMSD from the result
    rmsd_results.append((pdb, 'mBG17_epitope', rmsd))

rmsd_results_sorted = sorted(rmsd_results, key=lambda x: x[2])

file_path = '/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/ashlyn_starter_03202024/ashlyn_starter_ProteinMPNN_pdbs/Helical_peptide/rmsd_results.csv'  # Adjust the path as needed
# Write the RMSD results to a CSV file
with open(file_path, mode='w') as csvfile:
    csvwriter = csv.writer(csvfile)
    csvfile.write('Structure 1, Structure 2, RMSD\n')  # Writing the header
    csvwriter.writerows(rmsd_results_sorted)

top_10_rmsd = rmsd_results_sorted[:10]
print("Top 10 Best RMSD Values:")
for i, result in enumerate(top_10_rmsd, start=1):
    print(f"{i}. Between {result[0]} and {result[1]}: {result[2]}")