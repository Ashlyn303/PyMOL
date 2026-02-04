import os
from pymol import cmd

def rotate_and_translate_protein(pdb):
    cmd.rotate("z", -107, pdb)
    cmd.rotate("x", -79, pdb)
    cmd.rotate("y", -6, pdb)
    cmd.translate([2, -14, 0], pdb)  # move [x, y, z]

# dir = '/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/ProteinMPNN3_1000designs_15aa_05082024/pdbs/'
dir = '/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/ProteinMPNN4_2000designs_10aa_06032024/pdbs/'

pdb_files = [f for f in os.listdir(dir) if f.endswith('.pdb')]
for pdb_file in pdb_files:
    pdb_name = pdb_file.split('.')[0]
    pdb_path = os.path.join(dir, pdb_file)
    cmd.load(pdb_path, pdb_name)

    rotate_and_translate_protein(pdb_name)
    save_dir = '/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/ProteinMPNN4_2000designs_10aa_06032024/rotated_pdbs/'
    cmd.save(save_dir+"rotated_"+pdb_file)
    cmd.delete(pdb_name)
# %%
