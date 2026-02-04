# PyMOL script to align multiple CIF files to a reference
# Usage: Run this script from PyMOL command line with:
# run /path/to/align_cifs.py

import os
import pymol
from pymol import cmd

# Initialize PyMOL
pymol.finish_launching()

# Define input and output directories
# input_dir = "/Users/szu-hsuan/Dropbox/CSU/Tagteam/mBG17/mBG17_bindcraft_berg/mBG17_100_CDRs/Accepted"
# output_dir = "/Users/szu-hsuan/Dropbox/CSU/Tagteam/mBG17/mBG17_bindcraft_berg/mBG17_100_CDRs/Accepted_aligned"

# input_dir = "/Users/szu-hsuan/Dropbox/CSU/Tagteam/mBG17/mBG17_boltzgen_snowflake/run1_plain/out.mBG17_run1/final_ranked_designs/final_100_designs"
# output_dir = "/Users/szu-hsuan/Dropbox/CSU/Tagteam/mBG17/mBG17_boltzgen_snowflake/run1_plain/final_100_designs_aligned"

# input_dir = "/Users/szu-hsuan/Dropbox/CSU/Tagteam/mBG17/mBG17_boltzgen_snowflake/run2_hotspots/out.mBG17_run2/final_ranked_designs/final_100_designs"
# output_dir = "/Users/szu-hsuan/Dropbox/CSU/Tagteam/mBG17/mBG17_boltzgen_snowflake/run2_hotspots/final_100_designs_aligned"

# input_dir = "/Users/szu-hsuan/Dropbox/CSU/Tagteam/mBG17/mBG17_boltzgen_snowflake/run3_CDRs/out.mBG17_run3/final_ranked_designs/final_100_designs"
# output_dir = "/Users/szu-hsuan/Dropbox/CSU/Tagteam/mBG17/mBG17_boltzgen_snowflake/run3_CDRs/final_100_designs_aligned"

# input_dir = "/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/mBG17_rfd3_frost/mBG17/out.mBG17/rf3"
# output_dir = "/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/mBG17_rfd3_frost/mBG17/rf3_aligned"

# input_dir = "/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/mBG17_rfd3_berg/mBG17_run2/out.mBG17_run2/rf3"
# output_dir = "/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/mBG17_rfd3_berg/mBG17_run2/rf3_aligned"

# input_dir = "/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/mBG17_rfd3_berg/mBG17_run3/out.mBG17_run3/rf3"
# output_dir = "/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/mBG17_rfd3_berg/mBG17_run3/rf3_aligned"

# input_dir = "/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/mBG17_proteinhunter_snowflake/mBG17_AC/mBG17_run1/results_boltz/mBG17/high_iptm_pdb"
# output_dir = "/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/mBG17_proteinhunter_snowflake/mBG17_AC/mBG17_run1/high_iptm_pdb_aligned"

# input_dir = "/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/mBG17_proteinhunter_snowflake/mBG17_AC/mBG17_run2/results_boltz/mBG17/high_iptm_pdb"
# output_dir = "/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/mBG17_proteinhunter_snowflake/mBG17_AC/mBG17_run2/high_iptm_pdb_aligned"

# input_dir = "/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/mBG17_proteinhunter_snowflake/mBG17_AC/mBG17_run3/results_boltz/mBG17/high_iptm_pdb"
# output_dir = "/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/mBG17_proteinhunter_snowflake/mBG17_AC/mBG17_run3/high_iptm_pdb_aligned"

input_dir = "/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/mBG17_proteinhunter_snowflake/mBG17_AC/mBG17_run4/results_boltz/mBG17/high_iptm_pdb"
output_dir = "/Users/szu-hsuan/Dropbox/CSU/TagTeam/mBG17/mBG17_proteinhunter_snowflake/mBG17_AC/mBG17_run4/high_iptm_pdb_aligned"

reference_pdb = "/Users/szu-hsuan/Dropbox/CSU/Dissertations/Prelim/Chapter_3/mBG17_peptide.pdb"  # Reference structure

# Create output directory if it doesn't exist
if not os.path.exists(output_dir):
    os.makedirs(output_dir)

# Load reference structure
try:
    cmd.delete("reference")  # Remove reference if it already exists
except:
    pass
cmd.load(reference_pdb, "reference")

# Get list of CIF and PDB files in the input directory
structure_files = [f for f in os.listdir(input_dir) 
                   if (f.endswith(".cif") or f.endswith(".pdb")) 
                   and f != os.path.basename(reference_pdb)]

# Process each structure file
for structure_file in structure_files:
    # Get target name and determine output path
    target_name = os.path.splitext(structure_file)[0]
    
    # Determine output format (keep same as input, or change to .cif)
    if structure_file.endswith(".cif"):
        output_path = os.path.join(output_dir, f"{target_name}_aligned.cif")
    else:
        output_path = os.path.join(output_dir, f"{target_name}_aligned.pdb")
    
    # Check if the aligned file already exists
    if os.path.exists(output_path):
        print(f"Skipping {structure_file} - aligned file already exists at {output_path}")
        continue
    
    # Clear everything except reference
    try:
        cmd.delete(f"not reference")
    except:
        pass
    # Make sure target doesn't exist before loading
    try:
        cmd.delete(target_name)
    except:
        pass
    
    # Load target structure
    cmd.load(os.path.join(input_dir, structure_file), target_name)
    
    # Perform alignment
    try:
        # Try the standard alignment first
        cmd.align(target_name, "reference")
    except pymol.CmdException:
        # If that fails, try being more specific with selections
        print(f"Standard alignment failed for {structure_file}, trying alternative method...")
        # Use specific atom selections to ensure selections come from one object
        cmd.align(f"{target_name} and chain B", "reference and chain A")
    
    # Save aligned structure to output directory
    cmd.save(output_path, target_name)
    
    print(f"Aligned {structure_file} to {os.path.basename(reference_pdb)} and saved as {output_path}")

# Clean up
cmd.delete("all")
print("Alignment complete!")

# Optional: Quit PyMOL when done (uncomment if needed)
# cmd.quit()