# PyMOL script to align multi-frame PDB files to a reference
# Usage: Run this script from PyMOL command line with:
# run /path/to/align_multiframe_pdbs.py

import os
import pymol
from pymol import cmd

# Initialize PyMOL
pymol.finish_launching()

# Define input and output directories
input_dir = "/Users/szu-hsuan/Dropbox/CSU/Tagteam/mBG17/mBG17_BB9/trajs"
output_dir = "/Users/szu-hsuan/Dropbox/CSU/Tagteam/mBG17/mBG17_BB9/trajs_aligned"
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

# Get list of PDB files in the input directory
pdb_files = [f for f in os.listdir(input_dir) if f.endswith(".pdb")]

# OPTION 1: Align all frames to reference and save as multi-frame PDB
def align_all_frames_to_reference():
    """Align all frames in each PDB to the reference structure"""
    
    for pdb_file in pdb_files:
        target_name = os.path.splitext(pdb_file)[0]
        output_path = os.path.join(output_dir, f"{target_name}_aligned.pdb")
        
        # Check if the aligned file already exists
        if os.path.exists(output_path):
            print(f"Skipping {pdb_file} - aligned file already exists at {output_path}")
            continue
        
        # Clear everything except reference
        try:
            cmd.delete("not reference")
        except:
            pass
        
        # Load multi-frame target structure
        cmd.load(os.path.join(input_dir, pdb_file), target_name)
        
        # Get the number of states/frames
        num_states = cmd.count_states(target_name)
        print(f"Processing {pdb_file} with {num_states} frames...")
        
        # Align each frame to the reference
        for state in range(1, num_states + 1):
            try:
                # Align specific state to reference
                cmd.align(f"{target_name} and state {state}", "reference")
                print(f"  Aligned frame {state}/{num_states}")
            except pymol.CmdException as e:
                print(f"  Failed to align frame {state}: {e}")
                # Try with CA atoms only if full alignment fails
                try:
                    cmd.align(f"{target_name} and state {state} and name CA", "reference and name CA")
                    print(f"  Aligned frame {state}/{num_states} using CA atoms")
                except pymol.CmdException as e2:
                    print(f"  Failed to align frame {state} even with CA atoms: {e2}")
        
        # Save all aligned frames as a single multi-frame PDB
        cmd.save(output_path, target_name)
        print(f"Saved aligned trajectory: {output_path}")

# OPTION 2: Align first frame to reference, then align all other frames to first frame
def align_trajectory_consistently():
    """Align first frame to reference, then align remaining frames to first frame"""
    
    for pdb_file in pdb_files:
        target_name = os.path.splitext(pdb_file)[0]
        output_path = os.path.join(output_dir, f"{target_name}_aligned.pdb")
        
        # Check if the aligned file already exists
        if os.path.exists(output_path):
            print(f"Skipping {pdb_file} - aligned file already exists at {output_path}")
            continue
        
        # Make sure reference structure is loaded and exists
        if "reference" not in cmd.get_names():
            print("  Reference structure missing, reloading...")
            try:
                cmd.load(reference_pdb, "reference")
                print(f"  Reloaded reference: {reference_pdb}")
            except Exception as e:
                print(f"  Failed to load reference structure: {e}")
                continue
        
        # Clear everything except reference
        try:
            objects_to_delete = [obj for obj in cmd.get_names() if obj != "reference"]
            for obj in objects_to_delete:
                cmd.delete(obj)
        except:
            pass
        
        # Load multi-frame target structure
        cmd.load(os.path.join(input_dir, pdb_file), target_name)
        
        # Get the number of states/frames
        num_states = cmd.count_states(target_name)
        print(f"Processing {pdb_file} with {num_states} frames...")
        
        # Verify both objects exist before alignment
        if target_name not in cmd.get_names():
            print(f"  ERROR: Target {target_name} not loaded properly")
            continue
        if "reference" not in cmd.get_names():
            print(f"  ERROR: Reference not available for alignment")
            continue
        
        # Use extraction method as primary approach (most reliable)
        print("  Using extraction method for reliable alignment...")
        try:
            aligned_objects = []
            first_temp = None
            
            for state in range(1, num_states + 1):
                temp_name = f"temp_state_{state}"
                
                # Clean up any existing temp object
                if temp_name in cmd.get_names():
                    cmd.delete(temp_name)
                
                # Extract this state into a temporary single-state object
                cmd.create(temp_name, target_name, state, 1)
                
                if state == 1:
                    # Align first frame to reference
                    try:
                        result = cmd.align(temp_name, "reference")
                        print(f"  Frame 1 → reference (RMSD: {result[0]:.3f})")
                        first_temp = temp_name
                    except Exception as e:
                        print(f"  Failed to align frame 1 to reference: {e}")
                        # Clean up and skip this file
                        for obj in cmd.get_names():
                            if obj.startswith("temp_state_"):
                                cmd.delete(obj)
                        break
                else:
                    # Align subsequent frames to the aligned first frame
                    try:
                        result = cmd.align(temp_name, first_temp)
                        if state % 10 == 0 or state == num_states:
                            print(f"  Aligned frames 1-{state} (last RMSD: {result[0]:.3f})")
                    except Exception as e:
                        print(f"  Warning: Failed to align frame {state}: {e}")
                        # Don't break - keep the unaligned frame
                
                aligned_objects.append(temp_name)
            
            if len(aligned_objects) == num_states and first_temp is not None:
                # Successfully processed all frames, now recreate the multi-state object
                print(f"  Recreating multi-state object with {len(aligned_objects)} aligned frames...")
                
                # Delete the original multi-state object
                cmd.delete(target_name)
                
                # Create new multi-state object from aligned temporary objects
                for i, temp_obj in enumerate(aligned_objects, 1):
                    if i == 1:
                        # Create the object with the first state
                        cmd.create(target_name, temp_obj)
                    else:
                        # Add subsequent states
                        cmd.create(target_name, temp_obj, 1, i)
                    
                    # Clean up the temporary object
                    cmd.delete(temp_obj)
                
                print(f"  Successfully created aligned trajectory with {num_states} frames")
                
            else:
                print(f"  ERROR: Could not process all frames ({len(aligned_objects)}/{num_states})")
                # Clean up any remaining temp objects
                for obj in cmd.get_names():
                    if obj.startswith("temp_state_"):
                        cmd.delete(obj)
                continue
                
        except Exception as extract_error:
            print(f"  Extraction method failed: {extract_error}")
            # Clean up any temp objects
            for obj in cmd.get_names():
                if obj.startswith("temp_state_"):
                    cmd.delete(obj)
            continue
        
        # Save all aligned frames
        try:
            cmd.save(output_path, target_name, state=0)
            print(f"  Saved to: {output_path}")
        except Exception as e:
            print(f"  Error saving file: {e}")
            continue
        
        # Verify the number of states were saved
        try:
            check_name = "check_temp"
            if check_name in cmd.get_names():
                cmd.delete(check_name)
            cmd.load(output_path, check_name)
            saved_states = cmd.count_states(check_name)
            cmd.delete(check_name)
            
            print(f"  Verification: {saved_states}/{num_states} frames saved")
            
            if saved_states != num_states:
                print(f"  WARNING: Expected {num_states} frames but saved {saved_states}")
            else:
                print(f"  SUCCESS: All {num_states} frames saved correctly")
        except Exception as e:
            print(f"  Could not verify saved file: {e}")
        
        print("  ---")  # Separator for readability

# OPTION 3: Save each frame as a separate aligned PDB file
def save_frames_separately():
    """Save each aligned frame as a separate PDB file"""
    
    for pdb_file in pdb_files:
        target_name = os.path.splitext(pdb_file)[0]
        
        # Create subdirectory for this trajectory's frames
        frame_output_dir = os.path.join(output_dir, target_name)
        if not os.path.exists(frame_output_dir):
            os.makedirs(frame_output_dir)
        
        # Clear everything except reference
        try:
            cmd.delete("not reference")
        except:
            pass
        
        # Load multi-frame target structure
        cmd.load(os.path.join(input_dir, pdb_file), target_name)
        
        # Get the number of states/frames
        num_states = cmd.count_states(target_name)
        print(f"Processing {pdb_file} with {num_states} frames...")
        
        # Process each frame
        for state in range(1, num_states + 1):
            frame_output_path = os.path.join(frame_output_dir, f"{target_name}_frame_{state:03d}_aligned.pdb")
            
            if os.path.exists(frame_output_path):
                print(f"  Skipping frame {state} - already exists")
                continue
            
            try:
                # Align specific state to reference
                cmd.align(f"{target_name} and state {state}", "reference")
                # Save only this frame
                cmd.save(frame_output_path, f"{target_name} and state {state}")
                print(f"  Saved aligned frame {state}: {frame_output_path}")
            except pymol.CmdException:
                try:
                    cmd.align(f"{target_name} and state {state} and name CA", "reference and name CA")
                    cmd.save(frame_output_path, f"{target_name} and state {state}")
                    print(f"  Saved aligned frame {state} (CA only): {frame_output_path}")
                except pymol.CmdException as e:
                    print(f"  Failed to process frame {state}: {e}")

# OPTION 2 Alternative: Manual state-by-state alignment
def align_trajectory_consistently_manual():
    """Manually align each frame - more explicit approach"""
    
    for pdb_file in pdb_files:
        target_name = os.path.splitext(pdb_file)[0]
        output_path = os.path.join(output_dir, f"{target_name}_aligned.pdb")
        
        if os.path.exists(output_path):
            print(f"Skipping {pdb_file} - aligned file already exists")
            continue
        
        # Clear everything except reference
        try:
            cmd.delete("not reference")
        except:
            pass
        
        # Load multi-frame target structure
        cmd.load(os.path.join(input_dir, pdb_file), target_name)
        num_states = cmd.count_states(target_name)
        print(f"Processing {pdb_file} with {num_states} frames...")
        
        # Create temporary objects for each state
        aligned_states = []
        
        for state in range(1, num_states + 1):
            temp_name = f"{target_name}_temp_{state}"
            
            # Extract this state into a temporary object
            cmd.create(temp_name, target_name, state, 1)
            
            if state == 1:
                # Align first frame to reference
                try:
                    result = cmd.align(temp_name, "reference")
                    print(f"  Frame 1 → reference (RMSD: {result[0]:.3f})")
                    first_frame_name = temp_name
                except pymol.CmdException as e:
                    print(f"  Failed to align frame 1: {e}")
                    continue
            else:
                # Align subsequent frames to first frame
                try:
                    result = cmd.align(temp_name, first_frame_name)
                    print(f"  Frame {state} → frame 1 (RMSD: {result[0]:.3f})")
                except pymol.CmdException as e:
                    print(f"  Failed to align frame {state}: {e}")
            
            aligned_states.append(temp_name)
        
        # Combine all aligned states back into a single multi-state object
        if aligned_states:
            # Delete the original object
            cmd.delete(target_name)
            
            # Create new multi-state object
            for i, state_name in enumerate(aligned_states, 1):
                if i == 1:
                    cmd.create(target_name, state_name)
                else:
                    cmd.create(target_name, state_name, 1, i)
                cmd.delete(state_name)  # Clean up temporary object
        
        # Save the aligned trajectory
        cmd.save(output_path, target_name, state=0)
        
        # Verify
        try:
            cmd.delete(f"{target_name}_check")
        except:
            pass
        cmd.load(output_path, f"{target_name}_check")
        saved_states = cmd.count_states(f"{target_name}_check")
        cmd.delete(f"{target_name}_check")
        
        print(f"Saved: {output_path} ({saved_states}/{num_states} frames)")

# Choose which method to use:
print("Starting multi-frame alignment...")

# Uncomment the method you want to use:
# align_all_frames_to_reference()  # Option 1: All frames aligned to reference
align_trajectory_consistently()  # Option 2: Frame 1 to ref, others to frame 1
# align_trajectory_consistently_manual()  # Option 2 Alternative: Manual approach
# save_frames_separately()         # Option 3: Save each frame separately

# Clean up
cmd.delete("all")
print("Multi-frame alignment complete!")

# Optional: Quit PyMOL when done (uncomment if needed)
# cmd.quit()