#!/usr/bin/env python
# Script to ray and save each of the 16 panels from saved scenes
import pymol
from pymol import cmd
import os

# Create output directory if it doesn't exist
output_dir = "Dropbox/CSU/Dissertations/Prelim/8V8F_16_panels"
if not os.path.exists(output_dir):
    os.makedirs(output_dir)

# Get list of all scenes
scene_list = cmd.get_scene_list()

# Loop through each scene, ray trace it, and save as a separate image
for i, scene_name in enumerate(scene_list):
    # Recall the scene
    cmd.scene(scene_name, "recall")
    
    # Give PyMOL a moment to update the view
    cmd.refresh()
    
    # Ray trace the scene
    cmd.ray(1200, 1200)
    
    # Save the ray-traced image with the scene name
    cmd.png(f"{scene_name}.png")
    
    print(f"Saved scene {i+1}/{len(scene_list)}: {scene_name}")

# Save the entire session
cmd.save("my_structure.pse")

print("All scenes have been ray traced and saved as separate PNG files.")
print("The full session has been saved as my_structure.pse")