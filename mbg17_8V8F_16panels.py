# PyMol script to generate 16 panels for scFv-peptide interactions
import pymol
from pymol import cmd
import os

# Create output directory if it doesn't exist
output_dir = "scFv_peptide_panels"
if not os.path.exists(output_dir):
    os.makedirs(output_dir)

# Define the chains and their colors
chain_colors = {
    "A": "marine",          
    "B": "forest",         
    "C": "firebrick",       
    "D": "purple"           
}

# Updated peptide chain mapping based on your specification
peptide_chain_mapping = {
    "A": "H",  # Chain A pairs with peptide chain H
    "B": "E",  # Chain B pairs with peptide chain E
    "C": "F",  # Chain C pairs with peptide chain F
    "D": "G"   # Chain D pairs with peptide chain G
}

# Single color for all peptides
peptide_color = "orange"

# Fetch the structure
cmd.fetch("8V8F")
cmd.remove("solvent")
cmd.remove("resn SO4")

# Define the four types of views (one per row)
view_types = [
    {
        "name": "overview",
        "selections": [
            "chain CHAIN and (resi 95-118 or resi 47-66 or resi 161-180 or resi 231-242)",
            "chain CHAIN and (resi 59 or resi 105 or resi 171 or resi 236)",  # Side chain sticks for key residues
            "chain PEPTIDE"
        ],
        "settings": {"valence": 0}
    },
    {
        "name": "backbone_107_110",
        "selections": [
            "chain CHAIN and resi 95-118",  # Show only residues 95-118 on scFv
            "chain PEPTIDE"
        ],
        "special_display": True,
        "settings": {
            "cartoon_flat_sheets": 0
        }
    },
    {
        "name": "Y59_R6",
        "selections": [
            "chain CHAIN and (resi 47-66 or resi 231-242)",  # Show only these residues on scFv
            "chain PEPTIDE"
        ],
        "settings": {"valence": 0}
    },
    {
        "name": "Y171_interaction",
        "selections": [
            "chain CHAIN and resi 161-180",  # Show only residues 161-180 on scFv
            "chain PEPTIDE"
        ],
        "settings": {"valence": 0}
    }
]

# Common display settings for all panels
# cmd.set("cartoon_transparency", 0.3)
cmd.set("ray_shadows", 1)
cmd.bg_color("white")
cmd.set("cartoon_side_chain_helper", 1)

# Additional settings you requested for all panels
cmd.set("cartoon_tube_radius", 0.7)
cmd.set("stick_radius", 0.4)
cmd.set("ambient", 1)
cmd.set("specular", 0)
cmd.set("ray_trace_mode", 1)
cmd.set("antialias", 2)  # ray without outlines

# Panel labels for 4x4 grid
panel_labels = [
    "A", "B", "C", "D",   # Row 1: Overview
    "E", "F", "G", "H",   # Row 2: Backbone 107-110
    "I", "J", "K", "L",   # Row 3: Y59 and R6
    "M", "N", "O", "P"    # Row 4: Y171 interactions
]

# Generate each of the 16 panels - organized by view type first, then chain
panel_idx = 0
for view_idx, view_type in enumerate(view_types):
    for chain_idx, chain in enumerate(chain_colors.keys()):
        # Get the panel label
        panel_label = panel_labels[panel_idx]
        panel_idx += 1
        
        # Get corresponding peptide chain and color
        peptide_chain = peptide_chain_mapping[chain]
        color = chain_colors[chain]
        
        # Hide everything first
        cmd.hide("everything", "all")
        
        # For overview panels, we'll handle display specially
        if view_type["name"] == "overview":
            # Show only specified residues in the scFv chain
            cmd.show("cartoon", f"chain {chain} and (resi 95-118 or resi 47-66 or resi 161-180 or resi 231-242)")
            # Show the entire peptide
            cmd.show("cartoon", f"chain {peptide_chain}")
            # Show side chain sticks for key residues
            cmd.show("sticks", f"chain {chain} and (resi 59 or resi 105 or resi 171 or resi 236)")
            # Color sticks by element - use more specific selections
            cmd.select("key_residues", f"chain {chain} and (resi 59 or resi 105 or resi 171 or resi 236)")
            cmd.util.cnc("key_residues")
        else:
            # For other panels, show only the specified ranges
            if view_type["name"] == "backbone_107_110":
                # Initially show cartoon for the entire range
                cmd.show("cartoon", f"chain {chain} and resi 95-118")
                cmd.show("cartoon", f"chain {peptide_chain}")
            elif view_type["name"] == "Y59_R6":
                cmd.show("cartoon", f"chain {chain} and (resi 47-66 or resi 231-242)")
                cmd.show("cartoon", f"chain {peptide_chain}")
            elif view_type["name"] == "Y171_interaction":
                cmd.show("cartoon", f"chain {chain} and resi 161-180")
                cmd.show("cartoon", f"chain {peptide_chain}")
        
        # Apply view-specific settings
        for setting_name, setting_value in view_type["settings"].items():
            cmd.set(setting_name, setting_value)
        
        # Color all chains gray initially
        cmd.color("gray80", "all")
        
        # Color the specific chain with its assigned color
        cmd.color(color, f"chain {chain}")
        
        # Make the peptide chain orange
        cmd.color(peptide_color, f"chain {peptide_chain}")
        
        # Make peptide not transparent (scFv stays transparent)
        cmd.set("cartoon_transparency", 0, f"chain {peptide_chain}")
        
        # For overview panel, just zoom to the shown regions
        if view_type["name"] == "overview":
            cmd.zoom(f"(chain {chain} and (resi 95-118 or resi 47-66 or resi 161-180 or resi 231-242)) or chain {peptide_chain}", 2)
        else:
            # Create selections for this view
            actual_selections = []
            for sel in view_type["selections"]:
                actual_sel = sel.replace("CHAIN", chain).replace("PEPTIDE", peptide_chain)
                actual_selections.append(actual_sel)
                
            # Join all selections
            focus_residues = " or ".join(f"({sel})" for sel in actual_selections)
            
            # Create a named selection for the focus region
            cmd.select("focus_region", focus_residues)
            
            # Define interaction region
            cmd.select("interaction_region", f"(focus_region) or (chain {peptide_chain} within 6 of focus_region)")
            
            # Special handling for different rows while preserving existing stick/cartoon settings
            if view_type["name"] == "backbone_107_110":
                # For row 2 (panels E, F, G, H)
                # Hide cartoon for peptide, show main chain stick
                cmd.hide("cartoon", f"chain {peptide_chain}")
                cmd.show("sticks", f"chain {peptide_chain} and name CA+C+N+O")
                
                # Y105 and Y110: Keep cartoon, show side chain and main chain sticks
                cmd.show("cartoon", f"chain {chain} and (resi 105 or resi 110)")
                cmd.show("sticks", f"chain {chain} and (resi 105 or resi 110)")
                
                # 106-109: Hide cartoon, show main chain sticks
                cmd.hide("cartoon", f"chain {chain} and resi 106-109")
                cmd.show("sticks", f"chain {chain} and resi 106-109 and name CA+C+N+O")
                
                # 104 and 111: Show cartoon only (hide any sticks)
                cmd.show("cartoon", f"chain {chain} and (resi 104 or resi 111)")
                cmd.hide("sticks", f"chain {chain} and (resi 104 or resi 111)")
                
                # Color sticks by element
                cmd.select("all_sticks", f"(chain {chain} and ((resi 105-110) and visible)) or (chain {peptide_chain} and visible)")
                cmd.util.cnc("all_sticks")
                
            elif view_type["name"] == "Y59_R6":
                # For row 3 (panels I, J, K, L) - UPDATED REQUIREMENTS
                # Show cartoon for peptide
                cmd.show("cartoon", f"chain {peptide_chain}")
                
                # Show only side chain sticks for R6 on peptide
                cmd.show("sticks", f"chain {peptide_chain} and resn ARG and not name C+N+O")
                
                # Show side chain sticks for Y59
                cmd.show("sticks", f"chain {chain} and resi 59")
                
                # Show main chain sticks for residues 235-237
                cmd.hide("cartoon", f"chain {chain} and resi 236")
                cmd.show("sticks", f"chain {chain} and resi 235-237 and name CA+C+N+O")
                
                
                # Color sticks by element
                cmd.select("y59_sticks", f"chain {chain} and resi 59")
                cmd.util.cnc("y59_sticks")
                cmd.select("r235_237_sticks", f"chain {chain} and resi 235-237 and name CA+C+N+O")
                cmd.util.cnc("r235_237_sticks")
                cmd.select("r6_sticks", f"chain {peptide_chain} and resn ARG and not name C+N+O")
                cmd.util.cnc("r6_sticks")
                
            elif view_type["name"] == "Y171_interaction":
                # For row 4 (panels M, N, O, P)
                # Show sticks for residue 171
                cmd.show("sticks", f"chain {chain} and resi 171")
                
                # Show only Met on peptide as sticks, hide cartoon for Met
                cmd.hide("cartoon", f"chain {peptide_chain} and resn MET")
                cmd.show("sticks", f"chain {peptide_chain} and resn MET and name CA+C+N+O")
                
                cmd.hide("cartoon", f"chain {peptide_chain} and resn SER")
                cmd.show("sticks", f"chain {peptide_chain} and resn SER and name CA+C+N+O")
                
                cmd.show("cartoon", f"chain {peptide_chain} and resn SER or resn LEU")
                
                # Color sticks by element
                cmd.select("r171_sticks", f"chain {chain} and resi 171")
                cmd.util.cnc("r171_sticks")
                cmd.select("met_sticks", f"chain {peptide_chain} and resn MET")
                cmd.util.cnc("met_sticks")
                cmd.select("ser_sticks", f"chain {peptide_chain} and resn SER")
                cmd.util.cnc("ser_sticks")
            
            # Show hydrogen bonds
            cmd.distance("hbonds", f"chain {chain}", f"chain {peptide_chain}", mode=2, cutoff=3.5)
            cmd.color("yellow", "hbonds")
            
            # Center on the region of interest
            cmd.zoom("interaction_region", 2)
        
        # Save the current view as a scene
        scene_name = f"Panel_{panel_label}"
        cmd.scene(scene_name, "store")
        
        # Save the image
        panel_name = f"{panel_label}_{chain}_{view_type['name']}"
        cmd.png(f"{output_dir}/{panel_name}.png", ray=1, width=600, height=600, dpi=300)
        
        print(f"Generated panel {panel_name} and saved as scene {scene_name}")

print("All 16 panels generated successfully and saved as scenes!")