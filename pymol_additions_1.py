from pymol import cmd
from pymol import cmd, cgo
from pymol.cgo import *
from pymol.vfont import plain
import numpy as np
from pymol.cgo import LINEWIDTH, BEGIN, LINES, VERTEX, END, COLOR,CYLINDER, CONE, cyl_text
import math 

def show_axes(size=10):
    w = 0.1 * size  # cylinder width
    h = 0.3 * size  # cone height
    d = 0.2 * size  # cone base diameter
    
    axes = [
        CYLINDER, 
        0.0, 0.0, 0.0, 
        size, 0.0, 0.0, 
        w, 
        1.0, 0.0, 0.0, 
        1.0, 0.0, 0.0,
        
        CYLINDER, 
        0.0, 0.0, 0.0, 
        0.0, size, 0.0, 
        w, 
        0.0, 1.0, 0.0, 
        0.0, 1.0, 0.0,
        
        CYLINDER, 
        0.0, 0.0, 0.0, 
        0.0, 0.0, size, 
        w, 
        0.0, 0.0, 1.0, 
        0.0, 0.0, 1.0,
        
        CONE, 
        size, 0.0, 0.0, 
        size+h, 0.0, 0.0, 
        d, 
        0.0, 1.0, 0.0, 
        0.0, 1.0, 0.0, 
        0.0, 1.0, 1.0,
        
        CONE, 
        0.0, size, 0.0, 
        0.0, size+h, 0.0, 
        d, 
        0.0, 0.0, 1.0, 
        0.0, 0.0, 1.0, 
        0.0, 1.0, 1.0,
        
        CONE, 
        0.0, 0.0, size, 
        0.0, 0.0, size+h, 
        d, 
        0.0, 0.0, 0.0, 
        1.0, 0.0, 0.0, 
        1.0, 1.0, 1.0
    ]

    cyl_text(axes,plain,[size+1.5*h,0.,0.],'X',1,axes=[[size/2,0,0],[0,size/2,0],[0,0,size/2]])
    cyl_text(axes,plain,[0.,size+1.5*h,0.],'Y',1,axes=[[size/2,0,0],[0,size/2,0],[0,0,size/2]])
    cyl_text(axes,plain,[0.,0.,size+1.5*h],'Z',1,axes=[[size/2,0,0],[0,size/2,0],[0,0,size/2]])
    cmd.delete("axes")
    cmd.load_cgo(axes, "axes")
    cmd.set("cgo_line_width", 1.0)

#def reverse_states(objstr):
#    numstates = cmd.count_states(objstr)
#    cmd.set_state_order(objstr, range(numstates,0,-1))

def scale_bar(length=130, color=[0.0, 0.0, 0.0], width=10, size=10):    
    # Convert length to nm
    length_nm = length * 0.1
    label_text = f"{length_nm:.1f} nm"
    
    # Create the CGO object for the line
    obj = [
        LINEWIDTH, width,
        COLOR, color[0], color[1], color[2],
        BEGIN, LINES,
        VERTEX, 0.0, 0.0, 0.0,
        VERTEX, length, 0.0, 0.0,
        END
    ]
    
    # Add label using cyl_text
    cyl_text(obj,plain,[length/2, size/2, 0],label_text,0.5,axes=[[size/2,0,0],[0,size/2,0],[0,0,size/2]],color=[0.0, 0.0, 0.0])
    # Load the scale bar
    cmd.load_cgo(obj, 'scale_bar')


def reverse_states(objstr=None):
    if objstr is None:
        # Get the name of the only object if there's just one
        objects = cmd.get_names()
        if len(objects) == 1:
            objstr = objects[0]
        else:
            raise ValueError("Multiple objects present. Please specify an object name.")

    numstates = cmd.count_states(objstr)
    cmd.set_state_order(objstr, range(numstates, 0, -1))

def qutemol():
    print("""
set_color oxygen, [1.0,0.4,0.4]
set_color nitrogen, [0.5,0.5,1.0]
remove solvent
as spheres
util.cbaw
bg white
set light_count,8
set spec_count,1
set shininess, 10
set specular, 0.25
set ambient,0
set direct,0
set reflect,1.5
set ray_shadow_decay_factor, 0.1
set ray_shadow_decay_range, 2
unset depth_cue
# for added coolness
# set field_of_view, 60
ray
""")

def fancy_look():
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_cylindrical_helices", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("cartoon_flat_sheets", 0)
    cmd.set("cartoon_side_chain_helper", 1)
    cmd.set("sphere_scale", 0.5)
    cmd.set("stick_radius", 0.2)
    cmd.set("dash_gap", 0.3)
    cmd.set("dash_radius", 0.05)
    cmd.set("antialias", 2)
    cmd.set("fog", 1)
    cmd.set("ray_shadow", 0)
    cmd.set("depth_cue", 1)
    cmd.set("specular", 1)
    cmd.set("surface_quality", 1)
    
def contact_density(peptide_selection, scfv_selection, cutoff=8.0):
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
    print('contact_density:', contact_density)
    print('contact:', contacts)
    print('peptide_length:', peptide_length)

cmd.extend("show_axes", show_axes)
cmd.extend('reverse_states', reverse_states)
cmd.extend('qutemol', qutemol)
cmd.extend('fancy_look', fancy_look)
cmd.extend('contact_density', contact_density)
