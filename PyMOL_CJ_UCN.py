from pymol.cgo import CYLINDER, ALPHA
from pymol import cmd

UCN = [CYLINDER,
       90., 155., 0., 
       90., 155., 50., 
       130/2, 
       0.0, 0.0, 1.0, 
       0.0, 0.0, 1.0]

DNA = [CYLINDER,
       60., -100., 8., 
       60., -100., 27.+8., 
       16/2, 
       0.3, 0.3, 0.3, 
       1.0, 1.0, 1.0]

# obj.extend([ALPHA, 0.5])
#CYLINDER, 
# x1, y1, z1, x2, y2, z2, radius,
# red1, green1, blue1, red2, green2, blue2,

cmd.load_cgo(UCN,'UCN')
cmd.load_cgo(DNA,'DNA')