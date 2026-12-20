# It is recommended to run this script using the conda environment provided in 
# contrib/python/env-py_aspect.yml.

import pyvista as pv
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from cmcrameri import cm # Fabio Crameri's color maps
import numpy as np
import matplotlib.image as mpimg
from aspect_pyvista import render_2d, add_arrow_glyphs
import os
import sys

pv.set_plot_theme("document")

# As is, reading in solution-00000.pvtu and solution-00005.pvtu
# will plot the model at the first and fifth timesteps.
# To plot other time steps, change the path to point at different .pvtu files.
# For example, to generate an image at time step 1, change to path to: 
# "../output-convection-box/solution/solution-00001.pvtu"

mesh_1 = pv.read("../output-convection-box/solution/solution-00000.pvtu")
mesh_2 = pv.read("../output-convection-box/solution/solution-00005.pvtu")

# Define properties for the scalar bar arguments
sargs = dict(
    width=0.2,
    height=0.6,
    title="T",
    label_font_size=24,
    title_font_size=32,
    color="black",
    position_x=0.0,
    position_y=0.20,
    vertical=True
)

output_png_1 = "../doc/visit0000.png"
output_png_2 = "../doc/visit0001.png"

# render_2d and add_arrow_glyphs are functions from the aspect_pyvista module. The source code
# for the functions can be found at: contrib/python/plotting/src/aspect_pyvista.py
plotter,mesh_1 = render_2d(mesh_1,scalars="T",grid_enable=False,sargs=sargs,window_size=(1024,900),x_title="X Axis",y_title="Y Axis",n_x_labels=5,n_y_labels=5,axisFormat="%.1f",scalarbar_enable=True)
add_arrow_glyphs(plotter, mesh_1, arrows_normalize=mesh_1["velocity"])
img = plotter.screenshot(return_img=True)
plotter.close()
mpimg.imsave(output_png_1, img)

plotter,mesh_2 = render_2d(mesh_2,scalars="T",grid_enable=False,sargs=sargs,window_size=(1024,900),x_title="X Axis",y_title="Y Axis",n_x_labels=5,n_y_labels=5,axisFormat="%.1f",scalarbar_enable=True)
add_arrow_glyphs(plotter, mesh_2, arrows_normalize=mesh_2["velocity"])
img = plotter.screenshot(return_img=True)
plotter.close()
mpimg.imsave(output_png_2, img)
