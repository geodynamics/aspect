# This python module contains utility and helper functions 
# intended to make it easier to use pyvista to plot ASPECT solutions.
# For examples of how this module is used, refer to the plot_figure.py 
# scripts in some cookbook and benchmark directories.

from typing import Any, Sequence

import numpy as np
import pyvista as pv
import matplotlib.colors
from cmcrameri import cm

__all__ = ["camera_translate","add_arrow_glyphs","render_2d"]

# This dictionary can be updated with more entries for fields as needed
SCALARS_TO_FULLNAME = {
    "T":"Temperature (K)",
}

DEFAULT_SCALAR_BAR_ARGS = {
    "title":None,
    "height":0.13,
    "width":0.75,
    "position_x":0.125,
    "position_y":0.01,
    "title_font_size":40,
    "label_font_size":32,
    "vertical":False
}

def camera_translate(plotter: pv.Plotter, translation_delta: list[float])-> None:
    """Translates the position and focal point of a pyvista camera. 
    
    Moves the camera position and the focal point by the same 3D offset,
    which shifts the rendered image without any rotating or zooming. 

    This is useful for managing whitespace when plotting 2D images with scalar
    bars and titles.

    Args:
        plotter: The plotter whose camera to move. The camera's position is modified in place.
        translation_delta: list of floats, ``[dx,dy,dz]``

    Returns:
        None
    """


    pos, focal, view_up = plotter.camera_position
    delta = np.asarray(translation_delta, dtype=float)
    if delta.shape != (3,):
        raise ValueError(f"translation_delta must have 3 components, got shape {delta.shape}")
    plotter.camera_position = [tuple(np.asarray(pos) + delta),
                            tuple(np.asarray(focal) + delta),
                            view_up]

def add_arrow_glyphs(
        plotter: pv.Plotter,
        mesh: pv.DataSet,
        arrows_field:str | None = "velocity",
        arrows_cmap:matplotlib.colors.ListedColormap | None = cm.imola,
        arrows_scale:float | None = 0.08,
        arrows_normalize:np.ndarray | None = None,
        size:float | None = None)-> None:
    """Adds direction arrow glyphs for a vector field to a pyvista plotter.

    Draws arrow glyphs oriented along the vector field (e.g. the
    velocity) and scaled by the field's median magnitude. 
    The glyph actor is added to the plotter in place, so this can be
    called on the plotter object returned by ``render_2d``.

    Args:
        plotter: pyvista.Plotter
            The plotter the arrow glyph actor is added to.
        mesh: PyVista mesh (e.g. a loaded ``.pvtu`` solution) that must contain
            the ``arrows_field`` vector field.
        arrows_field: Name of the vector field the arrows represent. By default,
            the velocity of the solution is used.
        arrows_cmap: Colormap for the arrows.
        arrows_scale: Maximum arrow length as a fraction of the domain size.
        arrows_normalize: Optional vector array (e.g. the velocity of
            another run) whose median magnitude normalizes arrow sizes, so
            arrows from two panels with different magnitudes compare visually.
        size: Domain size in model units, used to scale the arrow lengths.
            Defaults to the mesh's own size. Pass the original domain size
            explicitly if the mesh has been rescaled (e.g. shrunk to make room
            for a scalar bar).

    Returns:
        None
    """

    if (size is None):
        size = max(mesh.bounds[1] - mesh.bounds[0], mesh.bounds[3] - mesh.bounds[2])

    # median magnitude of the field for arrow scaling
    if (arrows_normalize is None):
        if arrows_field not in mesh.point_data and arrows_field not in mesh.cell_data:
            available = ", ".join(list(mesh.point_data) + list(mesh.cell_data)) or "(none)"
            raise ValueError(
                f"field to plot as arrows {arrows_field!r} not found in mesh data; "
                f"available fields: {available}"
            )
        arrows_variable = mesh[arrows_field]
    else:
        arrows_variable = arrows_normalize
    arrows_mag = np.linalg.norm(arrows_variable, axis=1)
    arrows_median = float(np.median(arrows_mag[arrows_mag > 0])) if np.any(arrows_mag > 0) else 1.0
    arrows = mesh.glyph(scale=arrows_field, factor=(arrows_scale*size) / arrows_median, orient=arrows_field, tolerance=0.03)
    glyph_actor = plotter.add_mesh(arrows, cmap=arrows_cmap, show_scalar_bar=False,clim=[0,np.max(arrows_mag)])
    # Setting use_bounds to false here allows the camera to cleanly crop out the arrows
    # when using plotter.camera.tight(). This is noticeable when not drawing
    # scalar bars.
    glyph_actor.use_bounds = False

def render_2d(
              mesh: pv.DataSet,
              scalars: str, 
              clim:list[float] | None = None, 
              cmap:matplotlib.colors.ListedColormap | None = cm.vik, 
              scalarbar_enable:bool = True, 
              scalarbar_translate:float = 0.09,
              axisFormat:str  = "%.0f",
              axisPadding:float = 0.015,
              grid_enable:bool = False,
              camera_tight_crop:bool = False,
              bounds_enable:bool = True,
              sargs: dict[str, Any]  = None,
              window_size:Sequence[int] = (1024,1024),
              x_title:str  = "X Axis(m)",
              y_title:str  = "Y Axis(m)",
              n_x_labels:int = 6,
              n_y_labels:int = 6,
              background_color="white")-> tuple[pv.Plotter, pv.DataSet]:
    """Returns a pyvista plotter containing a 2D render of a pyvista mesh, together
    with the mesh as drawn by the plotter. Rendering is done offscreen. A scalar bar
    can also be rendered. This function is especially useful when making figures
    composed of separate panels, since you can quickly generate a single panel using
    this function. The returned plotter can be extended with further actors (e.g.
    arrow glyphs from ``add_arrow_glyphs``, which should be given the returned mesh)
    before the final image is obtained with ``plotter.screenshot(return_img=True)``.

    Args:
        mesh: PyVista mesh (e.g. a loaded ``.pvtu`` solution). Must contain the
            ``scalars`` field.
        scalars: Name of the mesh field to color the surface with.
        clim: ``[min, max]`` color range for the scalar field. By default this value is
            computed from the data's min and max.
        cmap: Colormap for the scalar field. In general 
            this should be a colormap from the cmcrameri package.
        scalarbar_enable: Whether to show the scalar bar.
        scalarbar_translate: How much to displace the mesh to make room for the scalarbar.
            Measured in fraction of the whole image.
        axisFormat: The formatting for decimal places in the axes labels.
        axisPadding: The amount of padding space to use around the axes.
        grid_enable: Whether or not to draw the cells of the mesh.
        camera_tight_crop: If true, tightly crop the image to the borders of the mesh. Can be
            helpful when composing multiple image next to each other as in the platelike boundary
            benchmark.
        sargs: Optional dict of scalar-bar arguments, passed through to pyvista's
            ``scalar_bar_args``. The title of the scalar bar is mapped from the ASPECT field output
            to a full name according to the SCALARS_TO_FULLNAME dict. For 
            example, the field `T` in the output data maps to the string `Temperature (K)`.
            The default sargs values are defined by the DEFAULT_SCALAR_BAR_ARGS dict.
        window_size: ``(width, height)`` of the rendered image in pixels.
        x_title: Label for the x axis.
        y_title: Label for the y axis.
        n_x_labels: Number of x-axis tick labels.
        n_y_labels: Number of y-axis tick labels.
        background_color: Background color of the rendered image.
        bounds_enable: Draw the bounds around the mesh or not.

    Returns:
        tuple[pv.Plotter, pv.DataSet]:
            The off-screen plotter containing the rendered mesh, and the mesh as
            drawn by it (scaled down to make room for a scalar bar, if one is
            enabled). The caller is responsible for taking the screenshot and
            closing the plotter.

    """
   
    # These variables are used to scale the scalar bar ticks properly. In some examples,
    # like the convection-box example, the mesh has a size of 1 so this isn't needed.
    bounds_original = mesh.bounds
    size = max(mesh.bounds[1] - mesh.bounds[0], mesh.bounds[3] - mesh.bounds[2])

    plotter = pv.Plotter(off_screen=True)
    plotter.window_size = window_size
    plotter.set_background(background_color)

    if (clim==None):
        clim = [mesh[scalars].min(), mesh[scalars].max()]

    # Make room for the scalar bar if there is one
    if (scalarbar_enable == True):
        mesh = mesh.scale(0.80)

    # If drawing grid, extract the grid.
    if (grid_enable):
        mesh_grid = mesh.extract_all_edges()
        if (scalarbar_enable == True):
            mesh_grid.scale(0.80)

    # If no sargs is passed, copy the default sargs.
    if sargs is None:
        sargs = dict(DEFAULT_SCALAR_BAR_ARGS) 
    # If the scalar bar argument dictionary title is set to None,
    # set it to the value of the scalars by default.
    if (sargs.get("title") is None):
        sargs["title"]=SCALARS_TO_FULLNAME.get(scalars)

    mesh_actor = plotter.add_mesh(mesh, scalars=scalars, cmap=cmap, clim=clim,
                    lighting=False, show_scalar_bar=scalarbar_enable,scalar_bar_args=sargs)
    if (grid_enable):
        grid_actor = plotter.add_mesh(mesh_grid, color="ivory_black", style="wireframe",line_width=0.3, opacity=1)
    
    # straight-down 2d camera; parallel_scale fits the render exactly onto the domain bounds
    plotter.camera_position = "xy"
    plotter.enable_parallel_projection()
    plotter.camera.parallel_scale = size / 2

    if (bounds_enable==True):
        # shows the axes labels on the actual mesh (show_axes shows a widget in 3d space)
        plotter.show_bounds(
        use_3d_text=False,use_2d=True, # These parameters make it easier to plot 2D data
        axes_ranges=bounds_original, # We scaled the mesh earlier, so we need to set the axes ranges to their true values
        location='outer',
        ticks='outside',
        xtitle=x_title,ytitle=y_title,
        grid=None,
        fmt=axisFormat,
        n_xlabels=n_x_labels,
        n_ylabels=n_y_labels,
        padding=axisPadding
        )

    if (camera_tight_crop):
        plotter.camera.tight(padding=0.0)

    # If drawing the scalar bar, move the camera upwards or sideways to
    # make room for the scalar bar under it. Need to move the
    # camera after setting camera_position to "xy", not before.
    if (scalarbar_enable):
        if (sargs.get("vertical")==False):
            camera_translate(plotter,[0,-scalarbar_translate*size,0])
        else:
            camera_translate(plotter,[-scalarbar_translate*size,0,0])



    return plotter, mesh
