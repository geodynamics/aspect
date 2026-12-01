"""ParaView view of the convection onset model (stefan_convection_onset.prm).

Shows the temperature with isotherms and velocity arrows, and the
temperature anomaly relative to the conductive state (T minus its
horizontal mean), which shows the growth of the convective perturbation
before the flow becomes strong. The mesh deforms with the Stefan base.

Run in the ParaView GUI, locally or as a client of a pvserver:
    paraview --url=cs://localhost:11111 --script=pv_convection_onset.py
Set PV_BASE to the directory that holds output-stefan_convection_onset
(default: the benchmark directory on shasta), and PV_RUN to the output
directory of the run (default: output-stefan_convection_onset).
"""
import os

from paraview.simple import *

base = os.environ.get(
    "PV_BASE",
    "/work/max/sw/aspect-thermoelasticity/benchmarks/thermoelasticity/stefan/")
# PV_RUN selects the run, e.g. output-stefan_convection_onset_ocean.
run = os.environ.get("PV_RUN", "output-stefan_convection_onset")
pvd_file = os.path.join(base, run, "solution.pvd")

# Rendering on shasta fails (no X), so render on the client.
GetSettingsProxy('RenderViewSettings').RemoteRenderThreshold = 1e6

reader = PVDReader(registrationName='onset', FileName=pvd_file)
reader.PointArrays = ['velocity', 'T']
reader.UpdatePipelineInformation()

# Temperature anomaly: T minus the horizontal mean. Resample onto a regular
# grid (in the current, deformed geometry), and subtract the row averages.
resample = ResampleToImage(registrationName='resampled', Input=reader)
resample.SamplingDimensions = [224, 121, 1]
anomaly = ProgrammableFilter(registrationName='T anomaly', Input=resample)
anomaly.Script = """
import numpy as np
inp = self.GetInputDataObject(0, 0)
out = self.GetOutputDataObject(0)
out.ShallowCopy(inp)
nx, ny, nz = inp.GetDimensions()
from vtk.numpy_interface import dataset_adapter as dsa
d = dsa.WrapDataObject(inp)
T = np.array(d.PointData['T']).reshape(ny, nx)
mask = np.array(d.PointData['vtkValidPointMask']).reshape(ny, nx) > 0
Tm = np.where(mask, T, np.nan)
mean = np.nanmean(Tm, axis=1, keepdims=True)
dT = np.where(mask, Tm - mean, np.nan)
o = dsa.WrapDataObject(out)
o.PointData.append(dT.ravel(), 'T_anomaly')
"""
anomaly.RequestUpdateExtentScript = ''
anomaly.PythonPath = ''

layout = CreateLayout('Convection onset')
view_T = CreateView('RenderView')
view_dT = CreateView('RenderView')
AssignViewToLayout(view=view_T, layout=layout, hint=0)
layout.SplitVertical(0, 0.5)
AssignViewToLayout(view=view_dT, layout=layout, hint=2)

for v in (view_T, view_dT):
    v.InteractionMode = '2D'
    v.OrientationAxesVisibility = 0

# Temperature with isotherms and velocity arrows.
d_T = Show(reader, view_T)
ColorBy(d_T, ('POINTS', 'T'))
lut_T = GetColorTransferFunction('T')
lut_T.ApplyPreset('Inferno (matplotlib)', True)
lut_T.RescaleTransferFunction(100.0, 273.0)
lut_T.AutomaticRescaleRangeMode = 'Never'
d_T.SetScalarBarVisibility(view_T, True)
GetScalarBar(lut_T, view_T).Title = 'T (K)'

isotherms = Contour(registrationName='isotherms', Input=reader)
isotherms.ContourBy = ['POINTS', 'T']
isotherms.Isosurfaces = [125.0, 150.0, 175.0, 200.0, 225.0, 250.0]
d_iso = Show(isotherms, view_T)
d_iso.DiffuseColor = [1.0, 1.0, 1.0]
d_iso.AmbientColor = [1.0, 1.0, 1.0]
d_iso.ColorArrayName = ['POINTS', '']
d_iso.LineWidth = 1.5

glyphs = Glyph(registrationName='velocity arrows', Input=reader, GlyphType='Arrow')
glyphs.OrientationArray = ['POINTS', 'velocity']
glyphs.ScaleArray = ['POINTS', 'velocity']
glyphs.GlyphMode = 'Uniform Spatial Distribution (Surface Sampling)'
glyphs.MaximumNumberOfSamplePoints = 300
d_gl = Show(glyphs, view_T)
d_gl.ColorArrayName = ['POINTS', '']
d_gl.DiffuseColor = [0.3, 0.8, 1.0]
d_gl.AmbientColor = [0.3, 0.8, 1.0]


def rescale_glyphs():
    """Scale the arrows so that the fastest one is 3 km long."""
    reader.UpdatePipeline(GetAnimationScene().AnimationTime)
    rng = reader.PointData['velocity'].GetRange(-1)
    glyphs.ScaleFactor = 3000.0 / rng[1] if rng[1] > 0 else 1.0


# Temperature anomaly.
d_dT = Show(anomaly, view_dT)
d_dT.SetRepresentationType('Slice')
ColorBy(d_dT, ('POINTS', 'T_anomaly'))
lut_dT = GetColorTransferFunction('T_anomaly')
lut_dT.ApplyPreset('Cool to Warm', True)
lut_dT.AutomaticRescaleRangeMode = 'Grow and update every timestep'
lut_dT.NanOpacity = 0.0  # points of the image outside the deformed mesh
d_dT.SetScalarBarVisibility(view_dT, True)
GetScalarBar(lut_dT, view_dT).Title = 'T - horizontal mean (K)'
d_out = Show(reader, view_dT)
d_out.SetRepresentationType('Outline')
d_out.ColorArrayName = ['POINTS', '']

# Start at the last output, where convection is under way.
scene = GetAnimationScene()
scene.UpdateAnimationUsingDataTimeSteps()
scene.AnimationTime = reader.TimestepValues[-1]
rescale_glyphs()

for v in (view_T, view_dT):
    v.ResetCamera()
AddCameraLink(view_T, view_dT, 'onset-camera-link')

text = Text(registrationName='time')
text_disp = Show(text, view_T)
time_label = PythonAnnotation(registrationName='time label', Input=reader)
time_label.Expression = '"t = %.2f Myr" % (t_value/1e6)'
d_tl = Show(time_label, view_T)
d_tl.WindowLocation = 'Upper Center'
Hide(text, view_T)

SetActiveView(view_T)
Render(view_T)
Render(view_dT)

save_prefix = os.environ.get("PV_SAVE")
if save_prefix:
    SaveScreenshot(save_prefix + "-onset.png", layout, ImageResolution=[1600, 900])
