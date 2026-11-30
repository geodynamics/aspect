# ParaView script for the output of cooling_ice_shell.prm.
#
# Usage (from benchmarks/thermoelasticity):
#   paraview --script=paraview_cooling_ice_shell.py
#
# Loads output-cooling_ice_shell/solution.pvd, computes the radial and
# tangential stresses (positive in extension) from the pressure and the
# elastic stress fields, shows the model column colored by the tangential
# stress, and plots both stresses and the temperature against radius along
# the axis of the column. The model column is very thin (0.5 km wide and
# 50 km deep), so the 3d view is stretched in the horizontal directions.

import os
from paraview.simple import *

directory = os.path.join(os.getcwd(), 'output-cooling_ice_shell')
solution = PVDReader(registrationName='solution.pvd', FileName=os.path.join(directory, 'solution.pvd'))

# The column is centered on the x axis: x is the radial direction and y, z
# are tangential directions.
stresses = Calculator(registrationName='tangential stress', Input=solution)
stresses.ResultArrayName = 'sigma_t (MPa)'
stresses.Function = '(-p + ve_stress_yy) / 1e6'
radial = Calculator(registrationName='radial stress', Input=stresses)
radial.ResultArrayName = 'sigma_r (MPa)'
radial.Function = '(-p + ve_stress_xx) / 1e6'

view = GetActiveViewOrCreate('RenderView')
display = Show(radial, view)
ColorBy(display, ('POINTS', 'sigma_t (MPa)'))
lut = GetColorTransferFunction('sigma_t (MPa)')
lut.ApplyPreset('Cool to Warm', True)
lut.RescaleTransferFunction(-50.0, 50.0)
display.SetScalarBarVisibility(view, True)
display.Scale = [1.0, 20.0, 20.0]
view.CameraPosition = [1.475e6, -2.0e5, 0.0]
view.CameraFocalPoint = [1.475e6, 0.0, 0.0]
view.CameraViewUp = [0.0, 0.0, 1.0]
view.ResetCamera()

# Plot over the axis of the column, from the base (r = 1450 km) to the
# surface (r = 1500 km).
line = PlotOverLine(registrationName='radial profile', Input=radial)
line.Point1 = [1.4500001e6, 0.0, 0.0]
line.Point2 = [1.4999999e6, 0.0, 0.0]
line.Resolution = 2000
layout = GetLayout()
chart = CreateView('XYChartView')
AssignViewToLayout(view=chart, layout=layout, hint=0)
line_display = Show(line, chart)
line_display.UseIndexForXAxis = 0
line_display.XArrayName = 'Points_X'
line_display.SeriesVisibility = ['sigma_t (MPa)', 'sigma_r (MPa)']
chart.LeftAxisTitle = 'stress (MPa)'
chart.BottomAxisTitle = 'radius (m)'
chart.BottomAxisUseCustomRange = 1
chart.BottomAxisRangeMinimum = 1.48e6
chart.BottomAxisRangeMaximum = 1.5e6

# start at the last output time
animation = GetAnimationScene()
animation.UpdateAnimationUsingDataTimeSteps()
animation.AnimationTime = solution.TimestepValues[-1]
Render(view)
Render(chart)
