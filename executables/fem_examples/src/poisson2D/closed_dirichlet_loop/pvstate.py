from pathlib import Path

# state file generated using paraview version 6.2.1
import paraview
paraview.compatibility.major = 6
paraview.compatibility.minor = 2

#### import the simple module from the paraview
from paraview.simple import *
#### disable automatic camera reset on 'Show'
paraview.simple._DisableFirstRenderCameraReset()

# ----------------------------------------------------------------
# setup views used in the visualization
# ----------------------------------------------------------------

# Create a new 'Render View'
renderView1 = CreateView('RenderView')
renderView1.Set(
    ViewSize=[2133, 1089],
    CenterOfRotation=[1.0, 2.000023224391043, 1.7434358596801758e-05],
    CameraPosition=[-0.8454703036638118, 5.561094812445716, 1.97529811892337],
    CameraFocalPoint=[1.2169466908305329, 2.0958865684478045, 0.0601959964299518],
    CameraViewUp=[0.19028507119181343, -0.3856893111937335, 0.9027930808953012],
)

SetActiveView(None)

# ----------------------------------------------------------------
# setup view layouts
# ----------------------------------------------------------------

# create new layout object 'Layout #1'
layout1 = CreateLayout(name='Layout #1')
layout1.AssignView(0, renderView1)
layout1.SetSize(2133, 1089)

# ----------------------------------------------------------------
# restore active view
SetActiveView(renderView1)
# ----------------------------------------------------------------

# ----------------------------------------------------------------
# setup the data processing pipelines
# ----------------------------------------------------------------

# create a new 'VTKHDF Reader'
outputvtkhdf = VTKHDFReader(registrationName='output.vtkhdf', FileName=[str(Path(__file__).absolute().parent / 'output.vtkhdf')])
outputvtkhdf.Set(
    CellArrayStatus=['residual-indicator', 'adaptation-mark', 'refinement-level', 'id', 'DoFs', 'polynomial-order'],
    PointArrayStatus=['state-components', 'load-components', 'residual-components', 'state', 'load', 'residual', 'prescribed-state'],
)

# create a new 'Extract Block'
extractBlock2 = ExtractBlock(registrationName='dirichlet-1d', Input=outputvtkhdf)
extractBlock2.Set(
    Assembly='Hierarchy',
    Selectors=['/Root/dirichlet-1d'],
)

# create a new 'Warp By Scalar'
warpByScalar2 = WarpByScalar(registrationName='warped-dirichlet-1d', Input=extractBlock2)
warpByScalar2.Scalars = ['POINTS', 'state']

# create a new 'Extract Block'
extractBlock3 = ExtractBlock(registrationName='cells', Input=outputvtkhdf)
extractBlock3.Set(
    Assembly='Hierarchy',
    Selectors=['/Root/cells'],
)

# create a new 'Extract Block'
extractBlock1 = ExtractBlock(registrationName='scatter', Input=outputvtkhdf)
extractBlock1.Set(
    Assembly='Hierarchy',
    Selectors=['/Root/scatter'],
)

# create a new 'Warp By Scalar'
warpByScalar3 = WarpByScalar(registrationName='warped-cells', Input=extractBlock3)
warpByScalar3.Scalars = ['POINTS', 'state']

# create a new 'Warp By Scalar'
warpByScalar1 = WarpByScalar(registrationName='warped-scatter', Input=extractBlock1)
warpByScalar1.Scalars = ['POINTS', 'state']

# ----------------------------------------------------------------
# setup the visualization in view 'renderView1'
# ----------------------------------------------------------------

# show data from warpByScalar2
warpByScalar2Display = Show(warpByScalar2, renderView1, 'UnstructuredGridRepresentation')

# trace defaults for the display properties.
warpByScalar2Display.Set(
    Representation='Wireframe',
    ColorArrayName=['POINTS', ''],
    LineWidth=5.0,
    Assembly='Hierarchy',
)

# init the 'Piecewise Function' selected for 'ScaleTransferFunction'
warpByScalar2Display.ScaleTransferFunction.Points = [-0.01584479567673966, 0.0, 0.5, 0.0, 0.015848330845645228, 1.0, 0.5, 0.0]

# init the 'Piecewise Function' selected for 'OpacityTransferFunction'
warpByScalar2Display.OpacityTransferFunction.Points = [-0.01584479567673966, 0.0, 0.5, 0.0, 0.015848330845645228, 1.0, 0.5, 0.0]

# show data from warpByScalar3
warpByScalar3Display = Show(warpByScalar3, renderView1, 'UnstructuredGridRepresentation')

# trace defaults for the display properties.
warpByScalar3Display.Set(
    Representation='Wireframe',
    ColorArrayName=['POINTS', ''],
    Assembly='Hierarchy',
)

# init the 'Piecewise Function' selected for 'ScaleTransferFunction'
warpByScalar3Display.ScaleTransferFunction.Points = [-0.0033793474261785725, 0.0, 0.5, 0.0, 0.003438497504631833, 1.0, 0.5, 0.0]

# init the 'Piecewise Function' selected for 'OpacityTransferFunction'
warpByScalar3Display.OpacityTransferFunction.Points = [-0.0033793474261785725, 0.0, 0.5, 0.0, 0.003438497504631833, 1.0, 0.5, 0.0]

# show data from warpByScalar1
warpByScalar1Display = Show(warpByScalar1, renderView1, 'UnstructuredGridRepresentation')

# get color transfer function/color map for 'state'
stateLUT = GetColorTransferFunction('state')
stateLUT.Set(
    RGBPoints=GenerateRGBPoints(
        range_min=-0.9973887895349236,
        range_max=0.9973245403433548,
    ),
    ScalarRangeInitialized=1.0,
)

# trace defaults for the display properties.
warpByScalar1Display.Set(
    Representation='Surface',
    ColorArrayName=['POINTS', 'state'],
    LookupTable=stateLUT,
    Assembly='Hierarchy',
)

# init the 'Piecewise Function' selected for 'ScaleTransferFunction'
warpByScalar1Display.ScaleTransferFunction.Points = [-0.03793523868251079, 0.0, 0.5, 0.0, 0.03793112511189988, 1.0, 0.5, 0.0]

# init the 'Piecewise Function' selected for 'OpacityTransferFunction'
warpByScalar1Display.OpacityTransferFunction.Points = [-0.03793523868251079, 0.0, 0.5, 0.0, 0.03793112511189988, 1.0, 0.5, 0.0]

# setup the color legend parameters for each legend in this view

# get color legend/bar for stateLUT in view renderView1
stateLUTColorBar = GetScalarBar(stateLUT, renderView1)
stateLUTColorBar.Set(
    WindowLocation='Upper Right Corner',
    Title='state',
    ComponentTitle='',
)

# set color bar visibility
stateLUTColorBar.Visibility = 1

# show color legend
warpByScalar1Display.SetScalarBarVisibility(renderView1, True)

# ----------------------------------------------------------------
# setup color maps and opacity maps used in the visualization
# note: the Get..() functions create a new object, if needed
# ----------------------------------------------------------------

# get opacity transfer function/opacity map for 'state'
statePWF = GetOpacityTransferFunction('state')
statePWF.Set(
    Points=[-0.9973887895349236, 0.0, 0.5, 0.0, 0.9973245403433548, 1.0, 0.5, 0.0],
    ScalarRangeInitialized=1,
)

# ----------------------------------------------------------------
# setup animation scene, tracks and keyframes
# note: the Get..() functions create a new object, if needed
# ----------------------------------------------------------------

# get time animation track
timeAnimationCue1 = GetTimeTrack()

# initialize the animation scene

# get the time-keeper
timeKeeper1 = GetTimeKeeper()

# initialize the timekeeper

# initialize the animation track

# get animation scene
animationScene1 = GetAnimationScene()

# initialize the animation scene
animationScene1.Set(
    ViewModules=renderView1,
    Cues=timeAnimationCue1,
    AnimationTime=0.0,
)

# ----------------------------------------------------------------
# restore active source
SetActiveSource(warpByScalar1)
# ----------------------------------------------------------------

# ----------------------------------------------------------------
# setup camera links
# ----------------------------------------------------------------


##--------------------------------------------
## You may need to add some code at the end of this python script depending on your usage, eg:
#
## Render all views to see them appears
# RenderAllViews()
#
## Interact with the view, usefull when running from pvpython
# Interact()
#
## Save a screenshot of the active view
# SaveScreenshot("path/to/screenshot.png")
#
## Save a screenshot of a layout (multiple splitted view)
# SaveScreenshot("path/to/screenshot.png", GetLayout())
#
## Save all "Extractors" from the pipeline browser
# SaveExtracts()
#
## Save a animation of the current active view
# SaveAnimation()
#
## Please refer to the documentation of paraview.simple
## https://www.paraview.org/paraview-docs/nightly/python/
##--------------------------------------------