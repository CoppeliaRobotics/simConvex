'''luaExec
function sysCall_info()
    return {autoStart = false, menu = 'Geometry / Mesh\nConvex decomposition\nCoACD...'}
end
'''

from types import SimpleNamespace

import numpy as np

import sim
import simUI
import simConvex

state = SimpleNamespace()

duplicateOptions = {
    'noScripts': True,
    'noCustomData': True,
    'noObjectRefs': True,
    'noTextures': True,
    'noDna': True,
}


def sysCall_nonSimulation():
    if state.leaveNow:
        simUI.destroy(state.ui)
        if hasattr(state, 'params'):
            generated = []
            if len(state.sel) > 0:
                generated = generate(state.params)
            for c in state.convexSel:
                # Some shapes are already convex. Simply duplicate them:
                generated.append(
                    sim.scene.duplicateObjects([c], duplicateOptions)[0])
            sim.scene.selection = generated
            convex = True
            for c in generated:
                if not c.convex:
                    convex = False
            if not convex:
                sim.app.logError(
                    'One or more of the generated shapes is not convex.')
        else:
            if not state.abort:
                simUI.msgBox(
                    simUI.msgbox_type.info,
                    simUI.msgbox_buttons.ok,
                    "Convex Decomposition",
                    'The resulting selection is effectively empty, indicating '
                    'it does not contain any non-convex shapes that meet the '
                    'specified inclusion criteria..')
                sim.scene.selection = []
        sim.self.reset()


def sysCall_init():
    state.leaveNow = False
    state.abort = False
    sel = sim.scene.selection
    if len(sel) == 0 or sim.scene.simulation.state != sim.simulationState.stopped:
        simUI.msgBox(
            simUI.msgbox_type.info,
            simUI.msgbox_buttons.ok,
            "Convex Decomposition",
            'Make sure that at least one object is selected, and that '
            'simulation is not running.')
    else:
        missingPackages = checkPackages()
        if len(missingPackages) > 0:
            msg = ('You are missing some Python package that you should install with:\n'
                   + sim.app.defaultPython + ' -m pip install ' + missingPackages)
            simUI.msgBox(
                simUI.msgbox_type.warning,
                simUI.msgbox_buttons.ok,
                "Convex Decomposition", msg)
            sim.app.logError(msg)
        state.threshold = 100
        state.max_convex_hull = 101
        state.preprocess_mode = 102
        state.preprocess_resolution = 103
        state.resolution = 104
        state.mcts_nodes = 105
        state.mcts_iterations = 106
        state.mcts_max_depth = 107
        state.seed = 108
        state.pca = 109
        state.merge = 110
        state.model_shapes = 111
        state.hidden_shapes = 112
        state.adopt_colors = 113
        state.gen = 114
        state.print_details = 115
        state.ui = simUI.create(
          '''
          <ui title="CoACD Convex Decomposition" closeable="true" on-close="onClose" modal="true">
            <group flat="true" content-margins="0,0,0,0" layout="form">
                <label text="threshold:" />
                <spinbox id="100" minimum="0.02" maximum="1" value="0.05" step="0.01" on-change="updateUi" />
                <label text="max_convex_hull:" />
                <spinbox id="101" minimum="-1" maximum="10000" value="-1" step="10" on-change="updateUi" />
                <label text="preprocess_mode:" />
                <edit id="102" value="auto" on-change="updateUi" />
                <label text="preprocess_resolution:" />
                <spinbox id="103" minimum="1" maximum="1000" value="30" step="1" on-change="updateUi" />
                <label text="resolution:" />
                <spinbox id="104" minimum="1" maximum="10000" value="2000" step="100" on-change="updateUi" />
                <label text="mcts_nodes:" />
                <spinbox id="105" minimum="1" maximum="100" value="20" step="1" on-change="updateUi" />
                <label text="mcts_iterations:" />
                <spinbox id="106" minimum="1" maximum="1000" value="150" step="10" on-change="updateUi" />
                <label text="mcts_max_depth:" />
                <spinbox id="107" minimum="1" maximum="10" value="3" step="1" on-change="updateUi" />
                <label text="seed:" />
                <spinbox id="108" minimum="0" maximum="10000" value="0" step="1" on-change="updateUi" />
            </group>
            <checkbox id="109" text="pca" checked="false" on-change="updateUi" />
            <checkbox id="110" text="merge" checked="true" on-change="updateUi" />
            <checkbox id="111" text="include model shapes" checked="false" on-change="updateUi" />
            <checkbox id="112" text="exclude hidden shapes" checked="false" on-change="updateUi" />
            <checkbox id="113" text="adopt colors" checked="true" on-change="updateUi" />
            <checkbox id="115" text="print processing details" checked="true" on-change="updateUi" />
            <button id="114" text="Generate" on-click="initGenerate" />
          </ui>
          '''
        )


def checkPackages():
    retVal = ''
    try:
        import numpy as np
    except:
        if len(retVal) != 0:
            retVal += ' '
        retVal += 'numpy'
    try:
        import coacd
    except:
        if len(retVal) != 0:
            retVal += ' '
        retVal += 'coacd'
    return retVal


def onClose(ui):
    state.leaveNow = True
    state.abort = True


def updateUi(ui, a, b):
    pass


def initGenerate(ui, a):
    includeModelShapes = simUI.getCheckboxValue(state.ui, state.model_shapes) > 0
    excludeHiddenShapes = simUI.getCheckboxValue(state.ui, state.hidden_shapes) > 0
    state.adoptColors = simUI.getCheckboxValue(state.ui, state.adopt_colors) > 0
    state.printDetails = simUI.getCheckboxValue(state.ui, state.print_details) > 0
    s = sim.scene.selection
    selMap = {}
    for h in s:
        if not h.modelBase or not includeModelShapes:
            selMap[h] = True
        else:
            for t in h.tree:
                if t.type == 'shape':
                    selMap[t] = True
            if h.type == 'shape':
                selMap[h] = True
    state.sel = []
    state.convexSel = []
    for obj in selMap:
        if obj.type == 'shape':
            if not excludeHiddenShapes or obj.visible:
                if not obj.convex:
                    # not convex
                    state.sel.append(obj)
                else:
                    state.convexSel.append(obj)

    state.leaveNow = True
    if len(state.sel) + len(state.convexSel) > 0:
        state.params = {}

        state.params['threshold'] = float(simUI.getSpinboxValue(state.ui, state.threshold))
        state.params['max_convex_hull'] = int(simUI.getSpinboxValue(state.ui, state.max_convex_hull))
        state.params['preprocess_mode'] = simUI.getEditValue(state.ui, state.preprocess_mode)
        state.params['preprocess_resolution'] = int(simUI.getSpinboxValue(state.ui, state.preprocess_resolution))
        state.params['resolution'] = int(simUI.getSpinboxValue(state.ui, state.resolution))
        state.params['mcts_nodes'] = int(simUI.getSpinboxValue(state.ui, state.mcts_nodes))
        state.params['mcts_iterations'] = int(simUI.getSpinboxValue(state.ui, state.mcts_iterations))
        state.params['mcts_max_depth'] = int(simUI.getSpinboxValue(state.ui, state.mcts_max_depth))
        state.params['seed'] = int(simUI.getSpinboxValue(state.ui, state.seed))
        state.params['pca'] = simUI.getCheckboxValue(state.ui, state.pca) > 0
        state.params['merge'] = simUI.getCheckboxValue(state.ui, state.merge) > 0


def getShapeMesh(shape):
    mesh = shape.meshes[0]
    vertices = np.asarray(mesh.vertices, dtype=float)
    if vertices.shape[0] == 3:
        vertices = vertices.T
    indices = np.asarray(mesh.indices, dtype=np.int64).reshape(-1, 3)
    return vertices, indices


def generate(params):
    import coacd
    try:
        if hasattr(coacd, 'set_log_level'):
            coacd.set_log_level('info' if state.printDetails else 'off')
    except Exception:
        pass
    generated = []
    cnt = 1
    for h in state.sel:
        vertices, indices = getShapeMesh(h)
        sim.app.logInfo(
            'Generating CoACD convex decomposed equivalent shape ({}/{})... '
            '(input shape has {} triangular faces)'.format(
                cnt, len(state.sel), len(indices)))
        nh = getConvexDecomposed(h, params, state.adoptColors)
        generated.append(nh)
        vertices, indices = getShapeMesh(nh)
        sim.app.logInfo('Done. (output shape has {} triangular faces)'.format(len(indices)))
        cnt += 1
    sim.scene.announceChange()
    return generated


def extractSimpleShapes(shapes):
    retVal = []
    for shape in shapes:
        if shape.compound:
            nshapes = shape.ungroup()
            retVal.extend(extractSimpleShapes(nshapes))
        else:
            retVal.append(shape)
    return retVal


def getConvexDecomposed(shapeHandle, params, adoptColor):
    import coacd

    allShapes = sim.scene.duplicateObjects([shapeHandle], duplicateOptions)
    allShapes = extractSimpleShapes(allShapes)
    newShapes = []
    for shape in allShapes:
        pose = shape.worldPose
        vertices, indices = getShapeMesh(shape)
        vertices = ((pose.q.torotation() @ vertices.T).T
                    + np.asarray(pose.t, dtype=float).reshape(3))
        mesh = coacd.Mesh(vertices, indices)
        parts = coacd.run_coacd(mesh, **params)
        for part in parts:
            partVertices = np.asarray(part[0], dtype=float)
            partIndices = np.asarray(part[1], dtype=np.int64).reshape(-1, 3)
            nshape = sim.scene.createObject({
                'type': 'shape',
                'showEdges': False,
                'culling': False,
                'shadingAngle': 0.0,
                'mesh': {
                    'vertices': sim.Matrix(
                        3, len(partVertices),
                        partVertices.T.ravel(order='C').tolist()),
                    'indices': partIndices.ravel(order='C').tolist(),
                },
            })

            if not nshape.convex:
                # The sub-shape is not convex somehow. Improve:
                oldS = nshape
                hullHandle = simConvex.hull([oldS.handle])
                nshape = (sim.Object(hullHandle)
                          if isinstance(hullHandle, int) else hullHandle)
                sim.scene.removeObjects([oldS])
            nshape.relocateFrame()
            if adoptColor:
                nshape.applyColor.diffuse = shape.meshes[0].color.diffuse
                nshape.applyShadingAngle = shape.meshes[0].shadingAngle
            newShapes.append(nshape)

    sim.scene.removeObjects(allShapes)
    if len(newShapes) > 1:
        newShape = sim.scene.groupShapes(newShapes)
    else:
        newShape = newShapes[0]

    # Pose, BB:
    pose = shapeHandle.worldPose
    newShape.relocateFrame(pose)
    newShape.alignBoundingBox()

    # Dynamic aspects:
    newShape.dynamics.respondable = shapeHandle.dynamics.respondable
    newShape.dynamics.respondableMask = shapeHandle.dynamics.respondableMask
    newShape.dynamics.dynamic = shapeHandle.dynamics.dynamic
    newShape.dynamics.mass = shapeHandle.dynamics.mass
    newShape.dynamics.inertiaMatrix = shapeHandle.dynamics.inertiaMatrix
    newShape.dynamics.centerOfMass = shapeHandle.dynamics.centerOfMass

    # Various:
    newShape.name = shapeHandle.name + '_convexDecomposed'

    return newShape