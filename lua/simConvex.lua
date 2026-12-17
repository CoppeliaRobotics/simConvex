local simConvex = loadPlugin 'simConvex'
local sim = require 'sim-1'
local simEigen = require 'simEigen'

function simConvex.hull(handles, growth)
    local vert = {}
    for _, h in ipairs(handles) do
        local t = sim.getObjectType(h)
        if t == sim.sceneobject_shape then
            local v = sim.getShapeMesh(h)
            local m = sim.getObjectMatrix(h)
            v = sim.multiplyVector(m, v)
            for _, x in ipairs(v) do table.insert(vert, x) end
        elseif t == sim.sceneobject_dummy then
            local p = sim.getObjectPosition(h)
            for _, x in ipairs(p) do table.insert(vert, x) end
        elseif t == sim.sceneobject_pointcloud then
            local v = sim.getPointCloudPoints(h)
            local m = sim.getObjectMatrix(h)
            v = sim.multiplyVector(m, v)
            for _, x in ipairs(v) do table.insert(vert, x) end
        elseif t == sim.sceneobject_octree then
            local v = sim.getOctreeVoxels(h)
            local vsh = 0.5 * sim.getObjectFloatParam(h, sim.octreefloatparam_voxelsize)
            local m = sim.getObjectMatrix(h)
            local vx = simEigen.Vector{m[1], m[5], m[9]} * vsh
            local vy = simEigen.Vector{m[2], m[6], m[10]} * vsh
            local vz = simEigen.Vector{m[3], m[7], m[11]} * vsh
            for x = -1, 1, 2 do
                for y = -1, 1, 2 do
                    for z = -1, 1, 2 do
                        local d = vx * x + vy * y + vz * z
                        local m2 = table.clone(m)
                        m2[4] = m2[4] + d[1]
                        m2[8] = m2[8] + d[2]
                        m2[12] = m2[12] + d[3]
                        local v2 = sim.multiplyVector(m2, v)
                        for _, xx in ipairs(v2) do table.insert(vert, xx) end
                    end
                end
            end
        else
            sim.addLog(sim.verbosity_warnings, 'unsupported object type: ' .. t)
        end
    end
    if #vert == 0 then error('empty input') end
    local v, i = simConvex._ghull(vert, growth)
    local h = sim.createShape(0, 0.0, v, i)
    return h
end

function simConvex.qhull(vertices, growth)
    local vert, ind = simConvex._ghull(vertices, growth)
    return vert, ind
end

function simConvex._ghull(vertices, growth)
    growth = growth or 0.0
    local vert, ind = sim._qhull(vertices)
    if growth > 0.0 then
        local nvert = {}
        for j = 0, #ind / 3 - 1 do
            local indd = {ind[3 * j + 1], ind[3 * j + 2], ind[3 * j + 3]}
            local w = {simEigen.Vector({vert[3 * indd[1] + 1], vert[3 * indd[1] + 2], vert[3 * indd[1] + 3]}),
                       simEigen.Vector({vert[3 * indd[2] + 1], vert[3 * indd[2] + 2], vert[3 * indd[2] + 3]}),
                       simEigen.Vector({vert[3 * indd[3] + 1], vert[3 * indd[3] + 2], vert[3 * indd[3] + 3]}) }
            local v12 = w[1] - w[2]
            local v13 = w[1] - w[3]
            local n = v12:cross(v13)
            n = n:normalized() * growth
            for k = -1.0, 1.0, 2.0 do
                for l = 1, 3 do
                    local vv = w[l] + n * k
                    nvert[#nvert + 1] = vv[1]
                    nvert[#nvert + 1] = vv[2]
                    nvert[#nvert + 1] = vv[3]
                end
            end
        end
        vert, ind = sim._qhull(nvert) -- sim.getQHull(nvert)
    end
    return vert, ind
end

simConvex.hacd = wrap(simConvex.hacd, function(origFunc)
    return function(obj, op)
        local sim = require'sim-2'
        if isinstance(obj, sim.Object) then
            return sim.ObjectArray(origFunc(obj.handle, op))
        else
            return origFunc(obj, op)
        end
    end
end)

simConvex.vhacd = wrap(simConvex.vhacd, function(origFunc)
    return function(obj, op)
        local sim = require'sim-2'
        if isinstance(obj, sim.Object) then
            return sim.ObjectArray(origFunc(obj.handle, op))
        else
            return origFunc(obj, op)
        end
    end
end)

-- Supported options (passed through to coacd.run_coacd, with CoACD defaults):
-- threshold, max_convex_hull, preprocess_mode, preprocess_resolution,
-- resolution, mcts_nodes, mcts_iterations, mcts_max_depth, pca, merge,
-- decimate, max_ch_vertex, extrude, extrude_margin, apx_mode, seed,
-- real_metric.
function simConvex.coacd(obj, options)
    local sim = require'sim-2'
    local isOOP = isinstance(obj, sim.Object)
    if isOOP then
        obj = obj.handle
    end

    local code = [=[
import sim
import numpy as np

def sysCall_init():
    pass

def sysCall_cleanup():
    pass

def shapeMeshWorld(shape):
    pose = shape.worldPose
    rot = pose.q.torotation()
    trans = np.asarray(pose.t, dtype=float).reshape(3)
    vertices = []
    indices = []
    offset = 0
    for mesh in shape.meshes:
        v = np.asarray(mesh.vertices, dtype=float)
        if v.shape[0] == 3:
            v = v.T
        v = (rot @ v.T).T + trans
        idx = np.asarray(mesh.indices, dtype=np.int64).reshape(-1, 3) + offset
        vertices.append(v)
        indices.append(idx)
        offset += len(v)
    if not vertices:
        raise RuntimeError('shape has no mesh')
    return np.vstack(vertices), np.vstack(indices)

def decompose(req):
    import coacd
    # Keep CoACD silent by default (no [CoACD] info/progress output).
    if hasattr(coacd, 'set_log_level'):
        try:
            coacd.set_log_level('off')
        except Exception:
            pass
    shape = sim.Object(int(req['shape']))
    vertices, indices = shapeMeshWorld(shape)
    options = req.get('options') or {}
    parts = coacd.run_coacd(coacd.Mesh(vertices, indices), **options)
    handles = []
    for part in parts:
        partVertices = np.asarray(part[0], dtype=float)
        partIndices = np.asarray(part[1], dtype=np.int64).reshape(-1, 3)
        newShape = sim.scene.createObject({
            'type': 'shape',
            'showEdges': False,
            'culling': False,
            'shadingAngle': 0.0,
            'mesh': {
                'vertices': sim.Matrix(
                    3, len(partVertices),
                    partVertices.T.ravel(order='C').tolist()),
                'indices': partIndices.ravel(order='C').tolist(),
                'frameOrigin': sim.Pose([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
            },
        })
        if not newShape.convex:
            import simConvex
            oldShape = newShape
            hull = simConvex.hull([oldShape.handle])
            newShape = sim.Object(hull) if isinstance(hull, int) else hull
            sim.scene.removeObjects([oldShape])
        handles.append(newShape.handle)
    return handles

def cb(req):
    try:
        return {'success': True, 'handles': decompose(req)}
    except Exception as e:
        return {'success': False, 'error': str(e)}
]=]

    local toSend = {shape = obj, options = options or {}}

    -- The Python add-on is only used for this one call, so create it, call it,
    -- and remove it again. Keep the calling script from advancing while it
    -- runs, as done by TimeOptimalTrajectory.
    pcall(function() sim.self:setStepping(true) end)

    local script
    local s, r = pcall(function()
        script = sim.app:createObject({
            type = 'script',
            ['script.type'] = 'addon',
            code = code,
            language = 'python',
        })
        script.addOnMenuPath = 'Convex:CoACD'
        script:init()
        return script.callFunction(script, 'cb', toSend)
    end)

    if script then
        pcall(function() script:remove() end)
    end
    pcall(function() sim.self:setStepping(false) end)

    if s ~= true then
        error('Failed calling CoACD via the generated Python add-on: ' .. tostring(r) .. '\nMake sure Python is configured for CoppeliaSim, and that numpy and coacd are installed: ' .. sim.app.defaultPython .. ' -m pip install pyzmq cbor2 numpy coacd.')
    end

    if type(r) ~= 'table' or not r.success then
        local msg = 'coacd failed'
        if type(r) == 'table' then
            msg = msg .. ' with following message: ' .. tostring(r.error)
        else
            msg = msg .. ': ' .. tostring(r)
        end
        error(msg)
    end

    local convexShapes = r.handles or {}

    if isOOP then
        return sim.ObjectArray(convexShapes)
    else
        return convexShapes
    end
end

return simConvex
