local codeEditorInfos = [[
handle[] convexShapes = simConvex.hacd(handle shape, map params = nil)
handle[] convexShapes = simConvex.vhacd(handle shape, map params = nil)
handle[] convexShapes = simConvex.coacd(handle shape, map params = nil)
handle convexShape = simConvex.hull(handle[] objects, float growth = 0.0)
float[] vertices, int[] indices = simConvex.qhull(float[] points, float growth = 0.0)
]]

registerCodeEditorInfos("simConvex", codeEditorInfos)
