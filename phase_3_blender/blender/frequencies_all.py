 
#!/usr/bin/env python3
"""
frequencies_all.py — Build all 9 patched shells (25M @ 0.0015 radius) + CS_Axis in one session.
"""
import bpy
import numpy as np
import os
import math

NPY_DIR = os.environ.get("NPY_DIR", "../planck_npy")
BLEND_DIR = os.environ.get("BLEND_DIR", "./raw_frequencies")

SHELLS = {
    "LFI27M":  {"freq": 30,  "radius": 2.00},
    "LFI24M":  {"freq": 44,  "radius": 2.25},
    "LFI18M":  {"freq": 70,  "radius": 2.50},
    "HFI100":  {"freq": 100, "radius": 2.75},
    "HFI143":  {"freq": 143, "radius": 3.00},
    "HFI217":  {"freq": 217, "radius": 3.25},
    "HFI353":  {"freq": 353, "radius": 3.50},
    "HFI545":  {"freq": 545, "radius": 3.75},
    "HFI857":  {"freq": 857, "radius": 4.00},
}
POINT_RADIUS = 0.0015
SEED = 42
N = 25_000_000

# Clean default scene
bpy.ops.object.select_all(action='SELECT')
bpy.ops.object.delete()

for shell, info in SHELLS.items():
    radius = info["radius"]
    full_path = os.path.join(NPY_DIR, f"TOI_{shell}_full.npy")
    patch_path = os.path.join(NPY_DIR, f"TOI_{shell}_patch.npy")

    print(f"Loading {shell}...")
    full = np.load(full_path, mmap_mode="r")
    n_full = len(full)
    rng = np.random.default_rng(SEED)

    if os.path.exists(patch_path):
        patch = np.load(patch_path, mmap_mode="r")
        n_patch = len(patch)
        n_total = n_full + n_patch
        n_target = min(N, n_total)
        idx = rng.choice(n_total, size=n_target, replace=False)
        full_idx = np.sort(idx[idx < n_full])
        patch_idx = np.sort(idx[idx >= n_full] - n_full)
        raw = np.vstack([full[full_idx], patch[patch_idx]])
        print(f"  Merged {n_full:,} full + {n_patch:,} patch -> {n_target:,}")
    else:
        n_target = min(N, n_full)
        idx = np.sort(rng.choice(n_full, size=n_target, replace=False))
        raw = np.array(full[idx])
        print(f"  Loaded {n_full:,} -> {n_target:,}")

    coords = (raw[:, :3] * radius).astype(np.float32)
    sig = raw[:, 3].astype(np.float64)
    t_scan = raw[:, 4].astype(np.float32)

    med = np.median(sig)
    mad = np.median(np.abs(sig - med)) + 1e-12
    scaled = np.arcsinh((sig - med) / (3.0 * mad))
    lo, hi = np.percentile(scaled, [1, 99])
    sig_norm = np.clip((scaled - lo) / (hi - lo + 1e-12), 0.0, 1.0).astype(np.float32)
    t_norm = (t_scan / (t_scan.max() + 1e-12)).astype(np.float32)

    mesh = bpy.data.meshes.new(shell)
    mesh.vertices.add(n_target)
    mesh.vertices.foreach_set("co", coords.ravel())

    attr_sig = mesh.attributes.new("sig_norm", type='FLOAT', domain='POINT')
    attr_sig.data.foreach_set("value", sig_norm)
    attr_time = mesh.attributes.new("scan_time", type='FLOAT', domain='POINT')
    attr_time.data.foreach_set("value", t_norm)
    mesh.update()

    obj = bpy.data.objects.new(shell, mesh)
    bpy.context.collection.objects.link(obj)

    mat = bpy.data.materials.new(name=shell + "_mat")
    if not mat.use_nodes:
        mat.use_nodes = True
    nodes = mat.node_tree.nodes
    links = mat.node_tree.links
    nodes.clear()
    out_node = nodes.new("ShaderNodeOutputMaterial")
    emit_node = nodes.new("ShaderNodeEmission")
    emit_node.inputs["Strength"].default_value = 1.5
    ramp_node = nodes.new("ShaderNodeValToRGB")
    ramp = ramp_node.color_ramp
    ramp.elements[0].position = 0.0
    ramp.elements[0].color = (0.02, 0.12, 0.65, 1.0)
    mid = ramp.elements.new(0.5)
    mid.color = (0.95, 0.95, 0.92, 1.0)
    ramp.elements[1].position = 1.0
    ramp.elements[1].color = (0.85, 0.18, 0.02, 1.0)
    attr_node = nodes.new("ShaderNodeAttribute")
    attr_node.attribute_name = "sig_norm"
    links.new(attr_node.outputs["Fac"], ramp_node.inputs["Fac"])
    links.new(ramp_node.outputs["Color"], emit_node.inputs["Color"])
    links.new(emit_node.outputs["Emission"], out_node.inputs["Surface"])
    obj.data.materials.append(mat)

    mod = obj.modifiers.new("ToPointCloud", type='NODES')
    ng = bpy.data.node_groups.new(f"{shell}_GN", 'GeometryNodeTree')
    mod.node_group = ng
    if hasattr(ng, "interface"):
        ng.interface.new_socket(name="Geometry", in_out='INPUT', socket_type='NodeSocketGeometry')
        ng.interface.new_socket(name="Geometry", in_out='OUTPUT', socket_type='NodeSocketGeometry')
    else:
        ng.inputs.new('NodeSocketGeometry', "Geometry")
        ng.outputs.new('NodeSocketGeometry', "Geometry")
    gn_in = ng.nodes.new("NodeGroupInput")
    gn_out = ng.nodes.new("NodeGroupOutput")
    m2p = ng.nodes.new("GeometryNodeMeshToPoints")
    m2p.inputs["Radius"].default_value = POINT_RADIUS
    set_mat = ng.nodes.new("GeometryNodeSetMaterial")
    set_mat.inputs["Material"].default_value = mat
    ng.links.new(gn_in.outputs[0], m2p.inputs["Mesh"])
    ng.links.new(m2p.outputs["Points"], set_mat.inputs["Geometry"])
    ng.links.new(set_mat.outputs["Geometry"], gn_out.inputs[0])

    print(f"  Done: {shell} at r={radius}")

# CS marker (Empty objects — safe in Blender 5.3+ viewport draw cache)
l, b = math.radians(207.5), math.radians(-57.6)
cs_dir = (math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b))

for name, r in [("CS_Origin", 0.0), ("CS_Tip", 4.25)]:
    old = bpy.data.objects.get(name)
    if old:
        bpy.data.objects.remove(old, do_unlink=True)
    empty = bpy.data.objects.new(name, None)
    empty.location = tuple(c * r for c in cs_dir)
    empty.empty_display_type = 'PLAIN_AXES'
    empty.empty_display_size = 0.20
    bpy.context.collection.objects.link(empty)

bpy.ops.wm.save_as_mainfile(filepath=os.path.join(BLEND_DIR, "cmb_layered.blend"))
print(f"\n=== All 9 shells + CS markers saved to {BLEND_DIR} ===")
