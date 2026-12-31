 
#!/usr/bin/env python3
"""
build_be_modes.py — Build 3D Blender E-mode and B-mode shells from solved
NSIDE=2048 point-cloud .npy files (pure bpy + numpy, no healpy required).

Usage:
    blender --background --python build_be_modes.py -- --freq 30 --mode emode
    blender --background --python build_be_modes.py -- --freq 30 --mode bmode
"""
import bpy
import numpy as np
import argparse
import os
import sys

MODE_DIR = os.environ.get("MODE_NPY", "../planck_npy/modes")
OUT_DIR = os.environ.get("OUT_BLEND", "./be_modes")
POINT_RADIUS = 0.0010  # Crisp dot scale for ~50.3M unblurred NSIDE=2048 sky pixels

FREQ_RADIUS = {
    30: 2.00, 44: 2.25, 70: 2.50,
    100: 2.75, 143: 3.00, 217: 3.25,
    353: 3.50, 545: 3.75, 857: 4.00,
}

MODE_OFFSET = {
    "emode": -0.10,
    "bmode": -0.20,
}


def main():
    argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
    ap = argparse.ArgumentParser()
    ap.add_argument("--freq", type=int, required=True, choices=FREQ_RADIUS.keys())
    ap.add_argument("--mode", required=True, choices=MODE_OFFSET.keys())
    args = ap.parse_args(argv)

    freq = args.freq
    mode = args.mode
    radius = FREQ_RADIUS[freq] + MODE_OFFSET[mode]

    in_path = os.path.join(MODE_DIR, f"TOI_MODE_{freq}ghz_{mode}.npy")
    if not os.path.exists(in_path):
        raise SystemExit(f"Missing solved mode file: {in_path}")

    data = np.load(in_path)
    n_pts = len(data)
    coords = (data[:, :3] * radius).astype(np.float32)
    val_01 = np.clip((data[:, 3] + 1.0) * 0.5, 0.0, 1.0).astype(np.float32)

    name = f"{freq}ghz_{mode}"
    for obj in list(bpy.data.objects):
        bpy.data.objects.remove(obj, do_unlink=True)

    mesh = bpy.data.meshes.new(name)
    mesh.vertices.add(n_pts)
    mesh.vertices.foreach_set("co", coords.ravel())

    attr = mesh.attributes.new("mode_val", type='FLOAT', domain='POINT')
    attr.data.foreach_set("value", val_01)
    mesh.update()

    obj = bpy.data.objects.new(name, mesh)
    bpy.context.collection.objects.link(obj)

    mat = bpy.data.materials.new(name=name + "_mat")
    nodes = mat.node_tree.nodes
    links = mat.node_tree.links
    nodes.clear()

    out_node = nodes.new("ShaderNodeOutputMaterial")
    emit_node = nodes.new("ShaderNodeEmission")
    emit_node.inputs["Strength"].default_value = 1.4

    ramp_node = nodes.new("ShaderNodeValToRGB")
    ramp = ramp_node.color_ramp
    ramp.elements[0].position = 0.0
    ramp.elements[0].color = (0.04, 0.18, 0.75, 1.0)   # Deep blue (-3 sigma)
    mid = ramp.elements.new(0.5)
    mid.color = (0.98, 0.98, 0.98, 1.0)                # Crisp white (0 crossing)
    ramp.elements[1].position = 1.0
    ramp.elements[1].color = (0.80, 0.10, 0.05, 1.0)   # Deep red (+3 sigma)

    attr_node = nodes.new("ShaderNodeAttribute")
    attr_node.attribute_name = "mode_val"

    links.new(attr_node.outputs["Fac"], ramp_node.inputs["Fac"])
    links.new(ramp_node.outputs["Color"], emit_node.inputs["Color"])
    links.new(emit_node.outputs["Emission"], out_node.inputs["Surface"])
    obj.data.materials.append(mat)

    mod = obj.modifiers.new("ToPointCloud", type='NODES')
    ng = bpy.data.node_groups.new(f"{name}_GN", 'GeometryNodeTree')
    mod.node_group = ng
    ng.interface.new_socket(name="Geometry", in_out='INPUT', socket_type='NodeSocketGeometry')
    ng.interface.new_socket(name="Geometry", in_out='OUTPUT', socket_type='NodeSocketGeometry')

    gn_in = ng.nodes.new("NodeGroupInput")
    gn_out = ng.nodes.new("NodeGroupOutput")
    m2p = ng.nodes.new("GeometryNodeMeshToPoints")
    m2p.inputs["Radius"].default_value = POINT_RADIUS
    set_mat = ng.nodes.new("GeometryNodeSetMaterial")
    set_mat.inputs["Material"].default_value = mat

    ng.links.new(gn_in.outputs[0], m2p.inputs["Mesh"])
    ng.links.new(m2p.outputs["Points"], set_mat.inputs["Geometry"])
    ng.links.new(set_mat.outputs["Geometry"], gn_out.inputs[0])

    os.makedirs(OUT_DIR, exist_ok=True)
    out_path = os.path.join(OUT_DIR, f"{name}.blend")
    bpy.ops.wm.save_as_mainfile(filepath=out_path)
    print(f"Saved {out_path} ({n_pts:,} points at r={radius})", flush=True)


if __name__ == "__main__":
    main()
