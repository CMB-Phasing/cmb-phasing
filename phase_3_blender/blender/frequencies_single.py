 
#!/usr/bin/env python3
"""
frequencies_single.py — Load one Planck TOI NPY (+ optional patch), build a Blender dot-cloud shell.

Usage:
    blender --background --python frequencies_single.py -- --shell LFI27M
    blender --background --python frequencies_single.py -- --shell HFI100 --n 10000000
    blender --background --python frequencies_single.py -- --shell HFI100 --no-patch
"""
import bpy
import numpy as np
import argparse
import os
import sys

NPY_DIR = os.environ.get("NPY_DIR", "../planck_npy")
BLEND_DIR = os.environ.get("OUT_BLEND", "./raw_frequencies")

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


def load_shell_points(npy_dir, shell, n_samples, use_patch=True, seed=SEED):
    """Memory-map _full.npy (and _patch.npy if present) and uniformly subsample n_samples."""
    full_path = os.path.join(npy_dir, f"TOI_{shell}_full.npy")
    patch_path = os.path.join(npy_dir, f"TOI_{shell}_patch.npy")

    print(f"Loading {full_path}...")
    full = np.load(full_path, mmap_mode="r")
    n_full = len(full)
    rng = np.random.default_rng(seed)

    if use_patch and os.path.exists(patch_path):
        patch = np.load(patch_path, mmap_mode="r")
        n_patch = len(patch)
        n_total = n_full + n_patch
        print(f"  {n_total:,} points total ({n_full:,} full + {n_patch:,} patch)")

        n_target = min(n_samples, n_total)
        idx = rng.choice(n_total, size=n_target, replace=False)

        full_idx = np.sort(idx[idx < n_full])
        patch_idx = np.sort(idx[idx >= n_full] - n_full)

        raw = np.vstack([full[full_idx], patch[patch_idx]])
    else:
        n_total = n_full
        print(f"  {n_total:,} points in file")
        n_target = min(n_samples, n_total)
        idx = np.sort(rng.choice(n_total, size=n_target, replace=False))
        raw = np.array(full[idx])

    print(f"  Subsampled to {len(raw):,}")
    return raw


def main():
    argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
    ap = argparse.ArgumentParser()
    ap.add_argument("--shell", required=True, choices=SHELLS.keys())
    ap.add_argument("--n", type=int, default=10_000_000)
    ap.add_argument("--no-patch", action="store_true", help="Ignore _patch.npy even if present")
    args = ap.parse_args(argv)

    shell = args.shell
    radius = SHELLS[shell]["radius"]

    raw = load_shell_points(
        NPY_DIR,
        shell,
        n_samples=args.n,
        use_patch=not args.no_patch,
        seed=SEED,
    )
    n_target = len(raw)

    coords = (raw[:, :3] * radius).astype(np.float32)
    sig = raw[:, 3].astype(np.float64)
    t_scan = raw[:, 4].astype(np.float32)

    # arcsinh normalization
    med = np.median(sig)
    mad = np.median(np.abs(sig - med)) + 1e-12
    scaled = np.arcsinh((sig - med) / (3.0 * mad))
    lo, hi = np.percentile(scaled, [1, 99])
    sig_norm = np.clip((scaled - lo) / (hi - lo + 1e-12), 0.0, 1.0).astype(np.float32)
    t_norm = (t_scan / (t_scan.max() + 1e-12)).astype(np.float32)

    # Clean up existing object with same name
    old = bpy.data.objects.get(shell)
    if old:
        bpy.data.objects.remove(old, do_unlink=True)
    old_mat = bpy.data.materials.get(shell + "_mat")
    if old_mat:
        bpy.data.materials.remove(old_mat)
    old_ng = bpy.data.node_groups.get(f"{shell}_GN")
    if old_ng:
        bpy.data.node_groups.remove(old_ng)

    # Build vertex-only mesh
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

    # Material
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

    # Geometry Nodes: Mesh -> Points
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

    # Delete default cube
    cube = bpy.data.objects.get("Cube")
    if cube:
        bpy.data.objects.remove(cube, do_unlink=True)

    freq = SHELLS[shell]["freq"]
    solo_path = os.path.join(BLEND_DIR, f"{freq}ghz.blend")
    bpy.ops.wm.save_as_mainfile(filepath=solo_path)
    print(f"  Done: {shell} at r={radius}, {n_target:,} points")


if __name__ == "__main__":
    main()
