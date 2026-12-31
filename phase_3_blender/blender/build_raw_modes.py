 
#!/usr/bin/env python3
"""
build_raw_modes.py — Pure raw-TOI horn-difference & PSI-modulated Blender shell builder.
Zero HEALPix binning, zero map2alm, zero smoothing. Every vertex is an actual
spacecraft scan sample [x, y, z] from TOI_{band}_{det}_pol.npy.

Usage:
    blender --background --python build_raw_modes.py -- --freq 143
    blender --background --python build_raw_modes.py -- --freq 30
"""
import bpy
import numpy as np
import argparse
import os
import sys

POL_DIR = os.environ.get("NPY_DIR", "../planck_npy/pol")
OUT_DIR = os.environ.get("OUT_BLEND", "./raw_modes")
TARGET_PTS = 25_000_000   # 1:1 match with your 25M-point raw TOI shells
POINT_RADIUS = 0.0012

FREQ_RADIUS = {
    30: 2.00, 44: 2.25, 70: 2.50,
    100: 2.75, 143: 3.00, 217: 3.25,
    353: 3.50, 545: 3.75, 857: 4.00,
}

# Orthogonal/angled raw horn pairs (plus 545 & 857 hardware null controls)
BAND_PAIRS = {
    30:  ("LFI27M", "LFI28M"),   # 45-deg rotated LFI horns
    44:  ("LFI24M", "LFI25M"),   # 45-deg rotated LFI horns
    70:  ("LFI18M", "LFI19M"),   # 45-deg rotated LFI horns
    100: ("100-1a", "100-1b"),   # 90-deg orthogonal PSB pair (same horn)
    143: ("143-1a", "143-1b"),   # 90-deg orthogonal PSB pair (same horn)
    217: ("217-5a", "217-5b"),   # 90-deg orthogonal PSB pair (same horn)
    353: ("353-3a", "353-3b"),   # 90-deg orthogonal PSB pair (same horn)
    545: ("545-1",  "545-2"),    # Unpolarized spider-web null control
    857: ("857-1",  "857-2"),    # Unpolarized spider-web null control
}

def load_strided_det(band, det, target_pts):
    """Load raw TOI [x, y, z, sig, obt, psi] across main + patch files at clean stride."""
    arrays = []
    total_len = 0
    for suffix in ("_pol.npy", "_pol_patch.npy"):
        p = os.path.join(POL_DIR, f"TOI_{band:03d}_{det}{suffix}")
        if os.path.exists(p):
            a = np.load(p, mmap_mode="r")
            arrays.append(a)
            total_len += len(a)
    if not arrays:
        raise SystemExit(f"Missing raw pol .npy files for {band:03d} GHz [{det}] in {POL_DIR}")

    stride = max(1, total_len // target_pts)
    out = np.vstack([a[::stride] for a in arrays])
    # Sort by OBT timestamp so binary search alignment is exact
    order = np.argsort(out[:, 4])
    return out[order]

def build_blender_shell(name, coords, val_01, out_path):
    n_pts = len(coords)
    for obj in list(bpy.data.objects):
        bpy.data.objects.remove(obj, do_unlink=True)

    mesh = bpy.data.meshes.new(name)
    mesh.vertices.add(n_pts)
    mesh.vertices.foreach_set("co", coords.ravel())

    attr = mesh.attributes.new("pol_val", type='FLOAT', domain='POINT')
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
    attr_node.attribute_name = "pol_val"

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
    bpy.ops.wm.save_as_mainfile(filepath=out_path)
    print(f"Saved {out_path} ({n_pts:,} raw TOI points)", flush=True)

def main():
    argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
    ap = argparse.ArgumentParser()
    ap.add_argument("--freq", type=int, required=True, choices=FREQ_RADIUS.keys())
    args = ap.parse_args(argv)

    band = args.freq
    det1, det2 = BAND_PAIRS[band]
    print(f"Loading raw TOI pair for {band:03d} GHz: {det1} vs {det2}...", flush=True)

    d1 = load_strided_det(band, det1, TARGET_PTS)
    d2 = load_strided_det(band, det2, TARGET_PTS)

    # Match each det1 raw sample to nearest OBT sample in det2 (within 0.05s)
    idx = np.searchsorted(d2[:, 4], d1[:, 4])
    idx = np.clip(idx, 0, len(d2) - 1)
    dt = np.abs(d1[:, 4] - d2[idx, 4])
    matched = dt < 0.05

    xyz = d1[matched, :3].astype(np.float32)
    sig1 = d1[matched, 3].astype(np.float64)
    sig2 = d2[idx[matched], 3].astype(np.float64)
    psi1 = d1[matched, 5].astype(np.float64)

    # Remove per-detector DC offset before subtracting so horn gain offset doesn't dominate
    sig1 -= np.median(sig1)
    sig2 -= np.median(sig2)

    # 1. Pure raw horn difference (sig1 - sig2)
    raw_diff = sig1 - sig2
    d_med = np.median(raw_diff)
    d_mad = np.median(np.abs(raw_diff - d_med)) * 1.4826 + 1e-18
    diff_01 = np.clip(((raw_diff - d_med) / (3.0 * d_mad) + 1.0) * 0.5, 0.0, 1.0).astype(np.float32)

    # 2. PSI-modulated cross component: (sig1 - sig2) * sin(2 * psi)
    raw_sin = raw_diff * np.sin(2.0 * psi1)
    s_med = np.median(raw_sin)
    s_mad = np.median(np.abs(raw_sin - s_med)) * 1.4826 + 1e-18
    sin_01 = np.clip(((raw_sin - s_med) / (3.0 * s_mad) + 1.0) * 0.5, 0.0, 1.0).astype(np.float32)

    print(f"  Matched {len(xyz):,} raw simultaneous samples | diff MAD={d_mad:.4e}", flush=True)

    r_base = FREQ_RADIUS[band]
    build_blender_shell(f"{band}ghz_poldiff", xyz * (r_base - 0.10), diff_01,
                        os.path.join(OUT_DIR, f"{band}ghz_poldiff.blend"))
    build_blender_shell(f"{band}ghz_polcurl", xyz * (r_base - 0.20), sin_01,
                        os.path.join(OUT_DIR, f"{band}ghz_polcurl.blend"))

if __name__ == "__main__":
    main()
