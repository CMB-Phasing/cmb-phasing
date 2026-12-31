 
#!/usr/bin/env python3
"""
build_flux.py — Build zero-structure (flux) shell from TOI data.
Samples contiguous temporal scan chunks from clean full telemetry (flag == 0),
computes spatial gradients along scan rings (immune to float32 OBT quantization
and sparse patch gaps), masks slew/boundary jumps, and renders |flux| < threshold
as dark dots at radius + 0.10.

Usage:
    blender --background --python build_flux.py -- --shell LFI27M
    blender --background --python build_flux.py -- --shell HFI100 --n 25000000 --chunk-size 10000
"""
import bpy
import numpy as np
import argparse
import os
import sys

NPY_DIR = os.environ.get("NPY_DIR", "../planck_npy")
OUT_DIR = os.environ.get("OUT_BLEND", "./flux")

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

FLUX_RADIUS_OFFSET = 0.10
POINT_RADIUS = 0.0015
SEED = 42
THRESHOLD_PCT = 10  # |flux| < 10th percentile -> zero structure


def load_contiguous_chunks(npy_dir, shell, n_samples, chunk_size=10_000, seed=SEED):
    """Pull random non-overlapping contiguous chunks from both TOI_{shell}_full.npy and TOI_{shell}_patch.npy."""
    sources = []
    for suffix in ("full", "patch"):
        path = os.path.join(npy_dir, f"TOI_{shell}_{suffix}.npy")
        if os.path.exists(path):
            arr = np.load(path, mmap_mode="r")
            if len(arr) > 0:
                sources.append((suffix, path, arr))

    if not sources:
        raise FileNotFoundError(f"No TOI_{shell}_full.npy or TOI_{shell}_patch.npy found in {npy_dir}")

    total_avail = sum(len(arr) for _, _, arr in sources)
    n_target = min(n_samples, total_avail)
    rng = np.random.default_rng(seed)

    chunk_list = []
    for suffix, path, arr in sources:
        n_arr = len(arr)
        share = max(chunk_size, int(round(n_target * (n_arr / total_avail))))
        n_blocks = n_arr // chunk_size
        if n_blocks == 0:
            usable = (n_arr // 10) * 10
            if usable >= 10:
                c = np.array(arr[:usable]).reshape(1, usable, arr.shape[1])
                print(f"  Loaded {path}: 1 chunk x {usable:,} pts")
            continue

        n_chunks_needed = min(n_blocks, max(1, share // chunk_size))
        chosen_blocks = np.sort(rng.choice(n_blocks, size=n_chunks_needed, replace=False))

        c = np.empty((n_chunks_needed, chunk_size, arr.shape[1]), dtype=arr.dtype)
        for i, b in enumerate(chosen_blocks):
            c[i] = arr[b * chunk_size : (b + 1) * chunk_size]
        chunk_list.append(c)
        print(f"  Sampled {path}: {n_chunks_needed:,} chunks x {chunk_size:,} = {n_chunks_needed * chunk_size:,} pts (from {n_arr:,})")

    chunks = np.concatenate(chunk_list, axis=0)
    print(f"  Total combined: {chunks.shape[0]:,} chunks ({chunks.shape[0] * chunks.shape[1]:,} points)")
    return chunks


def compute_flux_zeros(chunks, threshold_pct=THRESHOLD_PCT):
    """
    Compute scan-direction flux inside each contiguous chunk:
        flux = sig_ac * |dT / dtheta|
    Uses angular step (dtheta) to mask ring slews/gaps so float32 timestamp
    quantization does not drop valid samples.
    """
    pos = chunks[:, :, :3].astype(np.float64)
    sig = chunks[:, :, 3].astype(np.float64)

    # Interior central differences along axis=1 (never crosses chunk boundaries)
    sig_mid = sig[:, 1:-1]
    raw_mid = chunks[:, 1:-1, :]

    dsig = 0.5 * (sig[:, 2:] - sig[:, :-2])
    dpos_fwd = np.linalg.norm(pos[:, 2:, :] - pos[:, 1:-1, :], axis=2)
    dpos_bwd = np.linalg.norm(pos[:, 1:-1, :] - pos[:, :-2, :], axis=2)
    dtheta = 0.5 * np.linalg.norm(pos[:, 2:, :] - pos[:, :-2, :], axis=2)

    valid_steps = dtheta[dtheta > 1e-12]
    if len(valid_steps) == 0:
        raise RuntimeError("No angular motion found in TOI pointing vectors.")

    med_dtheta = np.median(valid_steps)

    # Reject stationary samples or ring-to-ring slews (> 5x normal sample angular step)
    valid_mask = (
        (dtheta > 1e-12) &
        (dpos_fwd < 5.0 * med_dtheta) &
        (dpos_bwd < 5.0 * med_dtheta)
    )

    n_total_mid = sig_mid.size
    n_valid = int(valid_mask.sum())
    print(
        f"  Valid interior scan samples: {n_valid:,} / {n_total_mid:,} "
        f"({100.0 * n_valid / n_total_mid:.1f}%, med_step={np.degrees(med_dtheta)*60:.2f} arcmin)"
    )

    if n_valid < 1000:
        raise RuntimeError("Too few valid contiguous scan samples after slew filtering.")

    raw_valid = raw_mid[valid_mask]
    sig_valid = sig_mid[valid_mask]
    dsig_valid = dsig[valid_mask]
    dtheta_valid = dtheta[valid_mask]

    # DC removal
    sig_ac = sig_valid - np.median(sig_valid)

    # Spatial gradient along scan path: |dT / dtheta|
    grad_scan = np.abs(dsig_valid) / dtheta_valid

    # Polarity flux: T_ac * |grad_scan|
    flux = sig_ac * grad_scan
    abs_flux = np.abs(flux)

    threshold = np.percentile(abs_flux, threshold_pct)
    zero_mask = abs_flux < threshold

    n_zeros = int(zero_mask.sum())
    print(f"  Flux zeros: {n_zeros:,} / {n_valid:,} ({100.0 * n_zeros / n_valid:.1f}%)")
    print(f"  Threshold (p{threshold_pct}): {threshold:.6e}")

    flux_norm = (abs_flux[zero_mask] / (threshold + 1e-18)).astype(np.float32)
    return raw_valid[zero_mask], flux_norm


def main():
    argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
    ap = argparse.ArgumentParser()
    ap.add_argument("--shell", required=True, choices=SHELLS.keys())
    ap.add_argument("--n", type=int, default=25_000_000)
    ap.add_argument("--chunk-size", type=int, default=10_000)
    ap.add_argument("--pct", type=float, default=THRESHOLD_PCT)
    args = ap.parse_args(argv)

    shell = args.shell
    radius = SHELLS[shell]["radius"] + FLUX_RADIUS_OFFSET
    freq = SHELLS[shell]["freq"]

    chunks = load_contiguous_chunks(NPY_DIR, shell, args.n, chunk_size=args.chunk_size)
    zero_pts, flux_norm = compute_flux_zeros(chunks, threshold_pct=args.pct)
    n_target = len(zero_pts)

    if n_target < 100:
        print("  ERROR: too few zero-structure points. Aborting.")
        return

    coords = (zero_pts[:, :3] * radius).astype(np.float32)
    t_scan = zero_pts[:, 4].astype(np.float32)
    t_norm = ((t_scan - t_scan.min()) / (t_scan.max() - t_scan.min() + 1e-12)).astype(np.float32)

    # Clean up existing object
    name = f"{shell}_flux"
    old = bpy.data.objects.get(name)
    if old:
        bpy.data.objects.remove(old, do_unlink=True)
    old_mat = bpy.data.materials.get(name + "_mat")
    if old_mat:
        bpy.data.materials.remove(old_mat)
    old_ng = bpy.data.node_groups.get(f"{name}_GN")
    if old_ng:
        bpy.data.node_groups.remove(old_ng)

    # Build vertex-only mesh
    mesh = bpy.data.meshes.new(name)
    mesh.vertices.add(n_target)
    mesh.vertices.foreach_set("co", coords.ravel())

    attr_flux = mesh.attributes.new("flux_norm", type='FLOAT', domain='POINT')
    attr_flux.data.foreach_set("value", flux_norm)
    attr_time = mesh.attributes.new("scan_time", type='FLOAT', domain='POINT')
    attr_time.data.foreach_set("value", t_norm)
    mesh.update()

    obj = bpy.data.objects.new(name, mesh)
    bpy.context.collection.objects.link(obj)

    # Material: dark emission (reads as "black net" over colored shell)
    mat = bpy.data.materials.new(name=name + "_mat")
    mat.use_nodes = True
    nodes = mat.node_tree.nodes
    links = mat.node_tree.links
    nodes.clear()

    out_node = nodes.new("ShaderNodeOutputMaterial")
    emit_node = nodes.new("ShaderNodeEmission")
    emit_node.inputs["Strength"].default_value = 1.0
    emit_node.inputs["Color"].default_value = (0.02, 0.02, 0.02, 1.0)

    links.new(emit_node.outputs["Emission"], out_node.inputs["Surface"])
    obj.data.materials.append(mat)

    # Geometry Nodes: Mesh -> Points
    mod = obj.modifiers.new("ToPointCloud", type='NODES')
    ng = bpy.data.node_groups.new(f"{name}_GN", 'GeometryNodeTree')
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

    # Save
    os.makedirs(OUT_DIR, exist_ok=True)
    out_path = os.path.join(OUT_DIR, f"{freq}ghz_flux.blend")
    bpy.ops.wm.save_as_mainfile(filepath=out_path)
    print(f"  Done: {name} at r={radius}, {n_target:,} points")
    print(f"  Saved: {out_path}")


if __name__ == "__main__":
    main()
