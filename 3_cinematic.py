# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "imageio",
#     "imageio-ffmpeg",
#     "numpy",
#     "pymol-open-source-whl",
# ]
# ///

"""
=============================================================================
                    3. CINEMATIC 360° VIDEO GENERATOR
=============================================================================
Creates a high-definition 360° procedural animation video:
  - Smooth camera rotation around the Y-axis (dictated by 'degrees_per_second')
  - Procedural snapshot advancement (dictated by 'step_time' in seconds)
  - Keeps central anchor protein visible while revealing active MD step
  - Hides all other steps (or leaves faint ghost trail if configured)
  - Lightweight and fast: Streams H.264 video without overloading RAM or CPU
=============================================================================
"""

import json
import os
import sys
import time
from pathlib import Path

import imageio.v2 as imageio
import numpy as np

import core
import settings


def run_cinematic():
    output_dir, pdb_clean_dir, pdb_name, chain_tag = core.resolve_output_paths(settings)
    file_prefix = f"{pdb_name}_{chain_tag}"

    ref_pdb = output_dir / "reference_cleaned.pdb"
    traj_pdb = output_dir / "trajectory_aligned.pdb"
    metrics_path = output_dir / "divergence_metrics.json"

    if not traj_pdb.exists() or not metrics_path.exists() or not ref_pdb.exists():
        core.log(f"Error: Simulation files not found in {output_dir}.")
        core.log("Please run '1_simulation.py' first to simulate this protein.")
        return

    cine_cfg = settings.CINEMATIC_SETTINGS
    deg_per_sec = float(cine_cfg.get("degrees_per_second", 30.0))
    step_time = float(cine_cfg.get("step_time", 0.2))
    fps = int(cine_cfg.get("fps", 30))
    w = int(cine_cfg.get("video_width", 1280))
    h = int(cine_cfg.get("video_height", 720))
    total_rotations = float(cine_cfg.get("total_rotations", 1.0))
    show_ghost = bool(cine_cfg.get("show_ghost_trail", False))
    ghost_trans = float(cine_cfg.get("ghost_transparency", 0.92))
    color_mode = cine_cfg.get("color_mode", "aurora")

    # Load metrics
    with open(metrics_path, "r") as f:
        metrics_data = json.load(f)

    frame_rmsds = metrics_data["frame_rmsds"]
    num_md_steps = len(frame_rmsds) - 1  # Frame 0 is reference

    # Calculate duration and frame counts
    rot_duration = (total_rotations * 360.0) / max(0.1, deg_per_sec)
    step_duration = max(1, num_md_steps) * step_time
    total_duration = max(rot_duration, step_duration)
    total_frames = int(total_duration * fps)
    deg_per_frame = (deg_per_sec / fps)

    video_path = output_dir / f"{file_prefix}_360_cinematic.mp4"

    core.log("=" * 70)
    core.log("STEP 3: CINEMATIC 360° PROCEDURAL VIDEO GENERATOR")
    core.log(f"Target Protein: {pdb_name} | Chain: {chain_tag}")
    core.log(f"Rotation Rate: {deg_per_sec:.1f}°/sec (360° in {360.0/deg_per_sec:.1f}s)")
    core.log(f"Step Display Time: {step_time:.2f}s per MD snapshot ({num_md_steps} total snapshots)")
    core.log(f"Video Specs: {w}x{h} @ {fps} FPS | Total Duration: {total_duration:.1f}s ({total_frames} frames)")
    core.log(f"Ghost Trails: {'ENABLED' if show_ghost else 'DISABLED (Pure Step Isolation)'}")
    core.log(f"Output Video File: {video_path}")
    core.log("=" * 70)

    # Re-evaluate static vs mobile residues
    mobility_perc = settings.SNAPSHOT_FADING_SETTINGS["mobile_sections"]["mobility_threshold_percentile"]
    res_mobility = metrics_data.get("mean_mobility_per_residue", {})
    if res_mobility:
        vals = list(res_mobility.values())
        threshold_val = float(np.percentile(vals, mobility_perc))
        mobile_residues = [int(r) for r, m in res_mobility.items() if m >= threshold_val]
        static_residues = [int(r) for r, m in res_mobility.items() if m < threshold_val]
    else:
        static_residues = metrics_data["static_residues"]
        mobile_residues = metrics_data["mobile_residues"]

    # Initialize PyMOL
    import pymol
    pymol.pymol_argv = ["pymol", "-cq"]
    pymol.finish_launching()
    from pymol import cmd

    cmd.reinitialize()

    # 1. Load Central Protein Anchor
    cmd.load(str(ref_pdb), "central_protein")

    sc_cfg = getattr(settings, "SIDECHAIN_SETTINGS", {})
    surf_cfg = getattr(settings, "SURFACE_SETTINGS", {})
    central_cfg = settings.CENTRAL_PROTEIN_SETTINGS
    rep = central_cfg.get("representation", "cartoon")

    # Apply representation
    if rep == "surface":
        cmd.hide("everything", "central_protein")
        cmd.show("surface", "central_protein")
    else:
        cmd.show(rep, "central_protein")
        cmd.hide("lines", "central_protein")
        cmd.hide("nonbonded", "central_protein")

    overlay_surf = surf_cfg.get("overlay_surface", False)
    if overlay_surf and rep != "surface":
        cmd.show("surface", "central_protein")

    central_col = central_cfg.get("color", "cyan")
    central_color_name = "cyan"
    if isinstance(central_col, (list, tuple)):
        cmd.set_color("col_central", central_col)
        cmd.color("col_central", "central_protein")
        central_color_name = "col_central"
    else:
        cmd.color(str(central_col), "central_protein")
        central_color_name = str(central_col)

    central_trans = float(central_cfg.get("transparency", 0.0))
    surf_trans = float(surf_cfg.get("surface_transparency", 0.0))
    surf_quality = int(surf_cfg.get("surface_quality", 1))

    if rep == "surface":
        cmd.set("transparency", surf_trans, "central_protein")
        cmd.set("surface_quality", surf_quality)
    else:
        cmd.set("cartoon_transparency", central_trans, "central_protein")
        if overlay_surf:
            cmd.set("transparency", surf_trans, "central_protein")
            cmd.set("surface_quality", surf_quality)

    core.apply_sidechain_styling(cmd, "central_protein", is_central=True, is_mobile=False, transparency=central_trans, sc_cfg=sc_cfg, sector_color=central_color_name)

    # 2. Residue selections
    static_sel = core.format_residue_selection(static_residues)
    mobile_sel = core.format_residue_selection(mobile_residues)

    # 3. Load Trajectory and Split States
    cmd.load(str(traj_pdb), "traj_source")
    cmd.split_states("traj_source", prefix="raw_frame_")
    cmd.delete("traj_source")

    raw_objects = [obj for obj in cmd.get_names("objects") if obj.startswith("raw_frame_")]
    snapshot_names = []

    for frame_idx, raw_name in enumerate(raw_objects):
        if frame_idx == 0:
            cmd.delete(raw_name)
            continue

        frame_num = frame_idx
        snap_group = f"snap_{frame_num:03d}"
        obj_static = f"snap_{frame_num:03d}_static"
        obj_mobile = f"snap_{frame_num:03d}_mobile"
        sub_objs = []

        if static_sel != "none":
            cmd.create(obj_static, f"{raw_name} and resi {static_sel}")
            cmd.show("cartoon", obj_static)
            cmd.set("cartoon_transparency", 0.65, obj_static)
            cmd.color("slate", obj_static)
            core.apply_sidechain_styling(cmd, obj_static, is_central=False, is_mobile=False, transparency=0.65, sc_cfg=sc_cfg, sector_color="slate")
            sub_objs.append(obj_static)

        if mobile_sel != "none":
            cmd.create(obj_mobile, f"{raw_name} and resi {mobile_sel}")
            cmd.show("cartoon", obj_mobile)
            cmd.set("cartoon_transparency", 0.15, obj_mobile)

            col_val = core.get_luminous_color(frame_idx, len(raw_objects), color_mode)
            if col_val.startswith("["):
                cname = f"col_cine_{frame_num:03d}"
                cmd.set_color(cname, json.loads(col_val))
                cmd.color(cname, obj_mobile)
                mob_col = cname
            else:
                cmd.color(col_val, obj_mobile)
                mob_col = col_val

            core.apply_sidechain_styling(cmd, obj_mobile, is_central=False, is_mobile=True, transparency=0.15, sc_cfg=sc_cfg, sector_color=mob_col)
            sub_objs.append(obj_mobile)

        cmd.delete(raw_name)

        if sub_objs:
            cmd.group(snap_group, " ".join(sub_objs))
            # Initially hide all snapshots
            cmd.disable(snap_group)
            snapshot_names.append(snap_group)

    # 4. Configure Shaders & Camera View
    core.configure_pymol_scene(cmd, settings.RENDER_SETTINGS.get("background_color", "black"), settings.VISUAL_EFFECTS)
    cmd.orient("central_protein")
    cmd.zoom("central_protein", buffer=2.5)

    # Temporary frame buffer for video streaming
    temp_frame_path = output_dir / f"temp_frame_{os.getpid()}.png"

    # 5. Initialize Video Stream Writer (Safe, H.264 MP4 Stream)
    core.log("Starting video frame rendering stream...")
    writer = imageio.get_writer(
        str(video_path),
        fps=fps,
        codec="libx264",
        quality=8,
        macro_block_size=16
    )

    prev_active_idx = -1
    render_t0 = time.time()

    try:
        for f_idx in range(total_frames):
            sim_time = f_idx / fps
            active_step_idx = min(len(snapshot_names), int(sim_time / step_time) + 1)

            # Update snapshot visibility if active step changed
            if active_step_idx != prev_active_idx:
                for s_idx, s_name in enumerate(snapshot_names, start=1):
                    if s_idx == active_step_idx:
                        cmd.enable(s_name)
                        # Active step: crisp visibility
                        if static_sel != "none":
                            cmd.set("cartoon_transparency", 0.65, f"{s_name}_static")
                        if mobile_sel != "none":
                            cmd.set("cartoon_transparency", 0.15, f"{s_name}_mobile")
                    elif s_idx < active_step_idx and show_ghost:
                        cmd.enable(s_name)
                        # Ghost trail of previous steps
                        cmd.set("cartoon_transparency", ghost_trans, s_name)
                    else:
                        cmd.disable(s_name)
                prev_active_idx = active_step_idx

            # Incremental 360 rotation around Y-axis
            cmd.turn("y", deg_per_frame)

            # Capture frame via fast OpenGL software renderer
            cmd.png(str(temp_frame_path), width=w, height=h, ray=0)
            img = imageio.imread(str(temp_frame_path))
            writer.append_data(img)

            # Progress logging every 10%
            if f_idx % max(1, total_frames // 10) == 0 or f_idx == total_frames - 1:
                pct = ((f_idx + 1) / total_frames) * 100
                elapsed = time.time() - render_t0
                fps_render = (f_idx + 1) / max(0.001, elapsed)
                rem_sec = (total_frames - (f_idx + 1)) / max(0.001, fps_render)
                core.log(f"  Frame {f_idx + 1}/{total_frames} ({pct:.0f}%) | {fps_render:.1f} fps | Est. remaining: {rem_sec:.1f}s")

    finally:
        writer.close()
        if temp_frame_path.exists():
            temp_frame_path.unlink()
        cmd.quit()

    file_size_mb = video_path.stat().st_size / (1024 * 1024)
    core.log("=" * 70)
    core.log("CINEMATIC 360° VIDEO COMPLETE!")
    core.log(f"  Output Video: {video_path} ({file_size_mb:.2f} MB)")
    core.log(f"  Render Time: {time.time() - render_t0:.1f} seconds")
    core.log("=" * 70)


if __name__ == "__main__":
    run_cinematic()
