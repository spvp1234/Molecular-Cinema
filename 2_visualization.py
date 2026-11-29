# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "numpy",
#     "pymol-open-source-whl",
# ]
# ///

"""
=============================================================================
                    2. VISUALIZATION ARTWORK GENERATOR
=============================================================================
Builds the ethereal generative artwork from the trajectory:
  - Central original structure: Solid, vibrant anchor
  - Static sections: Fading out quickly into high transparency (ghostly mist)
  - Dynamic sections: Luminous colors (Aurora, Cyberpunk), fading much slower
  - High-gloss shaders, metallic glass highlights, and ribbon smoothing
  - Exports interactive PyMOL session (.pse) and high-res rendered image (.png)
=============================================================================
"""

import json
from pathlib import Path

import numpy as np

import core
import settings


def run_visualization():
    output_dir, pdb_clean_dir, pdb_name, chain_tag = core.resolve_output_paths(settings)
    file_prefix = f"{pdb_name}_{chain_tag}"

    ref_pdb = output_dir / "reference_cleaned.pdb"
    traj_pdb = output_dir / "trajectory_aligned.pdb"
    metrics_path = output_dir / "divergence_metrics.json"

    if not traj_pdb.exists() or not metrics_path.exists() or not ref_pdb.exists():
        core.log(f"Error: Simulation files not found in {output_dir}.")
        core.log("Please run '1_simulation.py' first to simulate this protein.")
        return

    core.log("=" * 70)
    core.log("STEP 2: GENERATIVE VISUALIZATION ARTWORK")
    core.log(f"Target: {pdb_name} | Chain: {chain_tag}")
    core.log(f"Output Directory: {output_dir}")
    core.log("=" * 70)

    with open(metrics_path, "r") as f:
        metrics_data = json.load(f)

    frame_rmsds = metrics_data["frame_rmsds"]

    # Re-evaluate static vs mobile residues if user modified threshold in settings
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

    central_cfg = settings.CENTRAL_PROTEIN_SETTINGS
    fade_cfg = settings.SNAPSHOT_FADING_SETTINGS
    static_cfg = fade_cfg["static_sections"]
    mobile_cfg = fade_cfg["mobile_sections"]
    fx_cfg = settings.VISUAL_EFFECTS
    render_cfg = settings.RENDER_SETTINGS

    sc_cfg = getattr(settings, "SIDECHAIN_SETTINGS", {})
    surf_cfg = getattr(settings, "SURFACE_SETTINGS", {})

    # 1. Load Central Protein Anchor
    cmd.load(str(ref_pdb), "central_protein")
    rep = central_cfg.get("representation", "cartoon")

    # Apply representation (surface or cartoon-family)
    if rep == "surface":
        cmd.hide("everything", "central_protein")
        cmd.show("surface", "central_protein")
    else:
        cmd.show(rep, "central_protein")
        cmd.hide("lines", "central_protein")
        cmd.hide("nonbonded", "central_protein")

    # Overlay surface shell on top of cartoon (glass-like effect)
    overlay_surf = surf_cfg.get("overlay_surface", False)
    if overlay_surf and rep != "surface":
        cmd.show("surface", "central_protein")

    central_color_name = "cyan"
    color_mode = central_cfg.get("color_mode", "solid")
    if color_mode == "solid":
        col = central_cfg.get("color", "cyan")
        if isinstance(col, (list, tuple)):
            cmd.set_color("col_central", col)
            cmd.color("col_central", "central_protein")
            central_color_name = "col_central"
        else:
            cmd.color(str(col), "central_protein")
            central_color_name = str(col)
    elif color_mode == "secondary_structure":
        cmd.color("hotpink", "central_protein and ss h")
        cmd.color("yellow", "central_protein and ss s")
        cmd.color("cyan", "central_protein and (ss l or ss '')")
        central_color_name = "cyan"
    elif color_mode == "rainbow":
        cmd.spectrum("count", "rainbow", "central_protein")
        central_color_name = "rainbow"

    # Set transparency (cartoon vs surface use different PyMOL settings)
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
    num_frames = len(raw_objects)

    max_rmsd = max(frame_rmsds) if max(frame_rmsds) > 0 else 1.0
    min_rmsd = min(frame_rmsds)
    group_all_names = []

    for frame_idx, raw_name in enumerate(raw_objects):
        if frame_idx == 0:
            cmd.delete(raw_name)
            continue

        frame_num = frame_idx
        rmsd = frame_rmsds[frame_idx] if frame_idx < len(frame_rmsds) else 0.0

        if fade_cfg.get("divergence_metric") == "rmsd":
            norm_div = (rmsd - min_rmsd) / max(0.001, (max_rmsd - min_rmsd))
        else:
            norm_div = frame_idx / max(1, num_frames - 1)

        norm_div = max(0.0, min(1.0, norm_div))

        # Transparency curves
        stat_min_t = static_cfg["min_transparency"]
        stat_max_t = static_cfg["max_transparency"]
        stat_exp = static_cfg["fade_rate_exponent"]
        alpha_static = max(0.0, min(0.98, stat_min_t + (stat_max_t - stat_min_t) * (norm_div ** stat_exp)))

        mob_min_t = mobile_cfg["min_transparency"]
        mob_max_t = mobile_cfg["max_transparency"]
        mob_exp = mobile_cfg["fade_rate_exponent"]
        alpha_mobile = max(0.0, min(0.95, mob_min_t + (mob_max_t - mob_min_t) * (norm_div ** mob_exp)))

        obj_static = f"snap_{frame_num:03d}_static"
        obj_mobile = f"snap_{frame_num:03d}_mobile"

        has_static = (static_sel != "none")
        has_mobile = (mobile_sel != "none")
        snap_surf = surf_cfg.get("snapshot_surface", False)
        snap_surf_trans = float(surf_cfg.get("snapshot_surface_transparency", 0.85))

        if has_static:
            cmd.create(obj_static, f"{raw_name} and resi {static_sel}")
            cmd.show("cartoon", obj_static)
            cmd.set("cartoon_transparency", alpha_static, obj_static)
            stat_col = static_cfg.get("color", "slate")
            cmd.color(stat_col, obj_static)
            if snap_surf:
                cmd.show("surface", obj_static)
                cmd.set("transparency", snap_surf_trans, obj_static)
            core.apply_sidechain_styling(cmd, obj_static, is_central=False, is_mobile=False, transparency=alpha_static, sc_cfg=sc_cfg, sector_color=stat_col)

        if has_mobile:
            cmd.create(obj_mobile, f"{raw_name} and resi {mobile_sel}")
            cmd.show("cartoon", obj_mobile)
            cmd.set("cartoon_transparency", alpha_mobile, obj_mobile)

            color_val = core.get_luminous_color(
                frame_idx,
                num_frames,
                mobile_cfg.get("color_mode", "aurora"),
                mobile_cfg.get("custom_color", "magenta")
            )
            if color_val.startswith("["):   
                mob_col = f"col_mob_{frame_num:03d}"
                rgb = json.loads(color_val)
                cmd.set_color(mob_col, rgb)
                cmd.color(mob_col, obj_mobile)
            else:
                mob_col = color_val
                cmd.color(mob_col, obj_mobile)

            if snap_surf:
                cmd.show("surface", obj_mobile)
                cmd.set("transparency", snap_surf_trans, obj_mobile)

            core.apply_sidechain_styling(cmd, obj_mobile, is_central=False, is_mobile=True, transparency=alpha_mobile, sc_cfg=sc_cfg, sector_color=mob_col)

        cmd.delete(raw_name)

        sub_objs = []
        if has_static: sub_objs.append(obj_static)
        if has_mobile: sub_objs.append(obj_mobile)
        if sub_objs:
            snap_group = f"snap_{frame_num:03d}"
            cmd.group(snap_group, " ".join(sub_objs))
            group_all_names.append(snap_group)

    if group_all_names:
        cmd.group("md_snapshots", " ".join(group_all_names))

    # 4. Scene shaders & camera framing
    core.configure_pymol_scene(cmd, render_cfg.get("background_color", "black"), fx_cfg)
    cmd.orient("central_protein")
    cmd.zoom("central_protein", buffer=2.5)

    # 5. Export interactive PyMOL session & PNG image
    pse_path = output_dir / f"{file_prefix}_art_evolution.pse"
    cmd.save(str(pse_path))
    core.log(f"Saved interactive PyMOL session: {pse_path}")

    png_path = output_dir / f"{file_prefix}_art_render.png"
    w = render_cfg.get("image_width", 1920)
    h = render_cfg.get("image_height", 1080)
    dpi = render_cfg.get("dpi", 150)
    ray = 1 if fx_cfg.get("ray_trace", False) else 0
    cmd.png(str(png_path), width=w, height=h, dpi=dpi, ray=ray)
    core.log(f"Rendered generative artwork PNG: {png_path} ({w}x{h} @ {dpi} DPI)")

    cmd.quit()
    core.log("=" * 70)
    core.log(f"VISUALIZATION COMPLETE FOR {file_prefix}!")
    core.log("=" * 70)


if __name__ == "__main__":
    run_visualization()
