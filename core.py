"""
=============================================================================
             CORE SHARED ENGINE FOR MOLECULAR DYNAMICS ART
=============================================================================
Contains all reusable logic:
  - Hardware platform detection (OpenCL GPU vs multi-core CPU)
  - PDB web fetch & structure cleaning (no artificial linear rod loops)
  - Kabsch SVD structural superposition & per-residue fluctuation analysis
  - Luminous color palettes (Aurora, Cyberpunk, Neon Fire, Bright Random)
  - PyMOL scene, shader, and lighting setup
=============================================================================
"""

import colorsys
import json
import math
import os
import sys
import time
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np


def log(msg: str):
    """Timestamped console logger."""
    timestamp = time.strftime("%H:%M:%S")
    print(f"[{timestamp}] {msg}", flush=True)


# =============================================================================
# 1. PATH RESOLVER
# =============================================================================
def resolve_output_paths(settings_mod) -> Tuple[Path, Path, str, str]:
    """
    Resolves the hierarchical output directory:
      output/<PDB_ID>/ALL/        (if CHAIN_ID is None or 'ALL')
      output/<PDB_ID>/Chain_<ID>/ (if CHAIN_ID is specified)
    Returns: (output_dir, pdb_clean_dir, pdb_name, chain_tag)
    """
    project_dir = Path(__file__).resolve().parent
    base_out = project_dir / settings_mod.RENDER_SETTINGS.get("base_output_dir", "output")

    pdb_name = str(settings_mod.PDB_ID).strip().upper()
    chain_raw = settings_mod.CHAIN_ID
    chain_tag = "ALL" if not chain_raw or str(chain_raw).strip().upper() == "ALL" else f"Chain_{str(chain_raw).strip().upper()}"

    pdb_clean_dir = base_out / pdb_name
    output_dir = pdb_clean_dir / chain_tag
    output_dir.mkdir(parents=True, exist_ok=True)

    return output_dir, pdb_clean_dir, pdb_name, chain_tag


# =============================================================================
# 2. HARDWARE PLATFORM DETECTOR (GPU & MULTI-CORE ACCELERATION)
# =============================================================================
def get_accelerated_platform(hw_config: dict) -> Tuple[object, str]:
    """
    Detects and initializes the fastest available OpenMM compute platform.
    Prioritizes OpenCL (GPU) -> CUDA (GPU) -> Multi-threaded CPU.
    """
    import openmm as mm

    use_gpu = hw_config.get("use_gpu", True)
    gpu_precision = hw_config.get("gpu_precision", "single")
    custom_threads = hw_config.get("cpu_threads", None)

    candidates = ["OpenCL", "CUDA", "CPU"] if use_gpu else ["CPU"]

    for name in candidates:
        try:
            platform = mm.Platform.getPlatformByName(name)
            if name in ["OpenCL", "CUDA"]:
                platform.setPropertyDefaultValue("Precision", gpu_precision)
                return platform, f"{name} (GPU Acceleration - High Throughput)"
            elif name == "CPU":
                threads = str(custom_threads or os.cpu_count() or 8)
                platform.setPropertyDefaultValue("Threads", threads)
                return platform, f"CPU (Multi-Threaded - {threads} Cores)"
        except Exception:
            continue

    ref = mm.Platform.getPlatformByName("Reference")
    return ref, "Reference (CPU Fallback)"


# =============================================================================
# 3. PDB PREPARATION (TRUE GEOMETRY, NO ARTIFICIAL RODS)
# =============================================================================
def fetch_and_clean_pdb(
    pdb_id_or_path: str,
    chain_id: Optional[str],
    output_dir: Path,
    pdb_clean_dir: Path
) -> Path:
    """
    Fetches PDB from RCSB if needed, strips non-protein heterogens, filters chain,
    adds missing heavy atoms and hydrogens.
    CRITICAL: Clears missing loop residue generation so NO straight artificial rods are created!
    """
    raw_pdb_path = pdb_clean_dir / "raw_structure.pdb"
    fixed_pdb_path = output_dir / "reference_cleaned.pdb"

    if fixed_pdb_path.exists():
        log(f"Found existing cleaned reference structure: {fixed_pdb_path}")
        return fixed_pdb_path

    if os.path.exists(pdb_id_or_path):
        raw_pdb_path = Path(pdb_id_or_path)
    else:
        pdb_id = pdb_id_or_path.strip().upper()
        if not raw_pdb_path.exists():
            url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
            log(f"Fetching PDB {pdb_id} from RCSB web: {url}")
            urllib.request.urlretrieve(url, raw_pdb_path)
        else:
            log(f"Using cached raw PDB: {raw_pdb_path}")

    log("Preparing structure with PDBFixer (purging heterogens, preserving true compact fold)...")
    import pdbfixer
    from openmm import app

    fixer = pdbfixer.PDBFixer(filename=str(raw_pdb_path))
    fixer.removeHeterogens(keepWater=False)

    if chain_id and chain_id.upper() != "ALL":
        target_ch = chain_id.strip().upper()
        log(f"Filtering structure to Chain {target_ch}...")
        all_chains = list(fixer.topology.chains())
        remove_indices = [i for i, c in enumerate(all_chains) if c.id != target_ch]
        if len(remove_indices) < len(all_chains):
            fixer.removeChains(chainIndices=remove_indices)
            log(f"Retained Chain {target_ch} ({fixer.topology.getNumResidues()} residues)")

    # Crucial: Avoid modeling unresolved loops as linear straight rods!
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    with open(fixed_pdb_path, "w") as f:
        app.PDBFile.writeFile(fixer.topology, fixer.positions, f)

    log(f"Clean reference saved to {fixed_pdb_path} ({fixer.topology.getNumAtoms()} atoms, {fixer.topology.getNumResidues()} residues)")
    return fixed_pdb_path


# =============================================================================
# 4. KABSCH SVD SUPERPOSITION & DIVERGENCE ANALYSIS
# =============================================================================
def kabsch_superposition(ref_pts: np.ndarray, mobile_pts: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Finds optimal rotation matrix R and center vectors to align mobile_pts onto ref_pts."""
    ref_center = np.mean(ref_pts, axis=0)
    mobile_center = np.mean(mobile_pts, axis=0)

    p = ref_pts - ref_center
    q = mobile_pts - mobile_center

    covariance = np.dot(q.T, p)
    v, s, wt = np.linalg.svd(covariance)
    d = np.linalg.det(np.dot(v, wt))

    diags = np.array([1.0, 1.0, d])
    rot = np.dot(np.dot(v, np.diag(diags)), wt)
    return rot, ref_center, mobile_center


def align_and_analyze_trajectory(
    snapshots_coords: List[np.ndarray],
    atom_info: List[dict],
    mobility_percentile: float,
    output_dir: Path
) -> Tuple[List[np.ndarray], List[float], List[int], List[int], Dict[int, float], Path]:
    """Superposes snapshots, computes RMSDs and per-residue fluctuations, writes aligned trajectory."""
    log("Aligning snapshots onto reference (C-alpha SVD superposition)...")

    ca_indices = [a["index"] for a in atom_info if a["name"] == "CA"]
    if not ca_indices:
        ca_indices = list(range(min(len(atom_info), 50)))

    ref_coords = snapshots_coords[0]
    ref_ca = ref_coords[ca_indices]

    aligned_snapshots = []
    frame_rmsds = []

    unique_residues = sorted(list(set(a["res_id"] for a in atom_info)))
    res_ca_map = {a["res_id"]: a["index"] for a in atom_info if a["name"] == "CA"}
    res_displacements = {res_id: [] for res_id in unique_residues}

    for frame_idx, coords in enumerate(snapshots_coords):
        if frame_idx == 0:
            aligned_snapshots.append(coords)
            frame_rmsds.append(0.0)
            for res_id in unique_residues:
                res_displacements[res_id].append(0.0)
            continue

        curr_ca = coords[ca_indices]
        rot, ref_c, mob_c = kabsch_superposition(ref_ca, curr_ca)
        aligned_coords = np.dot(coords - mob_c, rot) + ref_c
        aligned_snapshots.append(aligned_coords)

        diff_ca = aligned_coords[ca_indices] - ref_ca
        rmsd = float(np.sqrt(np.mean(np.sum(diff_ca ** 2, axis=1))))
        frame_rmsds.append(rmsd)

        for res_id in unique_residues:
            if res_id in res_ca_map:
                ca_idx = res_ca_map[res_id]
                d = float(np.linalg.norm(aligned_coords[ca_idx] - ref_coords[ca_idx]))
            else:
                d = 0.0
            res_displacements[res_id].append(d)

    res_mean_mobility = {
        res_id: float(np.mean(res_displacements[res_id]))
        for res_id in unique_residues
    }

    mobility_values = list(res_mean_mobility.values())
    threshold_val = float(np.percentile(mobility_values, mobility_percentile))

    mobile_residues = [r for r, m in res_mean_mobility.items() if m >= threshold_val]
    static_residues = [r for r, m in res_mean_mobility.items() if m < threshold_val]

    log(f"Mobility Analysis:")
    log(f"  Total residues: {len(unique_residues)}")
    log(f"  Mobility cutoff ({mobility_percentile}th percentile): {threshold_val:.2f} Å")
    log(f"  Static residues: {len(static_residues)} | Dynamic residues: {len(mobile_residues)}")
    log(f"  RMSD range: {min(frame_rmsds):.2f} Å -> {max(frame_rmsds):.2f} Å")

    traj_pdb_path = output_dir / "trajectory_aligned.pdb"
    with open(traj_pdb_path, "w") as f:
        for model_num, coords in enumerate(aligned_snapshots, start=1):
            f.write(f"MODEL     {model_num:4d}\n")
            for a_idx, atom in enumerate(atom_info):
                x, y, z = coords[a_idx]
                res_name = atom["res_name"][:3].rjust(3)
                atom_name = atom["name"][:4].center(4)
                res_id = atom["res_id"]
                line = (
                    f"ATOM  {a_idx+1:5d} {atom_name} {res_name} A{res_id:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           {atom['name'][0]:>2}\n"
                )
                f.write(line)
            f.write("ENDMDL\n")

    metrics_path = output_dir / "divergence_metrics.json"
    metrics_data = {
        "frame_rmsds": frame_rmsds,
        "max_rmsd": max(frame_rmsds),
        "mean_mobility_per_residue": res_mean_mobility,
        "mobility_threshold_percentile": mobility_percentile,
        "mobility_threshold_angstroms": threshold_val,
        "static_residues": static_residues,
        "mobile_residues": mobile_residues,
    }
    with open(metrics_path, "w") as f:
        json.dump(metrics_data, f, indent=2)

    return aligned_snapshots, frame_rmsds, static_residues, mobile_residues, res_mean_mobility, traj_pdb_path


# =============================================================================
# 5. LUMINOUS COLOR PALETTES
# =============================================================================
def get_luminous_color(index: int, total: int, mode: str, custom_color: str = "magenta") -> str:
    """Generates vibrant, saturated color gradients for dynamic snapshot trails."""
    if mode == "custom_color":
        return custom_color

    t = index / max(1, total - 1)

    if mode == "aurora":
        # Electric Cyan -> Neon Lime -> Radiant Violet
        if t < 0.5:
            frac = t / 0.5
            r, g, b = 0.1 * frac, 1.0, 1.0 - 0.8 * frac
        else:
            frac = (t - 0.5) / 0.5
            r, g, b = 0.1 + 0.7 * frac, 1.0 - 0.9 * frac, 0.2 + 0.8 * frac
        return f"[{r:.3f}, {g:.3f}, {b:.3f}]"

    elif mode == "cyberpunk":
        # Neon Magenta -> Electric Violet -> Laser Cyan
        if t < 0.5:
            frac = t / 0.5
            r, g, b = 1.0 - 0.5 * frac, 0.05 * (1 - frac), 0.7 + 0.3 * frac
        else:
            frac = (t - 0.5) / 0.5
            r, g, b = 0.5 * (1 - frac), 0.9 * frac, 1.0
        return f"[{r:.3f}, {g:.3f}, {b:.3f}]"

    elif mode == "bright_random":
        # Golden ratio spacing for harmonized distinct hues
        golden_ratio = 0.618033988749895
        h = (0.08 + index * golden_ratio) % 1.0
        r, g, b = colorsys.hsv_to_rgb(h, 0.95, 1.0)
        return f"[{r:.3f}, {g:.3f}, {b:.3f}]"

    elif mode == "neon_fire":
        # Yellow -> Orange -> Magenta
        if t < 0.5:
            frac = t / 0.5
            r, g, b = 1.0, 1.0 - 0.65 * frac, 0.0
        else:
            frac = (t - 0.5) / 0.5
            r, g, b = 1.0, 0.35 * (1.0 - frac), 0.8 * frac
        return f"[{r:.3f}, {g:.3f}, {b:.3f}]"

    return "magenta"


# =============================================================================
# 6. PYMOL SHADER & ENVIRONMENT CONFIGURATION
# =============================================================================
def configure_pymol_scene(cmd, bg_color: str, fx_cfg: dict):
    """Applies high-gloss lighting, specular reflections, and ribbon smoothing in PyMOL."""
    cmd.bg_color(bg_color)
    cmd.set("ray_opaque_background", 1)

    spec_val = fx_cfg.get("specular_intensity", 1.1)
    shine_val = fx_cfg.get("shininess", 85)
    direct_val = fx_cfg.get("direct_light", 0.8)
    ambient_val = fx_cfg.get("ambient_light", 0.35)
    smooth_val = fx_cfg.get("ribbon_smoothness", 16)

    cmd.set("specular", spec_val)
    cmd.set("shininess", shine_val)
    cmd.set("direct", direct_val)
    cmd.set("ambient", ambient_val)
    cmd.set("cartoon_sampling", smooth_val)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_flat_sheets", 1)
    cmd.set("cartoon_highlight_color", "white")
    cmd.set("depth_cue", 1)
    cmd.set("ray_shadows", 0)


def format_residue_selection(residues: List[int]) -> str:
    """Formats residue numbers into contiguous ranges for clean PyMOL syntax."""
    if not residues:
        return "none"
    ranges = []
    residues = sorted(residues)
    start = end = residues[0]
    for r in residues[1:]:
        if r == end + 1:
            end = r
        else:
            ranges.append(f"{start}-{end}" if start != end else f"{start}")
            start = end = r
    ranges.append(f"{start}-{end}" if start != end else f"{start}")
    return "+".join(ranges)


# =============================================================================
# 7. SIDECHAIN VISUALIZATION STYLING
# =============================================================================
def apply_sidechain_styling(
    cmd,
    obj_name: str,
    is_central: bool,
    is_mobile: bool,
    transparency: float,
    sc_cfg: dict,
    sector_color: str
):
    """
    Applies sidechain sticks/lines to an object, matching the exact color
    and transparency of that backbone sector/snapshot.
    """
    if not sc_cfg.get("show_sidechains", False):
        return

    target = sc_cfg.get("target", "central_and_mobile")
    should_show = False
    if target == "all":
        should_show = True
    elif target == "central_only" and is_central:
        should_show = True
    elif target == "mobile_only" and is_mobile:
        should_show = True
    elif target == "central_and_mobile" and (is_central or is_mobile):
        should_show = True

    if not should_show:
        return

    rep = sc_cfg.get("representation", "sticks")
    h_filter = "" if sc_cfg.get("show_hydrogens", False) else " and not hydro"
    sel_str = f"{obj_name} and sidechain{h_filter}"

    cmd.show(rep, sel_str)

    if rep == "sticks":
        radius = float(sc_cfg.get("stick_radius", 0.14))
        cmd.set("stick_radius", radius, obj_name)
        explicit_t = sc_cfg.get("transparency", None)
        t_val = float(transparency) if explicit_t is None else float(explicit_t)
        cmd.set("stick_transparency", t_val, obj_name)
    elif rep == "lines":
        cmd.set("line_width", 2.0, obj_name)

    col_mode = sc_cfg.get("color_mode", "match_backbone")
    if col_mode == "match_backbone":
        if not sector_color.startswith("["):
            cmd.color(sector_color, sel_str)
    elif col_mode == "element_colors":
        cmd.util.cnc(sel_str)

