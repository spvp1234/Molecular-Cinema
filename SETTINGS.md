# Molecular Cinema — Settings Guide

This document describes all configurable parameters in [`settings.py`](settings.py).

---

## ⚡ Key Upgrades & Features

1. **GPU & Multi-Core Acceleration**:
   * Automatically utilizes **OpenCL GPU** acceleration (delivering a **~33× speedup** over CPU on complex proteins like 6N7H!).
   * Falls back to parallel multi-threading across all **24 CPU cores** if GPU is unavailable.
2. **Backtracking & Checkpoint Recovery**:
   * Automatically saves incremental checkpoints after every snapshot.
   * If a simulation is stopped (Ctrl+C), paused, or crashes, re-running with the same `(PDB_ID, CHAIN_ID)` resumes seamlessly from the exact snapshot where it stopped!
3. **No Artificial Rods / Beams**:
   * Missing loop regions are no longer modeled as straight linear rods extending hundreds of angstroms.
   * The protein remains compact, folded, and properly framed in PyMOL's camera.
4. **Per-Chain and "ALL" Folder Hierarchy**:
   * All outputs are cleanly sorted:
     * `output/<PDB_ID>/ALL/` (when `CHAIN_ID = None` or `"ALL"`)
     * `output/<PDB_ID>/Chain_<CHAIN_ID>/` (e.g., `output/6N7H/Chain_A/`, `output/6N7H/Chain_C/`)

---

## 1. Protein Selection (`PDB_ID` and `CHAIN_ID`)

```python
PDB_ID: str = "6N7H"  # Any 4-letter RCSB code or local .pdb path
CHAIN_ID = None       # None or "ALL" for all chains, or specific chain ("A", "B", "C")
```

| PDB Code | Name | Chains | Residues | Dynamics Notes |
| :--- | :--- | :--- | :--- | :--- |
| **`6N7H`** (ALL) | Ptch1-Shhp complex | A, B, C | 2,153 | Full multi-subunit complex (~34,000 atoms). Runs on GPU! |
| **`6N7H`** (Chain C) | Hedgehog domain | C | 174 | Soluble signaling domain; very fast |
| **`6N7H`** (Chain A) | Ptch1 receptor | A | 991 | 12-transmembrane transporter |
| **`1L2Y`** | Trp-cage | A | 20 | Fast folding, benchmark mini-protein (~5-10s) |
| **`1CRN`** | Crambin | A | 46 | Compact core with dynamic loop regions |

---

## 2. Hardware & Backtracking (`HARDWARE_SETTINGS`)

- **`use_gpu`** (Default: `True`): Uses OpenCL GPU acceleration.
- **`gpu_precision`** (Default: `"single"`): Maximum GPU simulation throughput.
- **`cpu_threads`** (Default: `None`): Auto-detects and uses all logical CPU cores (24 cores).
- **`enable_backtracking`** (Default: `True`): Saves checkpoints after every snapshot. Resumes automatically if interrupted.

---

## 3. Simulation Settings (`SIMULATION_SETTINGS`)

- **`total_steps`** (Default: `30000`): Total simulation steps.
- **`snapshot_interval`** (Default: `1000`): Interval between snapshots (30,000 / 1,000 = **30 snapshots**).
- **`timestep_fs`** (Default: `2.0`): 2 femtoseconds per step.
- **`temperature_k`** (Default: `300.0`): Simulation temperature in Kelvin.
- **`solvent_model`** (Default: `"implicit_obc2"`): Amber99SB-ILDN with OBC2 implicit solvent.

---

## 4. Central Structure Styling (`CENTRAL_PROTEIN_SETTINGS`)

- **`color_mode`**:
  - `"solid"`: Colors the central protein with the color specified in `color`.
  - `"secondary_structure"`: Helices hot-red, sheets yellow, loops electric-cyan.
  - `"rainbow"`: Rainbow gradient from N- to C-terminus.
- **`color`**: PyMOL color name (e.g. `"cyan"`, `"gold"`, `"white"`, `"deepteal"`).
- **`representation`**:
  - `"cartoon"` (Default): Smooth ribbon backbone.
  - `"tube"`: Simple tube backbone.
  - `"ribbon"`: Flat ribbon backbone.
  - `"surface"`: Molecular surface shell (see **Section 8** for surface controls!).
- **`transparency`**: `0.0` (Solid, completely opaque).

---

## 5. Snapshot Fading & Mobility Dynamics (`SNAPSHOT_FADING_SETTINGS`)

### Static Sections (`static_sections`)
- **`min_transparency`** (Default: `0.70`): Initial transparency of static regions.
- **`max_transparency`** (Default: `0.96`): Farthest snapshots fade into near-invisible mist.
- **`color`** (Default: `"slate"`): Subdued background color.

### Dynamic Sections (`mobile_sections`)
- **`mobility_threshold_percentile`** (Default: `70.0`): Top 30% most fluctuating residues.
- **`min_transparency`** (Default: `0.10`): Early snapshots are luminous and solid.
- **`max_transparency`** (Default: `0.50`): Fades much slower than static sections.
- **`color_mode`**:
  - `"aurora"`: Ethereal glowing gradient (electric cyan $\to$ neon lime $\to$ radiant violet).
  - `"cyberpunk"`: Neon magenta $\to$ laser violet $\to$ laser cyan.
  - `"bright_random"`: Maximally spaced neon tones for each snapshot.
  - `"neon_fire"`: Fiery gradient (neon yellow $\to$ orange $\to$ hot magenta).
  - `"custom_color"`: Uniform bright color from `custom_color`.

---

## 6. High-Gloss Shaders (`VISUAL_EFFECTS`)

- **`shiny_gloss`**: `True` (Enables sharp metallic/glass reflections).
- **`specular_intensity`**: `1.1` (Intensity of white light highlights).
- **`shininess`**: `85` (Sharpness of light reflections).
- **`direct_light`**: `0.8` (Frontal illumination).
- **`ambient_light`**: `0.35` (Atmospheric fill light).
- **`ribbon_smoothness`**: `16` (Silky smooth cartoon ribbons).

---

## 7. Sidechain Visualization Settings (`SIDECHAIN_SETTINGS`)

Located directly in Section 2 (Visualization) of `settings.py`:
- **`show_sidechains`** (Default: `True`): Toggles sidechain sticks/lines on or off.
- **`representation`** (Default: `"sticks"`): `"sticks"` or `"lines"`.
- **`stick_radius`** (Default: `0.14`): Stick thickness in Angstroms (0.12 - 0.18 gives a sleek, delicate modern look).
- **`target`**:
  - `"central_and_mobile"` (Recommended): Shows sidechains on the central anchor protein AND dynamic motion trails!
  - `"central_only"`: Shows sidechains only on the solid central reference protein.
  - `"mobile_only"`: Shows sidechains only on the flexible fluctuating loops.
  - `"all"`: Shows sidechains across all sectors and snapshots.
- **`color_mode`**:
  - `"match_backbone"`: Sidechains inherit the exact uniform color of their backbone sector/snapshot!
  - `"element_colors"`: Carbons match backbone, but Nitrogens are blue, Oxygens red, Sulfurs yellow.
- **`transparency`** (Default: `None`): Inherits the exact transparency of that sector/snapshot.

---

## 8. Surface Representation (`SURFACE_SETTINGS`)

Controls the molecular surface shell. Active when `representation = "surface"` **or** when `overlay_surface = True`.

| Setting | Default | Description |
| :--- | :--- | :--- |
| **`overlay_surface`** | `False` | Add surface shell ON TOP of cartoon — glass-like effect! Set `surface_transparency` to ~0.4 for best results. |
| **`surface_transparency`** | `0.0` | Surface transparency for the central anchor. `0.0` = solid, `0.5` = semi-transparent glass. |
| **`surface_quality`** | `1` | Surface mesh detail. `1` = balanced, `2` = finer (slower). |
| **`snapshot_surface`** | `False` | Show surface on snapshot trails too. ⚠️ Very slow for large proteins — keep `False` unless protein is tiny. |
| **`snapshot_surface_transparency`** | `0.85` | Transparency of snapshot surfaces (keep high to preserve ghostly mist look). |

### Recipes

```python
# Pure surface mode — clean shell, no backbone
CENTRAL_PROTEIN_SETTINGS = { "representation": "surface", "transparency": 0.0 }
SURFACE_SETTINGS = { "overlay_surface": False, "surface_transparency": 0.0 }

# Glass effect — cartoon + translucent surface shell layered on top
CENTRAL_PROTEIN_SETTINGS = { "representation": "cartoon", "transparency": 0.0 }
SURFACE_SETTINGS = { "overlay_surface": True, "surface_transparency": 0.4, "surface_quality": 1 }
```

---

## 📁 Output Folder Structure

Outputs are organized automatically by PDB and Chain:

```
output/
└── 6N7H/
    ├── ALL/                       <-- If CHAIN_ID = None or "ALL"
    │   ├── 6N7H_ALL_art_render.png
    │   ├── 6N7H_ALL_art_evolution.pse
    │   ├── reference_cleaned.pdb  (compact, no beams!)
    │   ├── trajectory_aligned.pdb
    │   ├── divergence_metrics.json
    │   ├── checkpoint_coords.npy  (backtracking data)
    │   ├── checkpoint_state.xml
    │   └── checkpoint_meta.json
    └── Chain_A/                   <-- If CHAIN_ID = "A"
        ├── 6N7H_Chain_A_art_render.png
        └── ...
```
