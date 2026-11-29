"""
=============================================================================
             MOLECULAR DYNAMICS ABSTRACT ART — SETTINGS SUITE
=============================================================================
Split into 3 modular sections:
  1. SIMULATION    (Protein target, GPU/CPU acceleration, steps, backtracking)
  2. VISUALIZATION (Central anchor style, static vs dynamic fading, shiny shaders)
  3. CINEMATIC     (360° procedural animation video, rotation rate, step timing)
=============================================================================
"""

from typing import Optional

# =============================================================================
# SECTION 1: SIMULATION SETTINGS
# =============================================================================
# Target protein: RCSB PDB code (e.g. "6N7H", "1L2Y", "1CRN", "1UBQ") or local file.
PDB_ID: str = "6n7h"

# Chain selection:
#   - None or "ALL": Simulates ALL chains (saved in output/<PDB>/ALL/)
#   - Specific chain e.g. "A", "B", "C": (saved in output/<PDB>/Chain_<ID>/)
CHAIN_ID: Optional[str] = "C"  # None, "ALL", "A", "B", "C"

# Hardware Acceleration & Crash Resumption
HARDWARE_SETTINGS = {
    # OpenCL GPU runs ~33x faster than 24-core CPU!
    "use_gpu": True,
    
    # GPU precision mode: "single" (fastest, high throughput) or "mixed"
    "gpu_precision": "single",
    
    # Fallback CPU threads: None = auto-detects all 24 logical cores
    "cpu_threads": None,
    
    # Backtracking / Crash Recovery:
    # Saves checkpoints after every snapshot. If interrupted (Ctrl+C, crash),
    # resuming with the same PDB_ID and CHAIN_ID picks up right where it stopped!
    "enable_backtracking": True,
}

# Molecular Dynamics Parameters
SIMULATION_SETTINGS = {
    # Total simulation steps (e.g. 30,000 to 100,000 steps)
    "total_steps": 60000,
    
    # Save a snapshot every N steps (1000 steps -> 30 total snapshots)
    "snapshot_interval": 1000,
    
    # Timestep in femtoseconds
    "timestep_fs": 2.0,
    
    # Temperature in Kelvin
    "temperature_k": 300.0,
    
    # Solvent model: "implicit_obc2"
    "solvent_model": "implicit_obc2",
    
    # Energy minimization iterations before MD
    "minimize_iterations": 100,
}


# =============================================================================
# SECTION 2: VISUALIZATION SETTINGS (ETHEREAL STATIC/DYNAMIC HALO ART)
# =============================================================================
CENTRAL_PROTEIN_SETTINGS = {
    # Color mode: "solid", "secondary_structure", "rainbow"
    "color_mode": "solid",
    
    # Color when mode is "solid" (e.g. "cyan", "deepteal", "gold", "white")
    "color": "cyan",
    
    # Representation: "cartoon", "tube", "ribbon", "surface"
    # NOTE: "surface" shows a molecular surface shell — see SURFACE_SETTINGS below!
    "representation": "cartoon",

    # Transparency of central anchor (0.0 = solid, completely opaque)
    "transparency": 0.0,
}

SNAPSHOT_FADING_SETTINGS = {
    # How divergence is measured: "rmsd" or "step_progression"
    "divergence_metric": "rmsd",

    # Static sections (core / low fluctuation) -> fade fast into ghostly mist
    "static_sections": {
        "min_transparency": 0.70,
        "max_transparency": 0.96,
        "fade_rate_exponent": 1.4,
        "color": "slate",
    },

    # Dynamic sections (flexible loops / active sites) -> stay bright & fade slow
    "mobile_sections": {
        "mobility_threshold_percentile": 70.0,  # Top 30% most fluctuating residues
        "min_transparency": 0.10,
        "max_transparency": 0.50,
        "fade_rate_exponent": 0.5,
        # Color modes: "aurora", "cyberpunk", "bright_random", "neon_fire", "custom_color"
        "color_mode": "aurora",
        "custom_color": "magenta",
    },
}

VISUAL_EFFECTS = {
    # High-gloss metallic / glass shine effect on ribbons
    "shiny_gloss": True,
    "specular_intensity": 1.1,
    "shininess": 85,
    "direct_light": 0.8,
    "ambient_light": 0.35,
    "ribbon_smoothness": 16,
    "ray_trace": False,  # True = slow software ray tracing; False = fast OpenGL rendering
}

# Sidechain Visualization Settings
SIDECHAIN_SETTINGS = {
    # Enable sidechains: True / False
    "show_sidechains": False,
    
    # Representation: "sticks" or "lines"
    "representation": "sticks",
    
    # Stick thickness in Angstroms (0.12 - 0.18 gives a sleek, delicate aesthetic)
    "stick_radius": 0.14,
    
    # Where to show sidechains:
    #   - "central_and_mobile": Central protein + dynamic snapshot trails (Recommended!)
    #   - "central_only": Sidechains on the solid central reference structure only
    #   - "mobile_only": Sidechains on the high-mobility dynamic loops only
    #   - "all": Central protein, static sections, AND dynamic sections
    "target": "central_and_mobile",
    
    # Color mode:
    #   - "match_backbone": Sidechains inherit the exact uniform color of their sector/backbone!
    #   - "element_colors": Carbons match backbone, but N=blue, O=red, S=yellow
    "color_mode": "match_backbone",
    
    # Transparency: None = inherits exact transparency of that sector/backbone
    # Or set an explicit float (e.g. 0.20)
    "transparency": None,
    
    # Hide non-polar hydrogen atoms for a clean visual presentation
    "show_hydrogens": False,
}

SURFACE_SETTINGS = {
    # -------------------------------------------------------------------------
    # Surface Representation Settings
    # Only active when CENTRAL_PROTEIN_SETTINGS["representation"] == "surface"
    # or CENTRAL_PROTEIN_SETTINGS["representation"] is set to any value and
    # "overlay_surface" is True (adds surface shell ON TOP of cartoon).
    # -------------------------------------------------------------------------

    # Overlay a surface shell ON TOP of the cartoon backbone (True / False).
    # True  → Glass-like surface + cartoon backbone visible simultaneously (stunning!)
    # False → Pure surface only (no cartoon backbone visible)
    "overlay_surface": False,

    # Surface transparency for the central protein (0.0 = solid, 0.5 = half-transparent).
    # Try 0.3–0.5 for a glass-like effect when overlaying on top of cartoon.
    "surface_transparency": 0.5,

    # Surface quality: "1" (default, balanced) or "2" (finer, slower render)
    "surface_quality": 2,

    # Show surface on snapshot frames too?
    # WARNING: Surfaces on 30+ large-protein snapshots are VERY slow to render.
    # Recommended: False (surface only on central anchor reference structure).
    "snapshot_surface": False,

    # Snapshot surface transparency (0.7–0.9 keeps them ghost-like)
    "snapshot_surface_transparency": 0.85,
}

RENDER_SETTINGS = {
    "background_color": "black",
    "base_output_dir": "output",
    "image_width": 1920,
    "image_height": 1080,
    "dpi": 150,
}


# =============================================================================
# SECTION 3: CINEMATIC SETTINGS (360° PROCEDURAL ROTATION ANIMATION)
# =============================================================================
CINEMATIC_SETTINGS = {
    # Camera rotation speed in degrees per second (e.g. 30.0 -> full 360° in 12s)
    "degrees_per_second": 30.0,

    # Time each MD snapshot step is shown on screen in seconds (e.g. 0.2s)
    # The animation procedurally steps through snapshot 1, 2, 3... while rotating 360°
    "step_time": 0.2,

    # Video framerate (frames per second, 24 or 30 for silky smooth motion)
    "fps": 30,

    # Video resolution (1280x720 is fast & lightweight; 1920x1080 for Full HD)
    "video_width": 1280,
    "video_height": 720,

    # Total rotations: 1.0 = one full 360° turn; can be 2.0 or 0.5
    "total_rotations": 2.0,

    # Ghost trail effect:
    # False: Hides all previous snapshots; only shows central protein + CURRENT step!
    # True: Keeps a very faint ghost trail of previous steps as they pass
    "show_ghost_trail": False,

    # Ghost trail transparency (only if show_ghost_trail is True)
    "ghost_transparency": 0.92,

    # Color mode for the active step in the cinematic:
    # "aurora", "cyberpunk", "bright_random", "neon_fire"
    "color_mode": "aurora",

    # Safety settings to prevent computer overload:
    # Software ray tracing is kept False so rendering is fast OpenGL (~15-20s total)
    "ray_trace_video": False,
}
