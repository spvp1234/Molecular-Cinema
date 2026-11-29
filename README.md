# Molecular Cinema — MD-to-Art & Cinematic Studio

Turn molecular dynamics simulations into abstract generative art and procedural 360-degree cinematic animations.

> Private local import. This project is not published or linked from any public profile.

---

## 📁 Modular Architecture (Zero Duplicated Code)

```
Molecular-Cinema/
├── core.py               # Shared engine: hardware detection, PDB cleaning, Kabsch alignment, colors, shaders
├── settings.py           # Single config split into 3 sections: Simulation, Visualization, Cinematic
│
├── 1_simulation.py       # SECTION 1: OpenMM GPU/CPU simulation with backtracking checkpoints
├── 2_visualization.py    # SECTION 2: Ethereal generative artwork (PNG & interactive PSE)
├── 3_cinematic.py        # SECTION 3: 360° procedural animation MP4 video generator
│
├── SETTINGS.md           # Parameter documentation and aesthetic presets
└── output/               # Hierarchical output folders
    └── <PDB_ID>/
        ├── ALL/          # When CHAIN_ID = None or "ALL"
        └── Chain_<ID>/   # When CHAIN_ID = "A", "C", etc.
```

---

## 🎬 How Each Section Works

### Section 1: `1_simulation.py` (Simulation)
* **What it does**: Fetches the protein structure, removes heterogens, clears unresolved loop rods (preventing straight "beams"), runs the OpenMM simulation with **OpenCL GPU** acceleration (about 33x faster) or **multi-core CPU**, and aligns the trajectory with Kabsch SVD.
* **Backtracking**: Saves incremental checkpoints after every snapshot. If interrupted (Ctrl+C, crash), re-running resumes from the exact snapshot it reached!
* **Command**:
  ```powershell
  python 1_simulation.py
  ```

### Section 2: `2_visualization.py` (Still Art & PyMOL Session)
* **What it does**: Takes the trajectory and builds the static/dynamic halo artwork.
  * Central reference: Solid, vibrant anchor.
  * Static regions: Rapid fading into ghostly mist.
  * Dynamic regions: Luminous Aurora/Cyberpunk tones fading slowly.
  * Shiny shaders: Sharp metallic/glass specular highlights and silky smooth ribbons.
* **Outputs**: `<PDB>_<CHAIN>_art_render.png` and `<PDB>_<CHAIN>_art_evolution.pse`.
* **Command**:
  ```powershell
  python 2_visualization.py
  ```

### Section 3: `3_cinematic.py` (360° Procedural Animation Video)
* **What it does**: Produces a fluid **360° procedural animation MP4 video**:
  * The camera rotates 360° around the protein at `degrees_per_second` (e.g. 30°/sec = 12s per turn).
  * The animation steps through the simulation, showing only the central anchor and the active snapshot for `step_time` (e.g. 0.2s), while keeping inactive steps hidden (or showing faint ghost trails).
* **Computer Safety & Performance**:
  * Streams frames directly into H.264 MP4 without high memory usage.
  * Uses OpenGL software rendering (`ray=0`) so a 12-second 360° video renders in about 15-25 seconds without overloading CPU or GPU.
* **Outputs**: `<PDB>_<CHAIN>_360_cinematic.mp4`.
* **Command**:
  ```powershell
  python 3_cinematic.py
  ```
