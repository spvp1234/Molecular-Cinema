# Molecular Cinema

A set of scripts that takes a short molecular-dynamics run and turns it into abstract stills or a looping camera animation. I wrote it while playing with the idea that a trajectory can be treated like a moving sculpture, not just a chart.

This is not packaged as a library. It is three scripts, one settings file, and some shared helpers.

## What is in here

- `core.py` - shared pieces: PDB cleanup, Kabsch alignment, colors, and PyMOL scene setup.
- `settings.py` - the knobs, split into simulation, visualization, and cinematic sections. `SETTINGS.md` walks through them.
- `1_simulation.py` - runs OpenMM and saves checkpoints.
- `2_visualization.py` - makes the still art and a PyMOL session.
- `3_cinematic.py` - streams frames into an H.264 MP4.
- `run_art_simulation.py` - a wrapper that forwards to section 1.
- `results/examples/` - a few renders I kept.

## Setup

Python 3.10 or newer is fine. You need OpenMM, NumPy, imageio, and PyMOL importable from Python. `requirements.txt` covers the first three. PyMOL is usually easier through conda or the open-source wheel than through a plain pip install.

## Running it

Edit `settings.py` first. `PDB_ID` is either a four-character RCSB code or a path to a local PDB file. `CHAIN_ID` picks a chain; use `None` or `"ALL"` for every chain. Output goes to `output/<PDB_ID>/ALL/` or `output/<PDB_ID>/Chain_<ID>/`.

Then, in order:

```powershell
python 1_simulation.py
python 2_visualization.py
python 3_cinematic.py
```

Section 1 writes a checkpoint after every snapshot. If a run dies, rerunning with the same `PDB_ID` and `CHAIN_ID` continues from the last saved step instead of starting over.

Unresolved loop stretches are stripped before the simulation. Without that, a few structures produced long straight beams sticking out of the protein and ruined the framing.

OpenCL GPU is used when OpenMM can see one; otherwise it falls back to CPU threads. I have stopped quoting a speedup number because it changes too much between machines.

## About the outputs

The repo keeps only the curated files in `results/examples/`. The full `output/` folder is ignored on purpose. It fills up fast with trajectories, checkpoints, NumPy arrays, and PyMOL sessions. One 6N7H run left roughly 70 MB behind, and the `.pse` session alone was about 50 MB.

The examples use public PDB entries: 1L2Y, 2AXG, and 6N7H chain C.

## License

MIT. Same as my other public repos.
