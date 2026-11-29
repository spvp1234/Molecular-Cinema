# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "numpy",
#     "openmm",
#     "pdbfixer",
# ]
# ///

"""
=============================================================================
                     1. MOLECULAR DYNAMICS SIMULATION
=============================================================================
Handles:
  - Fetching PDB from RCSB web repository (or local file)
  - Stripping heterogens and clearing artificial rod loop inserts
  - OpenMM simulation with automatic OpenCL GPU / 24-core CPU acceleration
  - Backtracking checkpoint recovery (seamless resumption on crash/pause)
  - Kabsch SVD structural alignment onto reference C-alpha atoms
  - Per-residue mobility and frame RMSD divergence analysis
=============================================================================
"""

import json
import time
from pathlib import Path
from typing import List, Tuple

import numpy as np
import openmm as mm
from openmm import app, unit

import core
import settings


def run_simulation():
    output_dir, pdb_clean_dir, pdb_name, chain_tag = core.resolve_output_paths(settings)

    core.log("=" * 70)
    core.log("STEP 1: MOLECULAR DYNAMICS SIMULATION ENGINE")
    core.log(f"Target: {pdb_name} | Chain: {chain_tag}")
    core.log(f"Destination Folder: {output_dir}")
    core.log("=" * 70)

    # 1. Fetch & clean structure (true geometry, no artificial rods)
    ref_pdb = core.fetch_and_clean_pdb(
        settings.PDB_ID,
        settings.CHAIN_ID,
        output_dir,
        pdb_clean_dir
    )

    # 2. Checkpoint and Backtracking Setup
    sim_cfg = settings.SIMULATION_SETTINGS
    hw_cfg = settings.HARDWARE_SETTINGS
    total_steps = sim_cfg.get("total_steps", 30000)
    interval = sim_cfg.get("snapshot_interval", 1000)
    num_snapshots = max(1, total_steps // interval)
    enable_backtrack = hw_cfg.get("enable_backtracking", True)

    ckpt_meta_path = output_dir / "checkpoint_meta.json"
    ckpt_coords_path = output_dir / "checkpoint_coords.npy"
    ckpt_state_path = output_dir / "checkpoint_state.xml"

    # Select accelerated platform
    platform, platform_desc = core.get_accelerated_platform(hw_cfg)
    core.log(f"Compute Engine: {platform_desc}")

    pdb = app.PDBFile(str(ref_pdb))
    forcefield = app.ForceField("amber99sbildn.xml", "amber99_obc.xml")
    system = forcefield.createSystem(
        pdb.topology,
        nonbondedMethod=app.NoCutoff,
        constraints=app.HBonds
    )

    integrator = mm.LangevinMiddleIntegrator(
        sim_cfg.get("temperature_k", 300.0) * unit.kelvin,
        1.0 / unit.picosecond,
        sim_cfg.get("timestep_fs", 2.0) * unit.femtoseconds
    )

    simulation = app.Simulation(pdb.topology, system, integrator, platform)

    snapshots_coords = []
    start_snap_idx = 1
    current_step = 0

    # Backtracking check
    if enable_backtrack and ckpt_meta_path.exists() and ckpt_coords_path.exists():
        try:
            with open(ckpt_meta_path, "r") as f:
                meta = json.load(f)
            if (
                meta.get("pdb_id") == pdb_name
                and meta.get("chain_tag") == chain_tag
                and meta.get("snapshot_interval") == interval
            ):
                saved_coords = np.load(ckpt_coords_path)
                saved_snaps = len(saved_coords)
                core.log(f"[BACKTRACKING] Found valid checkpoint with {saved_snaps} saved frames ({meta.get('current_step', 0)} steps).")

                if saved_snaps >= (num_snapshots + 1):
                    core.log(f"[BACKTRACKING] Simulation is already 100% complete! Skipping to alignment and analysis.")
                    atom_info = [
                        {
                            "index": atom.index,
                            "name": atom.name,
                            "res_name": atom.residue.name,
                            "res_id": int(atom.residue.id) if str(atom.residue.id).isdigit() else atom.residue.index + 1,
                        }
                        for atom in pdb.topology.atoms()
                    ]
                    core.align_and_analyze_trajectory(
                        list(saved_coords),
                        atom_info,
                        settings.SNAPSHOT_FADING_SETTINGS["mobile_sections"]["mobility_threshold_percentile"],
                        output_dir
                    )
                    return

                if ckpt_state_path.exists():
                    simulation.loadState(str(ckpt_state_path))
                    snapshots_coords = list(saved_coords)
                    start_snap_idx = saved_snaps
                    current_step = meta.get("current_step", (start_snap_idx - 1) * interval)
                    core.log(f"[BACKTRACKING] State restored! Resuming from snapshot {start_snap_idx}/{num_snapshots} (step {current_step})...")
        except Exception as e:
            core.log(f"[BACKTRACKING] Notice: Starting fresh ({e}).")
            snapshots_coords = []

    if not snapshots_coords:
        simulation.context.setPositions(pdb.positions)
        core.log("Minimizing initial potential energy...")
        simulation.minimizeEnergy(maxIterations=sim_cfg.get("minimize_iterations", 100))

        state0 = simulation.context.getState(getPositions=True)
        coords0 = state0.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
        snapshots_coords.append(coords0)

        if enable_backtrack:
            np.save(ckpt_coords_path, np.array(snapshots_coords))
            simulation.saveState(str(ckpt_state_path))
            with open(ckpt_meta_path, "w") as f:
                json.dump({
                    "pdb_id": pdb_name,
                    "chain_tag": chain_tag,
                    "snapshot_interval": interval,
                    "total_steps": total_steps,
                    "completed_snapshots": 1,
                    "current_step": 0
                }, f, indent=2)

    core.log(f"Beginning simulation: {total_steps} steps total, sampling every {interval} steps ({num_snapshots} snapshots)...")
    sim_t0 = time.time()

    for i in range(start_snap_idx, num_snapshots + 1):
        step_t0 = time.time()
        simulation.step(interval)
        current_step += interval

        pos = simulation.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)
        snapshots_coords.append(pos)

        if enable_backtrack:
            np.save(ckpt_coords_path, np.array(snapshots_coords))
            simulation.saveState(str(ckpt_state_path))
            with open(ckpt_meta_path, "w") as f:
                json.dump({
                    "pdb_id": pdb_name,
                    "chain_tag": chain_tag,
                    "snapshot_interval": interval,
                    "total_steps": total_steps,
                    "completed_snapshots": len(snapshots_coords),
                    "current_step": current_step
                }, f, indent=2)

        elapsed = time.time() - sim_t0
        rate = interval / max(0.001, time.time() - step_t0)
        core.log(f"  Snapshot {i}/{num_snapshots} ({(i/num_snapshots)*100:.0f}%) | {rate:.1f} steps/s | Elapsed: {elapsed:.1f}s")

    atom_info = [
        {
            "index": atom.index,
            "name": atom.name,
            "res_name": atom.residue.name,
            "res_id": int(atom.residue.id) if str(atom.residue.id).isdigit() else atom.residue.index + 1,
        }
        for atom in pdb.topology.atoms()
    ]

    core.log(f"Simulation completed in {time.time() - sim_t0:.1f}s. Performing trajectory alignment...")
    core.align_and_analyze_trajectory(
        snapshots_coords,
        atom_info,
        settings.SNAPSHOT_FADING_SETTINGS["mobile_sections"]["mobility_threshold_percentile"],
        output_dir
    )

    core.log("=" * 70)
    core.log(f"SIMULATION READY FOR {pdb_name} ({chain_tag})!")
    core.log(f"  Reference: {output_dir / 'reference_cleaned.pdb'}")
    core.log(f"  Trajectory: {output_dir / 'trajectory_aligned.pdb'}")
    core.log(f"  Metrics: {output_dir / 'divergence_metrics.json'}")
    core.log("Next: Run 'python 2_visualization.py' or 'python 3_cinematic.py'")
    core.log("=" * 70)


if __name__ == "__main__":
    run_simulation()
