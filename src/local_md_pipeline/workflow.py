"""AmberTools preparation, OpenMM execution, and trajectory summary."""
from __future__ import annotations

import hashlib
import json
import math
import shutil
import subprocess
import tempfile
import threading
import sys
from functools import lru_cache
from pathlib import Path
from typing import Any

from .core import atomic_json, cache_key, file_lock, load_json, now, sha256, update_run, validate_document

BUILD_VERSION = "amber-build-5"
SIMULATION_VERSION = "openmm-run-2"


def _tool(name: str) -> str:
    value = shutil.which(name)
    if not value:
        raise FileNotFoundError(f"Required AmberTools executable '{name}' not found in PATH. Activate the conda environment.")
    return value


def _run(command: list[str], cwd: Path, log: Path) -> None:
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w", encoding="utf-8") as out:
        result = subprocess.run(command, cwd=cwd, stdout=out, stderr=subprocess.STDOUT, text=True, check=False)
    if result.returncode:
        tail = "\n".join(log.read_text(errors="replace").splitlines()[-40:])
        raise RuntimeError(f"Command failed ({result.returncode}): {' '.join(command)}\n{tail}\nLog: {log}")


@lru_cache(maxsize=None)
def _version(command: str) -> str:
    try:
        executable = Path(_tool(command)).resolve()
        package = ""
        for metadata_path in (Path(sys.prefix) / "conda-meta").glob("ambertools-*.json"):
            try:
                record = json.loads(metadata_path.read_text())
                package = f"AmberTools {record.get('version')} build {record.get('build')}"
                break
            except (OSError, json.JSONDecodeError):
                continue
        r = subprocess.run([str(executable), "-h"], capture_output=True, text=True, timeout=10)
        banner = (r.stdout + r.stderr).splitlines()[0][:160] if (r.stdout + r.stderr).splitlines() else "help unavailable"
        return f"{package or banner}; executable_sha256={sha256(executable)}"
    except Exception:
        return "available/version-unreported"


def build_run(run: Path) -> dict[str, Any]:
    from .core import file_lock
    run = run.resolve()
    with file_lock(run / ".run-operation", timeout=0):
        return _build_run(run)


def _build_run(run: Path) -> dict[str, Any]:
    run = run.resolve(); root = run.parents[2]
    cfg = load_json(run / "config.resolved.json"); system = cfg["system"]; protocol = cfg["protocol"]
    inputs = [root / item["path"] for item in system["inputs"]]
    roles = {item["role"]: root / item["path"] for item in system["inputs"]}
    metals = {"MG", "MN", "ZN", "CA", "FE", "CU", "CO", "NI"}
    protein_records = roles["protein"].read_text(encoding="utf-8", errors="replace").splitlines()
    found_metals = sorted({line[76:78].strip().upper() for line in protein_records if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 78 and line[76:78].strip().upper() in metals})
    if found_metals: raise RuntimeError(f"Unparameterized metal elements found in protein PDB: {found_metals}. This builder does not guess metal models; prepare validated parameters explicitly or remove the metal intentionally.")
    versions = {name: _version(name) for name in ("pdb4amber", "antechamber", "parmchk2", "sqm", "tleap")}
    key = cache_key(inputs, {"system": system, "forcefield": protocol["forcefield"], "solvent": protocol["solvent"]}, versions, BUILD_VERSION)
    previous_build = load_json(run / "run.json").get("stages", {}).get("build", {})
    if previous_build and previous_build.get("key") != key:
        raise RuntimeError("This run already contains a different build fingerprint; create a new run to keep results separate")
    cache = root / ".mdpipe" / "cache" / key
    cache.parent.mkdir(parents=True, exist_ok=True)
    output = run / "build"
    with file_lock(cache):
        cached_manifest = cache / "manifest.json"
        miss_reason = "cache entry not found"
        if cached_manifest.is_file():
            try:
                manifest = load_json(cached_manifest)
                cache_errors = validate_document(manifest, "cache")
                if cache_errors: raise ValueError("; ".join(cache_errors))
                if manifest.get("key") == key and all((cache / name).is_file() and sha256(cache / name) == digest for name, digest in manifest["outputs"].items()):
                    for name in manifest["outputs"]: shutil.copy2(cache / name, output / name)
                    result = {"status": "cache_hit", "key": key, "outputs": manifest["outputs"]}
                    update_run(run, status="built", stages={**load_json(run / "run.json").get("stages", {}), "build": {**result, "completed_at": now()}})
                    return result
                miss_reason = "manifest key or output checksum mismatch"
            except (ValueError, KeyError, OSError) as exc:
                miss_reason = f"invalid cache manifest: {exc}"
        temp = Path(tempfile.mkdtemp(prefix=f".{key}.", dir=cache.parent))
        try:
            protein = roles["protein"]
            clean = temp / "protein.pdb"
            _run([_tool("pdb4amber"), "-i", str(protein), "-o", str(clean)], temp, run / "logs" / "pdb4amber.log")
            ligand = roles.get("ligand")
            leap_lines = [f"source {protocol['forcefield']['protein']}"]
            if ligand:
                ligand_info = system.get("ligand") or {"resname": "LIG", "net_charge": 0}
                mol2 = temp / "ligand.mol2"; frcmod = temp / "ligand.frcmod"
                suffix = ligand.suffix.lower()
                if suffix not in (".sdf", ".mol2", ".mol", ".pdb"):
                    raise ValueError(f"Unsupported ligand format {suffix}; use SDF, MOL2, MOL or PDB")
                _run([_tool("antechamber"), "-i", str(ligand), "-fi", {".sdf":"sdf", ".mol2":"mol2", ".mol":"mol", ".pdb":"pdb"}[suffix], "-o", str(mol2), "-fo", "mol2", "-c", "bcc", "-nc", str(ligand_info["net_charge"]), "-rn", ligand_info["resname"], "-at", "gaff2"], temp, run / "logs" / "antechamber.log")
                import parmed
                ligand_structure = parmed.load_file(str(mol2))
                ligand_charge = sum(float(atom.charge) for atom in ligand_structure.atoms)
                if not all(math.isfinite(float(atom.charge)) for atom in ligand_structure.atoms) or abs(ligand_charge - ligand_info["net_charge"]) > 0.05:
                    raise RuntimeError(f"AM1-BCC ligand charge {ligand_charge:.4f} does not match configured net charge {ligand_info['net_charge']}")
                _run([_tool("parmchk2"), "-i", str(mol2), "-f", "mol2", "-o", str(frcmod), "-s", "gaff2"], temp, run / "logs" / "parmchk2.log")
                leap_lines += ["source leaprc.gaff2", f"loadamberparams {frcmod.name}", f"LIG = loadmol2 {mol2.name}"]
            leap_lines += [f"source {protocol['forcefield']['water']}", f"PROT = loadpdb {clean.name}"]
            leap_lines += ["SYS = combine { PROT LIG }" if ligand else "SYS = PROT"]
            sol = protocol["solvent"]
            if sol["enabled"]:
                leap_lines += [f"solvatebox SYS TIP3PBOX {sol['padding_angstrom']:.3f}"]
            if sol["neutralize"]: leap_lines.append("addions SYS Na+ 0")
            if sol["extra_na"]: leap_lines.append(f"addions SYS Na+ {sol['extra_na']}")
            if sol["extra_cl"]: leap_lines.append(f"addions SYS Cl- {sol['extra_cl']}")
            leap_lines += ["saveamberparm SYS system.prmtop system.inpcrd", "savepdb SYS system.pdb", "check SYS", "quit"]
            leap = temp / "build.leap.in"; leap.write_text("\n".join(leap_lines) + "\n", encoding="utf-8")
            _run([_tool("tleap"), "-f", str(leap)], temp, run / "logs" / "tleap.log")
            required = ["system.prmtop", "system.inpcrd", "system.pdb"]
            if not all((temp / f).is_file() and (temp / f).stat().st_size for f in required):
                raise RuntimeError("tleap did not create all non-empty AMBER topology/coordinate outputs")
            import parmed
            amber = parmed.load_file(str(temp / "system.prmtop"), xyz=str(temp / "system.inpcrd"))
            if not amber.atoms or amber.coordinates is None or len(amber.coordinates) != len(amber.atoms):
                raise RuntimeError("ParmEd found inconsistent AMBER topology and coordinates")
            total_charge = sum(float(atom.charge) for atom in amber.atoms)
            if not all(math.isfinite(float(atom.charge)) for atom in amber.atoms) or abs(total_charge - round(total_charge)) > 0.05:
                raise RuntimeError(f"AMBER topology has non-finite or non-integral total charge: {total_charge:.4f}")
            if sol["neutralize"] and abs(total_charge - (sol["extra_na"] - sol["extra_cl"])) > 0.05:
                raise RuntimeError(f"Neutralized AMBER system charge is {total_charge:.4f}, expected {sol['extra_na'] - sol['extra_cl']}")
            outputs = {f: sha256(temp / f) for f in required}
            cache_data = {"key": key, "created_at": now(), "inputs": {str(p): sha256(p) for p in inputs}, "versions": versions, "implementation": BUILD_VERSION, "outputs": outputs}
            cache_errors = validate_document(cache_data, "cache")
            if cache_errors: raise RuntimeError("Cache manifest failed schema validation: " + "; ".join(cache_errors))
            atomic_json(temp / "manifest.json", cache_data)
            if cache.exists(): shutil.rmtree(cache)
            temp.rename(cache)
            for name in outputs: shutil.copy2(cache / name, output / name)
            result = {"status": "built", "cache": "miss", "cache_reason": miss_reason, "key": key, "outputs": outputs}
            update_run(run, status="built", stages={**load_json(run / "run.json").get("stages", {}), "build": {**result, "completed_at": now()}})
            return result
        finally:
            if temp.exists(): shutil.rmtree(temp, ignore_errors=True)


def _simulation(run: Path, max_steps: int | None = None, stop_event: threading.Event | None = None) -> dict[str, Any]:
    try:
        import openmm
        from openmm import app, unit
    except ImportError as exc:
        raise RuntimeError("OpenMM is unavailable; install the conda-forge environment") from exc
    run = run.resolve(); cfg = load_json(run / "config.resolved.json"); params = cfg["protocol"]["simulation"]
    top_path, crd_path = run / "build/system.prmtop", run / "build/system.inpcrd"
    if not top_path.is_file() or not crd_path.is_file(): raise FileNotFoundError("Run mdpipe build RUN before simulation")
    prmtop = app.AmberPrmtopFile(str(top_path)); inpcrd = app.AmberInpcrdFile(str(crd_path))
    atom_count = prmtop.topology.getNumAtoms()
    if atom_count != len(inpcrd.positions): raise RuntimeError(f"AMBER PRMTOP/INPCRD atom-count mismatch: {atom_count} != {len(inpcrd.positions)}")
    import numpy as np
    coords = np.asarray(inpcrd.positions.value_in_unit(unit.nanometers), dtype=float)
    if not np.isfinite(coords).all(): raise RuntimeError("AMBER coordinates contain NaN or infinity")
    periodic = prmtop.topology.getPeriodicBoxVectors() is not None
    if cfg["protocol"]["solvent"]["enabled"] and not periodic: raise RuntimeError("Protocol requests solvent/PBC but AMBER topology has no periodic box")
    if not list(prmtop.topology.bonds()): raise RuntimeError("AMBER topology contains no bonds")
    nonbonded = app.PME if periodic else app.NoCutoff
    system = prmtop.createSystem(nonbondedMethod=nonbonded, constraints=app.HBonds, rigidWater=True, nonbondedCutoff=1.0*unit.nanometers, removeCMMotion=True)
    if periodic:
        system.addForce(openmm.MonteCarloBarostat(params["pressure_bar"]*unit.bar, params["temperature_kelvin"]*unit.kelvin, 25))
    integrator = openmm.LangevinMiddleIntegrator(params["temperature_kelvin"]*unit.kelvin, params["friction_per_picosecond"]/unit.picosecond, params["timestep_femtoseconds"]*unit.femtoseconds)
    integrator.setRandomNumberSeed(params["seed"])
    platform = openmm.Platform.getPlatformByName(params["platform"])
    property_names = set(platform.getPropertyNames())
    props: dict[str, str] = {"Threads": "1"} if params["platform"] == "CPU" and "Threads" in property_names else {}
    if params["platform"] in ("CUDA", "OpenCL"):
        device_property = "DeviceIndex" if params["platform"] == "CUDA" else "DeviceIndex"
        if device_property in property_names: props[device_property] = "0"
        precision_property = "Precision"
        if precision_property in property_names: props[precision_property] = "mixed"
    fingerprint = hashlib.sha256((sha256(top_path)+sha256(crd_path)+json.dumps(params, sort_keys=True)+openmm.__version__+platform.getName()+json.dumps(props, sort_keys=True)+SIMULATION_VERSION).encode()).hexdigest()
    meta_path, chk_path = run / "checkpoints/state.json", run / "checkpoints/state.chk"
    manifest = load_json(run / "run.json"); saved = None
    if chk_path.exists() or meta_path.exists():
        if not (chk_path.is_file() and meta_path.is_file()): raise RuntimeError("Incomplete checkpoint pair; refusing unsafe resume")
        saved = load_json(meta_path)
        checkpoint_errors = validate_document(saved, "checkpoint")
        if checkpoint_errors: raise RuntimeError("Checkpoint manifest failed schema validation: " + "; ".join(checkpoint_errors))
        if saved.get("fingerprint") != fingerprint: raise RuntimeError("Checkpoint is incompatible with current topology, settings, OpenMM version, platform, or device properties")
        if sha256(chk_path) != saved.get("checkpoint_sha256"): raise RuntimeError("Checkpoint checksum mismatch")
    simulation = app.Simulation(prmtop.topology, system, integrator, platform, props)
    if saved:
        _validate_segments(run, saved.get("segments", []), top_path, params)
        simulation.loadCheckpoint(str(chk_path))
        if simulation.currentStep != saved["step"]: raise RuntimeError("Checkpoint step differs from its manifest")
        phase = saved["phase"]
    else:
        simulation.context.setPositions(inpcrd.positions)
        if inpcrd.boxVectors is not None: simulation.context.setPeriodicBoxVectors(*inpcrd.boxVectors)
        energy = simulation.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        if not np.isfinite(energy): raise RuntimeError("Initial potential energy is not finite")
        simulation.minimizeEnergy(maxIterations=params["minimization_iterations"])
        energy = simulation.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        if not np.isfinite(energy): raise RuntimeError("Minimized potential energy is not finite")
        simulation.context.setVelocitiesToTemperature(params["temperature_kelvin"]*unit.kelvin, params["seed"])
        phase = "equilibration" if params["equilibration"]["steps"] else "production"
    targets = {"equilibration": params["equilibration"]["steps"], "production": params["production"]["steps"]}
    if saved is None: phase_step = 0
    else: phase_step = saved["phase_step"]
    while phase != "complete" and phase_step >= targets[phase]:
        phase = "production" if phase == "equilibration" else "complete"; phase_step = 0
    if phase == "complete": return {"status": "complete", "step": simulation.currentStep, "segments": saved.get("segments", []) if saved else []}
    remaining = targets[phase] - phase_step
    wanted = remaining if max_steps is None else min(remaining, max_steps)
    if wanted < 1: raise ValueError("--steps must be positive")
    seq = len(saved.get("segments", [])) if saved else 0
    segment = run / "trajectory" / f"{phase}_{seq:05d}.dcd"
    phase_options = params[phase]
    interval = phase_options["trajectory_interval_steps"]
    class CheckpointReporter:
        def __init__(self): self.frames = 0
        def describeNextReport(self, sim):
            steps = phase_options["checkpoint_interval_steps"] - (sim.currentStep % phase_options["checkpoint_interval_steps"])
            return (steps, False, False, False, False, None)
        def report(self, sim, state):
            self.frames = frame_count(sim.currentStep)
            _save(sim, phase, phase_step + (sim.currentStep - start_step), self.frames)
    dcd = app.DCDReporter(str(segment), interval)
    checkpoint_reporter = CheckpointReporter()
    log_path = run / "logs" / f"{phase}.tsv"
    state_reporter = app.StateDataReporter(str(log_path), phase_options["log_interval_steps"], step=True, time=True, potentialEnergy=True, temperature=True, density=periodic, separator="\t", append=log_path.exists())
    simulation.reporters = [dcd, state_reporter, checkpoint_reporter]
    start_step = simulation.currentStep
    first_frame_step = start_step + interval - (start_step % interval)
    def frame_count(step: int) -> int:
        return max(0, 1 + (step - first_frame_step) // interval) if step >= first_frame_step else 0
    # Ensure a complete usable checkpoint even when this invocation ends between reporter intervals.
    def _save(sim, phase_name: str, phase_pos: int, frames: int) -> None:
        sim.saveCheckpoint(str(chk_path))
        if not state_reporter._out.closed: state_reporter._out.flush()
        recorded_segments = segments + ([{"file": segment.name, "sha256": sha256(segment), "frames": frames, "first_step": first_frame_step, "last_step": sim.currentStep}] if frames and segment.exists() and segment.stat().st_size else [])
        checkpoint_data = {"fingerprint": fingerprint, "checkpoint_sha256": sha256(chk_path), "step": sim.currentStep, "time_ps": sim.currentStep * params["timestep_femtoseconds"] / 1000.0, "phase": phase_name, "phase_step": phase_pos, "random_seed": params["seed"], "simulation_implementation": SIMULATION_VERSION, "platform": platform.getName(), "properties": props, "openmm_version": openmm.__version__, "segments": recorded_segments}
        checkpoint_errors = validate_document(checkpoint_data, "checkpoint")
        if checkpoint_errors: raise RuntimeError("Checkpoint manifest failed schema validation: " + "; ".join(checkpoint_errors))
        atomic_json(meta_path, checkpoint_data)
        current = load_json(run / "run.json")
        update_run(run, status="running", resume_supported=True, stages={**current.get("stages", {}), "simulation": {"status": "running", "phase": phase_name, "step": sim.currentStep, "checkpoint": "checkpoints/state.chk", "segments": recorded_segments, "fingerprint": fingerprint, "updated_at": now()}})
    segments = list(saved.get("segments", [])) if saved else []
    _save(simulation, phase, phase_step, 0)
    current = load_json(run / "run.json")
    update_run(run, status="running", resume_supported=True, stages={**current.get("stages", {}), "simulation": {"status": "running", "phase": phase, "step": simulation.currentStep, "checkpoint": "checkpoints/state.chk", "segments": segments, "fingerprint": fingerprint, "updated_at": now()}})
    interrupted = False
    failure: Exception | None = None
    try:
        advanced = 0
        while advanced < wanted and not (stop_event and stop_event.is_set()):
            chunk = min(100, wanted - advanced)
            simulation.step(chunk)
            advanced += chunk
        if stop_event and stop_event.is_set(): interrupted = True
    except KeyboardInterrupt:
        interrupted = True
    except Exception as exc:
        failure = exc
    finally:
        checkpoint_reporter.frames = frame_count(simulation.currentStep)
        dcd._out.close()
        state_reporter._out.close()
        if simulation.currentStep > start_step:
            _save(simulation, phase, phase_step + simulation.currentStep - start_step, checkpoint_reporter.frames)
        elif segment.exists():
            segment.unlink()
    new_phase_step = phase_step + simulation.currentStep - start_step
    if new_phase_step >= targets[phase]: phase = "production" if phase == "equilibration" else "complete"; new_phase_step = 0
    final = load_json(meta_path)
    if final["segments"]:
        # A manifest entry is committed only after the DCD is closed and checksummed.
        final["segments"][-1]["sha256"] = sha256(run / "trajectory" / final["segments"][-1]["file"])
        atomic_json(meta_path, final)
    if failure is not None:
        update_run(run, status="failed", resume_supported=True, error=str(failure))
        raise failure
    status = "interrupted" if interrupted else ("complete" if phase == "complete" else "paused")
    update_run(run, status=status, resume_supported=True, stages={**manifest.get("stages", {}), "simulation": {"status": status, "phase": phase, "step": simulation.currentStep, "checkpoint": "checkpoints/state.chk", "segments": final["segments"], "fingerprint": fingerprint, "updated_at": now()}})
    return {"status": status, "step": simulation.currentStep, "phase": phase, "segment": str(segment.relative_to(run)), "frames": checkpoint_reporter.frames}


def simulate_run(run: Path, max_steps: int | None = None, stop_event: threading.Event | None = None) -> dict[str, Any]:
    if max_steps is not None and max_steps <= 0: raise ValueError("steps must be positive")
    run = run.resolve()
    from .core import file_lock
    with file_lock(run / ".run-operation", timeout=0):
        return _simulation(run, max_steps, stop_event)


def _validate_segments(run: Path, segments: list[dict[str, Any]], topology: Path, simulation_options: dict[str, Any]) -> None:
    if not segments: return
    try:
        import mdtraj as md
    except ImportError as exc: raise RuntimeError("MDTraj is required to validate trajectory segments before resume") from exc
    previous = -1
    for item in segments:
        phase = "production" if item["file"].startswith("production_") else "equilibration"
        interval = simulation_options[phase]["trajectory_interval_steps"]
        path = run / "trajectory" / item["file"]
        if not path.is_file() or sha256(path) != item.get("sha256"):
            raise RuntimeError(f"Trajectory segment checksum mismatch; refusing resume: {path}")
        traj = md.load_dcd(str(path), top=str(topology))
        if traj.n_frames != item.get("frames"):
            raise RuntimeError(f"Trajectory segment frame count mismatch; refusing resume: {path}")
        steps = [item["first_step"] + index * interval for index in range(traj.n_frames)]
        if steps and (steps[0] <= previous or steps[-1] > item["last_step"]):
            raise RuntimeError(f"Trajectory segment steps overlap or exceed checkpoint; refusing resume: {path}")
        if steps: previous = steps[-1]


def analyze_run(run: Path) -> dict[str, Any]:
    try:
        import mdtraj as md
    except ImportError as exc: raise RuntimeError("MDTraj is required for analysis") from exc
    run = run.resolve(); top = run / "build/system.prmtop"; metadata = load_json(run / "checkpoints/state.json")
    segments = metadata.get("segments", []); report: dict[str, Any] = {"format_version": "1.0", "created_at": now(), "frames": 0, "input_frames": 0, "stride": 1, "segments": len(segments), "rmsd_nm": None, "reference": "first production frame"}
    config = load_json(run / "config.resolved.json")
    interval = config["protocol"]["simulation"]["production"]["trajectory_interval_steps"]
    timestep_fs = config["protocol"]["simulation"]["timestep_femtoseconds"]
    analysis_options = config["protocol"]["analysis"]
    if not analysis_options["enabled"]: raise RuntimeError("Analysis is disabled by the resolved protocol")
    stride = analysis_options["stride"]
    times = []; rmsds = []; input_frames = 0; input_frame_offset = 0; reference = None
    for item in segments:
        if not item["file"].startswith("production_"): continue
        path = run / "trajectory" / item["file"]
        if not path.is_file() or sha256(path) != item["sha256"]: raise RuntimeError(f"Trajectory segment missing or changed: {path}")
        trajectory = md.load_dcd(str(path), top=str(top))
        if trajectory.n_frames != item["frames"]: raise RuntimeError(f"Frame count mismatch in {path}")
        input_frames += trajectory.n_frames
        frame_indices = [i for i in range(trajectory.n_frames) if (input_frame_offset + i) % stride == 0]
        input_frame_offset += trajectory.n_frames
        if trajectory.n_frames:
            if frame_indices:
                sampled = trajectory[frame_indices]
                selection = sampled.topology.select("protein and backbone")
                if selection.size == 0: raise RuntimeError("No protein backbone atoms available for RMSD")
                if reference is None: reference = sampled[0]
                rmsds.extend(float(x) for x in md.rmsd(sampled, reference, 0, atom_indices=selection))
                times.extend((item["first_step"] + i * interval) for i in frame_indices)
        report["frames"] += len(frame_indices)
    if times != sorted(set(times)): raise RuntimeError("Trajectory frame step order contains duplicates or is not increasing")
    report["rmsd_nm"] = (sum(rmsds) / len(rmsds)) if rmsds else None
    report["frame_steps"] = times
    report["frame_times_ps"] = [step * timestep_fs / 1000.0 for step in times]
    report["rmsd_by_frame_nm"] = rmsds
    report["input_frames"] = input_frames
    report["stride"] = stride
    report["segments"] = sum(item["file"].startswith("production_") for item in segments)
    if report["frames"] == 0: raise RuntimeError("No production trajectory frames are available yet; continue the run before analysis")
    errors = validate_document(report, "analysis")
    if errors: raise RuntimeError("Analysis report failed schema validation: " + "; ".join(errors))
    atomic_json(run / "analysis/report.json", report)
    update_run(run, stages={**load_json(run / "run.json").get("stages", {}), "analysis": {"status": "complete", "report": "analysis/report.json", "completed_at": now()}})
    return report
