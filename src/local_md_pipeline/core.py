"""Project model, validation, run manifests, and preparation cache."""
from __future__ import annotations

import hashlib
import json
import os
import platform
import shutil
import socket
import tempfile
import time
import uuid
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterator

from jsonschema import Draft202012Validator

FORMAT_VERSION = "1.0"


def now() -> str:
    return datetime.now(timezone.utc).isoformat()


def atomic_json(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temp_name = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as out:
            json.dump(obj, out, indent=2, sort_keys=True)
            out.write("\n")
            out.flush()
            os.fsync(out.fileno())
        os.replace(temp_name, path)
    finally:
        if os.path.exists(temp_name):
            os.unlink(temp_name)


def load_json(path: Path) -> dict[str, Any]:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ValueError(f"Cannot read JSON {path}: {exc}") from exc


def _validate(path: Path, schema_name: str) -> list[str]:
    schema = load_json(Path(__file__).parent / "schemas" / f"{schema_name}.schema.json")
    try:
        instance = load_json(path)
    except ValueError as exc:
        return [str(exc)]
    errors = _validate_data(instance, schema_name)
    if schema_name == "resolved-config" and not errors:
        errors += _validate_data(instance["system"], "system")
        errors += _validate_data(instance["protocol"], "protocol")
    return errors


def _validate_data(instance: dict[str, Any], schema_name: str) -> list[str]:
    schema = load_json(Path(__file__).parent / "schemas" / f"{schema_name}.schema.json")
    return [f"{e.json_path}: {e.message}" for e in Draft202012Validator(schema).iter_errors(instance)]


def validate_document(instance: dict[str, Any], schema_name: str) -> list[str]:
    return _validate_data(instance, schema_name)


def create_project(path: str | Path, name: str | None = None) -> Path:
    root = Path(path).expanduser().resolve()
    if root.exists() and any(root.iterdir()):
        raise FileExistsError(f"Project directory is not empty: {root}")
    for folder in ("inputs/proteins", "inputs/ligands", "inputs/other", "systems", "protocols", "runs", ".mdpipe/cache"):
        (root / folder).mkdir(parents=True, exist_ok=True)
    atomic_json(root / "project.json", {"format_version": FORMAT_VERSION, "name": name or root.name, "created_at": now(), "input_policy": "copy"})
    atomic_json(root / "protocols/default.json", default_protocol())
    return root


def default_protocol() -> dict[str, Any]:
    return {
        "format_version": FORMAT_VERSION,
        "id": "default",
        "forcefield": {"protein": "leaprc.protein.ff14SB", "water": "leaprc.water.tip3p", "ligand": "GAFF2/AM1-BCC via AmberTools"},
        "solvent": {"enabled": True, "padding_angstrom": 8.0, "neutralize": True, "extra_na": 0, "extra_cl": 0},
        "simulation": {
            "platform": "CPU", "temperature_kelvin": 310.15, "pressure_bar": 1.0,
            "timestep_femtoseconds": 2.0, "friction_per_picosecond": 1.0,
            "minimization_iterations": 1000, "seed": 2026,
            "equilibration": {"steps": 1_000_000, "trajectory_interval_steps": 50_000, "log_interval_steps": 5_000, "checkpoint_interval_steps": 50_000},
            "production": {"steps": 5_000_000, "trajectory_interval_steps": 2_500, "log_interval_steps": 2_500, "checkpoint_interval_steps": 25_000},
        },
        "analysis": {"enabled": True, "stride": 1},
    }


def save_protocol(project: str | Path, data: dict[str, Any], protocol_id: str | None = None) -> Path:
    root = Path(project).resolve()
    protocol_id = protocol_id or data.get("id", "default")
    if not protocol_id.replace("-", "").replace("_", "").isalnum(): raise ValueError("Invalid protocol id")
    data = {**data, "id": protocol_id}
    errors = _validate_data(data, "protocol")
    if errors: raise ValueError("Invalid protocol:\n- " + "\n- ".join(errors))
    sim = data["simulation"]
    for phase in ("equilibration", "production"):
        settings = sim[phase]
        if settings["steps"] and settings["checkpoint_interval_steps"] > settings["steps"]: raise ValueError(f"{phase}.checkpoint_interval_steps exceeds phase steps")
        if settings["steps"] and settings["trajectory_interval_steps"] > settings["steps"]: raise ValueError(f"{phase}.trajectory_interval_steps exceeds phase steps")
        if settings["steps"] and settings["log_interval_steps"] > settings["steps"]: raise ValueError(f"{phase}.log_interval_steps exceeds phase steps")
    dest = root / "protocols" / f"{protocol_id}.json"
    if not (root / "project.json").is_file(): raise FileNotFoundError(f"Not a project directory: {root}")
    atomic_json(dest, data)
    return dest


def add_system(project: str | Path, system_id: str, protein: str | Path, ligand: str | Path | None = None, ligand_resname: str = "LIG", ligand_charge: int = 0) -> Path:
    root = Path(project).resolve()
    errors = _validate(root / "project.json", "project")
    if errors:
        raise ValueError("Invalid project: " + "; ".join(errors))
    if not system_id.replace("-", "").replace("_", "").isalnum():
        raise ValueError("system_id may contain only letters, digits, '-' and '_'")
    target = root / "systems" / system_id
    if target.exists(): raise FileExistsError(f"System already exists: {system_id}")
    sources = [("protein", Path(protein).expanduser().resolve()), ("ligand", Path(ligand).expanduser().resolve())] if ligand else [("protein", Path(protein).expanduser().resolve())]
    for role, source in sources:
        if not source.is_file() or source.stat().st_size == 0:
            raise FileNotFoundError(f"Missing or empty {role} input: {source}")
        allowed = {".pdb"} if role == "protein" else {".sdf", ".mol2", ".mol", ".pdb"}
        if source.suffix.lower() not in allowed: raise ValueError(f"Unsupported {role} format {source.suffix}; supported: {', '.join(sorted(allowed))}")
    text = sources[0][1].read_text(encoding="utf-8", errors="replace")
    atom_lines = [line for line in text.splitlines() if line.startswith(("ATOM  ", "HETATM"))]
    if not atom_lines: raise ValueError(f"Protein PDB has no ATOM/HETATM records: {sources[0][1]}")
    valid_coords = 0
    for line in atom_lines:
        try:
            if all(__import__("math").isfinite(float(line[a:b])) for a, b in ((30, 38), (38, 46), (46, 54))): valid_coords += 1
        except ValueError:
            continue
    if not valid_coords: raise ValueError(f"Protein PDB has no valid finite coordinates: {sources[0][1]}")
    target.mkdir(parents=True, exist_ok=False)
    entries = []
    for role, src in (("protein", protein), ("ligand", ligand)):
        if src is None:
            continue
        source = Path(src).expanduser().resolve()
        safe_suffix = ".pdb" if role == "protein" else source.suffix.lower()
        dest = root / "inputs" / ("proteins" if role == "protein" else "ligands") / f"{system_id}_{role}{safe_suffix}"
        shutil.copy2(source, dest)
        entries.append({"role": role, "path": dest.relative_to(root).as_posix(), "original_name": source.name, "sha256": sha256(dest), "size_bytes": dest.stat().st_size})
    if not any(x["role"] == "protein" for x in entries):
        raise ValueError("A protein structure is required")
    data = {"format_version": FORMAT_VERSION, "id": system_id, "inputs": entries, "ligand": {"resname": ligand_resname, "net_charge": ligand_charge} if ligand else None, "preparation": {"reject_unparameterized_metals": True}}
    atomic_json(target / "system.json", data)
    return target / "system.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def validate_project(project: str | Path, system_id: str | None = None, protocol: str = "default") -> list[str]:
    root = Path(project).resolve()
    if not protocol.replace("-", "").replace("_", "").isalnum(): return ["Invalid protocol id"]
    if system_id is not None and not system_id.replace("-", "").replace("_", "").isalnum(): return ["Invalid system id"]
    errors = _validate(root / "project.json", "project") if (root / "project.json").exists() else [f"Missing {root / 'project.json'}"]
    protocol_path = root / "protocols" / f"{protocol}.json"
    errors += _validate(protocol_path, "protocol") if protocol_path.exists() else [f"Missing protocol: {protocol_path}"]
    if protocol_path.exists():
        try:
            protocol_data = load_json(protocol_path)
            sim = protocol_data["simulation"]
            for phase in ("equilibration", "production"):
                settings = sim[phase]
                if settings["steps"] and settings["checkpoint_interval_steps"] > settings["steps"]: errors.append(f"{phase}.checkpoint_interval_steps exceeds phase steps")
                if settings["steps"] and settings["trajectory_interval_steps"] > settings["steps"]: errors.append(f"{phase}.trajectory_interval_steps exceeds phase steps")
                if settings["steps"] and settings["log_interval_steps"] > settings["steps"]: errors.append(f"{phase}.log_interval_steps exceeds phase steps")
        except (KeyError, ValueError, TypeError) as exc: errors.append(f"Invalid protocol semantics: {exc}")
    systems = [root / "systems" / system_id / "system.json"] if system_id else sorted((root / "systems").glob("*/system.json"))
    if system_id and not systems[0].exists():
        errors.append(f"Unknown system: {system_id}")
    for path in systems:
        errors += _validate(path, "system")
        if path.exists():
            try:
                system = load_json(path)
                for item in system.get("inputs", []):
                    source = (root / item["path"]).resolve()
                    if not source.is_relative_to(root):
                        errors.append(f"Input path escapes project: {item['path']}")
                        continue
                    if not source.is_file():
                        errors.append(f"Missing input: {source}")
                    elif sha256(source) != item.get("sha256"):
                        errors.append(f"Input checksum changed: {source}")
            except (KeyError, ValueError) as exc:
                errors.append(str(exc))
    run_parents = [root / "runs" / system_id] if system_id else [p for p in (root / "runs").glob("*") if p.is_dir()]
    for parent in run_parents:
        for manifest in sorted(parent.glob("*/run.json")):
            errors += _validate(manifest, "run")
            errors += _validate(manifest.parent / "config.resolved.json", "resolved-config")
            report = manifest.parent / "analysis/report.json"
            if report.exists(): errors += _validate(report, "analysis")
    return errors


def create_run(project: str | Path, system_id: str, protocol: str = "default", run_id: str | None = None) -> Path:
    root = Path(project).resolve()
    errors = validate_project(root, system_id, protocol)
    if errors:
        raise ValueError("Project validation failed:\n- " + "\n- ".join(errors))
    run_id = run_id or datetime.now().strftime("%Y%m%d-%H%M%S") + "-" + uuid.uuid4().hex[:8]
    if not run_id.replace("-", "").replace("_", "").isalnum(): raise ValueError("Invalid run id")
    run = root / "runs" / system_id / run_id
    run.mkdir(parents=True, exist_ok=False)
    for folder in ("logs", "build", "checkpoints", "trajectory", "analysis"):
        (run / folder).mkdir()
    cfg = {"system": load_json(root / "systems" / system_id / "system.json"), "protocol": load_json(root / "protocols" / f"{protocol}.json")}
    atomic_json(run / "config.resolved.json", cfg)
    atomic_json(run / "run.json", {"format_version": FORMAT_VERSION, "run_id": run_id, "system_id": system_id, "protocol_id": protocol, "created_at": now(), "updated_at": now(), "status": "created", "stages": {}, "resume_supported": False})
    return run


def update_run(run: Path, **updates: Any) -> dict[str, Any]:
    manifest = load_json(run / "run.json")
    manifest.update(updates, updated_at=now())
    atomic_json(run / "run.json", manifest)
    return manifest


def inspect_run(run: str | Path) -> dict[str, Any]:
    path = Path(run).resolve()
    manifest = load_json(path / "run.json")
    logs = {}
    for log in sorted((path / "logs").glob("*")):
        if log.is_file(): logs[log.name] = log.read_text(encoding="utf-8", errors="replace").splitlines()[-30:]
    return {"manifest": manifest, "log_tails": logs}


@contextmanager
def file_lock(path: Path, timeout: float = 120) -> Iterator[None]:
    """Portable exclusive-create lock. Stale locks require explicit manual review."""
    lock = path.with_suffix(path.suffix + ".lock")
    started = time.monotonic()
    fd = None
    while fd is None:
        try:
            fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
            os.write(fd, json.dumps({"pid": os.getpid(), "host": socket.gethostname(), "created_at": now()}).encode())
        except FileExistsError:
            if time.monotonic() - started > timeout:
                raise TimeoutError(f"Cache lock exists: {lock}; inspect owner before removing")
            time.sleep(.2)
    try:
        yield
    finally:
        os.close(fd)
        lock.unlink(missing_ok=True)


def cache_key(inputs: list[Path], config: dict[str, Any], tool_versions: dict[str, str], implementation: str, upstream: dict[str, str] | None = None) -> str:
    payload = {"inputs": {str(p): sha256(p) for p in sorted(inputs)}, "config": config, "tool_versions": tool_versions, "implementation": implementation, "upstream": upstream or {}}
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def doctor() -> dict[str, Any]:
    import importlib.util
    import sys
    commands = {name: shutil.which(name) for name in ("antechamber", "parmchk2", "tleap", "pdb4amber", "cpptraj", "MMPBSA.py")}
    packages = {name: importlib.util.find_spec(name) is not None for name in ("openmm", "pdbfixer", "parmed", "mdtraj", "ipywidgets", "jsonschema", "jupyterlab", "nbclient")}
    platforms: list[str] = []
    devices: dict[str, Any] = {}
    try:
        import openmm
        from openmm import unit
        platforms = [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())]
        for name in platforms:
            try:
                system = openmm.System(); system.addParticle(12.0)
                integrator = openmm.VerletIntegrator(1.0 * unit.femtoseconds)
                platform_obj = openmm.Platform.getPlatformByName(name)
                context = openmm.Context(system, integrator, platform_obj)
                properties = {}
                for prop in platform_obj.getPropertyNames():
                    try: properties[prop] = platform_obj.getPropertyValue(context, prop)
                    except Exception: pass
                devices[name] = {"available": True, "properties": properties}
                del context, integrator, system
            except Exception as exc:
                devices[name] = {"available": False, "error": str(exc).splitlines()[0]}
    except ImportError:
        pass
    return {"os": platform.platform(), "is_linux": sys.platform.startswith("linux"), "python": platform.python_version(), "supported_python": (3, 10) <= tuple(sys.version_info[:2]) < (3, 13), "ambertools": commands, "packages": packages, "openmm_platforms": platforms, "openmm_devices": devices}
