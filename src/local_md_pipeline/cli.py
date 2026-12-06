"""Command line interface."""
import argparse
import json
import shutil
import sys
from pathlib import Path

from .core import add_system, create_project, create_run, doctor, inspect_run, load_json, save_protocol, validate_project
from .workflow import analyze_run, build_run, simulate_run


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="mdpipe", description="Local AmberTools + OpenMM biomolecular workflow")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("init", help="Create a project"); p.add_argument("path"); p.add_argument("--name")
    p = sub.add_parser("add-system", help="Copy structure files into a project"); p.add_argument("project"); p.add_argument("id"); p.add_argument("--protein", required=True); p.add_argument("--ligand"); p.add_argument("--ligand-resname", default="LIG"); p.add_argument("--ligand-charge", type=int, default=0)
    p = sub.add_parser("systems", help="List systems"); p.add_argument("project")
    p = sub.add_parser("system", help="Show a system JSON manifest"); p.add_argument("project"); p.add_argument("id")
    p = sub.add_parser("validate", help="Validate project, checksums and JSON"); p.add_argument("project"); p.add_argument("--system"); p.add_argument("--protocol", default="default")
    p = sub.add_parser("protocol-save", help="Validate and save protocol JSON"); p.add_argument("project"); p.add_argument("json_file"); p.add_argument("--id")
    sub.add_parser("doctor", help="Inspect Python, AmberTools and OpenMM availability")
    p = sub.add_parser("run", help="Create an isolated run"); p.add_argument("project"); p.add_argument("system"); p.add_argument("--protocol", default="default"); p.add_argument("--id")
    p = sub.add_parser("build", help="Build AMBER files for a run"); p.add_argument("run")
    p = sub.add_parser("simulate", help="Run or continue a bounded simulation chunk"); p.add_argument("run"); p.add_argument("--steps", type=int, help="maximum steps this invocation")
    p = sub.add_parser("resume", help="Continue an incomplete run"); p.add_argument("run"); p.add_argument("--steps", type=int)
    p = sub.add_parser("analyze", help="Analyze trajectory segments"); p.add_argument("run")
    p = sub.add_parser("status", help="Show run manifest"); p.add_argument("run")
    p = sub.add_parser("cache-clear", help="Clear preparation cache only"); p.add_argument("project")
    args = parser.parse_args(argv)
    try:
        if args.command == "init": print(create_project(args.path, args.name))
        elif args.command == "add-system": print(add_system(args.project, args.id, args.protein, args.ligand, args.ligand_resname, args.ligand_charge))
        elif args.command == "systems":
            for f in sorted((Path(args.project) / "systems").glob("*/system.json")): print(f.parent.name)
        elif args.command == "system": print((Path(args.project) / "systems" / args.id / "system.json").read_text())
        elif args.command == "protocol-save": print(save_protocol(args.project, load_json(Path(args.json_file)), args.id))
        elif args.command == "validate":
            errors = validate_project(args.project, args.system, args.protocol)
            print("Valid" if not errors else "\n".join(f"ERROR: {e}" for e in errors)); return int(bool(errors))
        elif args.command == "doctor": print(json.dumps(doctor(), indent=2))
        elif args.command == "run": print(create_run(args.project, args.system, args.protocol, args.id))
        elif args.command == "build": print(json.dumps(build_run(Path(args.run)), indent=2))
        elif args.command in ("simulate", "resume"): print(json.dumps(simulate_run(Path(args.run), args.steps), indent=2))
        elif args.command == "analyze": print(json.dumps(analyze_run(Path(args.run)), indent=2))
        elif args.command == "status": print(json.dumps(inspect_run(args.run), indent=2, ensure_ascii=False))
        elif args.command == "cache-clear":
            target = Path(args.project).resolve() / ".mdpipe" / "cache"
            if target.exists(): shutil.rmtree(target)
            target.mkdir(parents=True, exist_ok=True); print(f"Cleared {target}")
    except (ValueError, FileNotFoundError, FileExistsError, RuntimeError, TimeoutError) as exc:
        print(f"mdpipe: error: {exc}", file=sys.stderr); return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
