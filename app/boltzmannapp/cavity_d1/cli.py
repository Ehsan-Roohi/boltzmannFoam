"""Command line for the optional GPU cavity application."""

import argparse
import os
from pathlib import Path
import subprocess
import sys


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="boltzmannRun cavity-d1",
        description="Experimental hard-sphere D1 benchmark with a sine-squared lid.",
    )
    parser.add_argument(
        "--case",
        required=True,
        type=Path,
        help="fresh output directory, or an existing solution with --verify",
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help="check the existing case on CPU without rerunning the solver",
    )
    parser.add_argument(
        "--checkpoint", action="store_true", help="save one rolling distribution file (1.8 GB)"
    )
    parser.add_argument(
        "--restart", type=Path, help="start a new case from a D1 checkpoint, with empty mixing history"
    )
    args = parser.parse_args(argv)
    if args.verify and (args.restart or args.checkpoint):
        parser.error("--verify only reads the solution")
    if args.restart and not args.restart.is_file():
        parser.error("missing checkpoint")
    case = args.case.resolve()
    if not args.verify and case.exists():
        parser.error("output already exists, use a new directory or --verify")
    try:
        if not args.verify:
            # Use the CUDA environment only in this child. The normal installer
            # and all other methods keep their current Python and CPU requirements.
            python = os.environ.get("BOLTZMANN_CUDA_PYTHON") or sys.executable
            cmd = [python, "-u", "-m", "boltzmannapp.cavity_d1.cuda_run", str(case)]
            if args.checkpoint:
                cmd.append("--checkpoint")
            if args.restart:
                cmd.extend(["--restart", str(args.restart.resolve())])
            env = os.environ.copy()
            app = str(Path(__file__).resolve().parents[2])
            env["PYTHONPATH"] = os.pathsep.join(filter(None, (app, env.get("PYTHONPATH"))))
            env.setdefault("PYTORCH_ALLOC_CONF", "expandable_segments:True")
            rc = subprocess.call(cmd, env=env)
            if rc:
                return rc
        from .results import check, export_case

        summary = check(case)
        if not args.verify:
            export_case(case)
            print("Open in ParaView:", case / "foam" / "D1.foam")
            import json

            (case / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
        for key, scores in summary["heat_flux_pct"].items():
            print(
                f"{key}: upper strip {scores['lid']:.6f}%, whole domain {scores['all']:.6f}%, nearest row {scores['last']:.6f}%"
            )
        print(f"Wall energy imbalance: {summary['wall_energy_pct']:.6f}%")
        if not summary["passed"]:
            print("D1 tolerance check failed.", file=sys.stderr)
            return 1
        print("D1 checks passed.")
        return 0
    except (OSError, ValueError, KeyError, IndexError, RuntimeError) as exc:
        parser.error(str(exc))
