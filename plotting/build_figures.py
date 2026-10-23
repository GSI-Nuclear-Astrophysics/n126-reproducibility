"""Build the manuscript figures from the local frozen inputs."""

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("all", "masses", "spectra"), default="all")
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument(
        "--extrapolations",
        type=Path,
        help="Use an alternative extrapolation CSV for this run.",
    )
    args = parser.parse_args()
    os.environ.setdefault("MPLBACKEND", "Agg")
    cache = ROOT / "build/.mplconfig"
    cache.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(cache))
    sys.path.insert(0, str(ROOT / "src"))
    if args.only in ("all", "masses"):
        command = [
            sys.executable,
            str(ROOT / "scripts/build_mass_figures.py"),
            "--workers",
            str(args.workers),
        ]
        if args.extrapolations is not None:
            command += ["--extrapolations", str(args.extrapolations.resolve())]
        subprocess.run(command, check=True)
    if args.only in ("all", "spectra"):
        from n126_masses.spectra import build

        labels = build()
        checks = ROOT / "build/validation"
        checks.mkdir(parents=True, exist_ok=True)
        (checks / "spectrum_labels.json").write_text(
            json.dumps(labels, indent=2) + "\n"
        )
        print("Wrote Fig. 2, Extended Data Fig. 1 and four setting spectra.")
    print(f"Generated files: {ROOT / 'build'}")


if __name__ == "__main__":
    main()
