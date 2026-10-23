"""Refresh figure inputs from the final setting folders; optionally recrop spectra."""

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from n126_masses.setting_inputs import prepare


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--settings-root", type=Path, default=ROOT.parent / "settings")
    parser.add_argument("--mass-root", type=Path, help="Use recalculated calibration exports.")
    parser.add_argument(
        "--source-spectrum",
        type=Path,
        help="Processed frequency/amplitude NPZ; required only to create or change the spectral cuts.",
    )
    args = parser.parse_args()
    print(json.dumps(prepare(args.settings_root, args.source_spectrum, args.mass_root), indent=2))


if __name__ == "__main__":
    main()
