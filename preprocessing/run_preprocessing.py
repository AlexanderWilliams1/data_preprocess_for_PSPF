#!/usr/bin/env python
"""Run one cohort using the final direct-top-3000 CoGAPS contract."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

PACKAGE_ROOT = Path(__file__).resolve().parent
if str(PACKAGE_ROOT) not in sys.path:
    sys.path.insert(0, str(PACKAGE_ROOT))

from cohorts.specs import SPECS, get_spec
from runner import run_cohort


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", required=True, choices=sorted(SPECS))
    parser.add_argument(
        "--config",
        type=Path,
        default=None,
        help="Optional JSON input-configuration path; default is project-root pipeline_config.json.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    result = run_cohort(get_spec(args.cohort), config_path=args.config)
    print(f"PREPROCESSING_COMPLETE: {result}")


if __name__ == "__main__":
    main()
