"""Prepare EUReCA building footprints for a supplied or hand-drawn district."""
import argparse
import sys
from pathlib import Path

from .arguments import add_source_options


def main(argv=None):
    command = argparse.ArgumentParser(description=__doc__)
    add_source_options(command)
    command.add_argument("--output", type=Path, default=Path("district.geojson"), help="new city model file")
    args = command.parse_args(argv)
    from .workflow import prepare

    try:
        prepare(args)
    except (ValueError, OSError, RuntimeError) as error:
        command.exit(1, f"Preprocessing failed: {error}\n")
    except KeyboardInterrupt:
        sys.exit("Boundary preparation cancelled.")


if __name__ == "__main__":
    main()
