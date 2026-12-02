"""Summary figures for presenting 06's results: the fungal calls map and what the calls rest on.
Usage: python -m mfg.figures.summary.make_figures OUT_DIR
"""

import argparse
from pathlib import Path

from mfg.figures.summary import fungal_calls, fungal_map
from mfg.figures.summary.common import Inputs


## === START: Entry point === ##
def main() -> None:
    """Draw every summary figure into OUT_DIR."""
    parser = argparse.ArgumentParser(description="Summary figures.")
    parser.add_argument("out_dir", type=Path)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    inputs = Inputs()
    fungal_map.plot(inputs, args.out_dir)
    fungal_calls.plot(inputs, args.out_dir)
    print(f"Summary figures complete -> {args.out_dir}", flush=True)


if __name__ == "__main__":
    main()
## === END: Entry point === ##
