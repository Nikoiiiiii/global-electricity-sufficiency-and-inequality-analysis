"""Run each plot independently, keeping Matplotlib style changes local to each process."""
import argparse
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SCRIPTS = ["figure1", "figure2", "figure3", "figure4", "si1", "si3", "si4", "si5", "si6"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", nargs="+", choices=SCRIPTS, default=SCRIPTS)
    parser.add_argument("--boundaries", help="GDL V4 .shp or GeoPackage")
    parser.add_argument("--raster", help="EC2015.tif (kWh)")
    args = parser.parse_args()
    for i, name in enumerate(args.only, 1):
        print(f"[{i}/{len(args.only)}] {name}", flush=True)
        extra = []
        if name == "si1":
            if not args.raster:
                print("Skipping SI1. Supply --raster for the original grid.", flush=True)
                continue
            extra = [args.raster]
        if name == "figure1":
            if args.boundaries:
                extra = ["--boundaries",args.boundaries]
            else:
                print("Drawing D–F only. Supply --boundaries to include maps.", flush=True)
        subprocess.run([sys.executable, str(HERE / (name+".py")), *extra], check=True)


if __name__ == "__main__":
    main()
