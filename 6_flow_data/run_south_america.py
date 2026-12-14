"""Run the migrated South America discharge workflow from any directory."""
from pathlib import Path
import argparse
import subprocess
import sys

BASE = Path(__file__).resolve().parent / "south_america"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["check", "rebuild", "metadata", "stations"])
    args, rest = parser.parse_known_args()
    script = BASE / {
        "metadata": "metadata.py", "stations": "station_data.py",
        "check": "rebuild/rebuild.py", "rebuild": "rebuild/rebuild.py",
    }[args.command]
    flags = ["--check"] if args.command == "check" else []
    subprocess.run([sys.executable, "-B", str(script), *flags, *rest], check=True)


if __name__ == "__main__":
    main()
