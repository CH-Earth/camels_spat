"""Generate metadata from catalogues built by the South America discharge workflow."""
from pathlib import Path
import runpy

if __name__ == "__main__":
    runpy.run_path(str(Path(__file__).resolve().parents[1] / "6_flow_data/south_america/metadata.py"), run_name="__main__")
