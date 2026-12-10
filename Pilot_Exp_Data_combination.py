import ROOT
import numpy as np
from pathlib import Path
import subprocess




filePath = Path("/home/nick/PhD/KDK+/Pilot_exp/")
files = [p for p in sorted(filePath.rglob("*_sorted_coinc.root")) if p.is_file() and "cal" not in p.name]


subprocess.run(["hadd", "-f", "Pilot_exp_total_data.root", *files], check = True)
# for f in files:
