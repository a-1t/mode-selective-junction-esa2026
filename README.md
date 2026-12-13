# Mode-selective optical junction with a lossy cladding

Code and data for the ESA 2026 project (UE24EC342AB4).

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/<your-username>/mode-selective-junction-esa2026/blob/main/ESA_mode_selective_junction_code.ipynb)

## Contents
| Path | Description |
|---|---|
| `ESA_mode_selective_junction_code.ipynb` | Reproduces every figure and table in the report |
| `sim_fdtd.py` | Meep FDTD of the full device (lossy filter + stepped 1° Y-junction) |
| `sim_ystep.py` | Meep FDTD of the Y-junction alone (stepped arms, mirror symmetry) |
| `results/` | Saved FDTD results (`.npz`) |
| `figures/` | Figures used in the report |

## How to run
- **Part A (mode matching):** runs directly in Colab or Jupyter (NumPy, SciPy, Matplotlib), about 10–15 min.
- **Part B (FDTD):** by default it loads the saved results from `results/`. Set `RUN_FDTD = True` to rerun with Meep (several hours).

## Note
AI assistance was used in developing and debugging this code.
