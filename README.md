# NURBS Geometry Study

This repository contains MATLAB and Python code for building and visualizing a bent-pipe NURBS volume.

## Files

- `geometry_NURBS.m`: MATLAB entry script. It defines knot vectors, control points, weights, builds the NURBS object, and visualizes the control net and knot structure.
- `geometry_nurbs.py`: Python implementation of the same bent-pipe NURBS volume. It evaluates the volume directly and visualizes sampled geometry with Matplotlib.
- `NURBS_Tool/`: MATLAB NURBS utility functions used by `geometry_NURBS.m`.

## MATLAB Usage

Open MATLAB in this folder and run:

```matlab
geometry_NURBS
```

The script automatically adds `NURBS_Tool` to the MATLAB path.

## Python Usage

Install the required Python packages:

```powershell
pip install numpy matplotlib
```

Run:

```powershell
python geometry_nurbs.py
```

## Notes

- Generated caches, editor settings, PDFs, and Word documents are ignored by Git.
- The MATLAB and Python scripts are intended for learning and comparing NURBS volume construction workflows.
