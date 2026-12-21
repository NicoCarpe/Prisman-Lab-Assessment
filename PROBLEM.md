# Take-home: CT-to-surface registration

*About 4 hours. Python recommended and any libraries are allowed. Full automation is not expected and a semi-automatic pipeline with your own solver is a complete answer. You can use 3D Slicer, ITK-SNAP, MeshLab or other free software to assist your registration. You may use any tools, including AI assistants, but please disclose what you used and for what.*

## Scenario

Before surgery, an organ was scanned with CT (`fixed_ct.nrrd`). Small spherical markers (fiducials) had been attached to it beforehand and show up bright in the CT.
During surgery, a 3D scanner captured the organ surface as a mesh (`moving.ply`) and some of the markers are visible on the mesh.

## Task

1. **Register.** Find the rigid transform `T` that maps points from the mesh (moving) into CT world coordinates (fixed). 
2. **Evaluate.** Before handing the result over for clinical review, estimate your registration error and justify the chosen metrics.

## Deliverables

- **Code** that, when run, writes:
  - `transform.txt`: the 4×4 matrix (4 lines of 4 numbers), with `p_ct = T @ [p_mesh, 1]`
  The code may read files you produced, such as manually picked points. Submit those files too, plus the code for any intermediate results it computed.
- **A short description** (1–2 pages): your approach and evaluation. 

## Files

```
data/fixed_ct.nrrd    CT volume (mm)
data/moving.ply       intra-operative surface mesh (mm)
```

Units are mm. CT world coordinates are `origin + spacing * (i, j, k)`, in LPS. 3D Slicer displays RAS, so check your conventions.
