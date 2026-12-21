# CT-to-surface rigid registration

This repository answers the task in [PROBLEM.md](PROBLEM.md): find the rigid transform that maps the intra-operative
surface mesh into the pre-operative CT, and estimate the registration error.

![The registration, from the two separate scans to the final alignment](presentation/pipeline.gif)

## Running

Needs Linux or WSL with Python 3.

```bash
bash run.sh
```

The first run creates a virtual environment in `.venv` and installs `requirements.txt`. The script then registers
the mesh to the CT and evaluates the result, with no manual input, writing everything to `output/`. Every
setting (file paths, HU thresholds, tolerances, ICP limits) is in `configs/config.json`.

## Where to find things

- **Results:** `output/`. `transform.txt` holds the 4×4 matrix (`p_ct = T @ [p_mesh, 1]`), `evaluation.txt` the
  error at each fiducial, and two PNGs show the error map and a CT overlay.
- **Paper:** [report/report.pdf](report/report.pdf), the write-up of the approach and evaluation.
- **Presentation:** `presentation/index.html`, an interactive walkthrough of the pipeline. Open it in a browser;
  it works offline.

## Repository layout

```
PROBLEM.md                  original task
run.sh                      register and evaluate (writes output/)
configs/config.json         paths and parameters
requirements.txt            Python dependencies
data/                       input CT and mesh
scripts/
  register.py               runs the registration, writes output/transform.txt
  evaluate.py               error at the fiducials, writes output/evaluation.txt and figures
  registration/
    load_data.py            CT (NRRD) and mesh (PLY) readers
    find_markers.py         fiducial centres in the CT and on the mesh
    match_markers.py        constrained clique matching and SVD fit
    refine_pose.py          CT surface extraction and ICP
  visualization/
    visualize.py            evaluation figures
    report_figures.py       figure for the paper
    export_presentation.py  data for the presentation
output/                     transform, evaluation and figures
report/
  report.tex, report.pdf    paper source and PDF
  report.sh                 rebuilds the paper's figure (and the PDF, if latexmk is installed)
  figures/                  the paper's figure
presentation/
  index.html                interactive walkthrough
  present.sh                rebuilds its data (data.js and the CT slice images)
  pipeline.gif              animation shown above
```

## AI use

AI tools were used to help create the figure, presentation, and report code. It was also used for a summarization of scipy and skimage documentation.
