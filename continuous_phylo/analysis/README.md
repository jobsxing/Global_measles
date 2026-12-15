# Continuous phylogeography and global incidence

This directory contains two visualization workflows: a geographically annotated HIPSTR phylogeny and continuous-diffusion summaries aligned with global measles incidence. Related BEAST configurations are in `../xml/`.

## Code

| File | Purpose | Inputs | Outputs |
| --- | --- | --- | --- |
| `plot_HIPSTR_tree.py` | Read the HIPSTR tree with `baltic`, recover geographical state annotations and probabilities, and plot the dated phylogeny with regional colors. | `MeV_combine.discrete.HIPSTR.tree` | `MeV_combine.discrete.HIPSTR.phylogeny.pdf` and `.phylogeny.preview.png` |
| `velocity.ipynb` | Summarize posterior diffusion velocity and diffusion coefficient, overlay monthly global incidence, and scan lagged correlations over -24 to +24 months. | `geo.continuous.combined.resamp50000.log`; `case_status_pop_incidence_2011_2026_updated.csv` | Diffusion/incidence and cross-correlation figures, plus a correlation summary CSV |

## Run

From the repository root:

```sh
cd continuous_phylo/analysis
python plot_HIPSTR_tree.py
jupyter notebook velocity.ipynb
```
