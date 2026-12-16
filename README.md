# Optimal Input Location for Modal Identification

Code for the paper published in *Procedia Engineering* (2017).
**DOI:** [https://doi.org/10.1016/j.proeng.2017.09.228](https://doi.org/10.1016/j.proeng.2017.09.228)

> ## 📌 Please cite this work
> **If you use this code, in whole or in part, please cite the paper below.**
> Citing it is how the authors get credit for making the code freely available.
>
> Jana, D., Prajapat, K., Mukhopadhyay, S., & Ray Chaudhuri, S. (2017). Optimal Input Location for Modal Identification. *Procedia Engineering*, 199, 990–995. https://doi.org/10.1016/j.proeng.2017.09.228

```bibtex
@article{jana2017optimal,
  title   = {Optimal Input Location for Modal Identification},
  author  = {Jana, Debasish and Prajapat, Kanta and Mukhopadhyay, Suparno and Ray Chaudhuri, Samit},
  journal = {Procedia Engineering},
  volume  = {199},
  pages   = {990--995},
  year    = {2017},
  doi     = {10.1016/j.proeng.2017.09.228}
}
```

GitHub's **"Cite this repository"** button (right sidebar) gives the same citation in APA and BibTeX formats.

## Overview

Conference paper (X International Conference on Structural Dynamics, EURODYN 2017) on choosing **input (excitation) locations** for experimental modal analysis:

- optimal input locations maximize the T-norm of the **Fisher information matrix** and can differ from mode to mode;
- numerical studies on a shear building and a truss, with modal identification by the eigensystem realization algorithm (ERA) over repeated noisy simulations;
- a damage-localization study (damage-locating vectors) shows that non-optimally located inputs can lead to erroneous damage localization.

## Repository structure

| Folder | What it contains |
|---|---|
| `1_shear_building/` | Shear-building model, response calculation, ERA identification (including 100-trial simulations), Fisher-information study, and damage-locating-vector analysis |
| `2_truss/` | Truss model (various boundary conditions), Fisher information, ERA identification |

All code is MATLAB.

## Requirements

- MATLAB

## Data

No measured data are needed; responses are simulated by the scripts. `1_shear_building/BernalModeCombined/DLV_final.m` reads an Excel sheet of identified results (`ForceAllDof.xlsx`) written from the simulations.

The measured laboratory truss data (raw acceleration records, processed results and a sketch of the setup) are archived on Zenodo:

> **Dataset DOI: [10.5281/zenodo.25267731](https://doi.org/10.5281/zenodo.25267731)**

If you use the data, please cite both the paper and the dataset.

## Third-party code

- `optrealms.m` converts complex mode shapes to their most-real form. It is a 25-line utility signed only "HL, 2010" whose source we could not trace, so it is not redistributed here. The ERA identification scripts call it; please contact the authors for a copy.

## Notes

This is research code released as it was used for the paper. It has been organized, but not rewritten. The damage-locating-vector analysis follows the method of D. Bernal. Some plotting scripts load intermediate results (`HH_Fisher.mat`, `Version2.mat`) whose `save` lines are commented out in the analysis scripts. The damage-localization study on the laboratory truss is not included: it needs the experimental measurements (on Zenodo, see Data) and finite-element routines from a textbook (P. I. Kattan, *MATLAB Guide to Finite Elements*).

## License

Released under the [MIT License](LICENSE). **If you use this code, please cite the paper above.**

## Contact

Debasish Jana: debasish.jana@colostate.edu
