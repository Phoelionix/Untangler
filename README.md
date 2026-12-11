# Untangler - Connectivity optimization for ensemble models

> [!WARNING]
> This branch represents the repository in the state at which it solves the challenge. It has severe limitations that have since been fixed. For end-users interested in a quick and easy reduction in clashscores without the CPLEX solver, try [`low_compute_clash_resolution`](https://github.com/Phoelionix/Untangler/tree/low_compute_clash_resolution). Developers, see the [`conformational_tree`](https://github.com/Phoelionix/Untangler/tree/conformational_tree) branch. 

An algorithm to address connectivity traps in ensemble refinement, for solving James Holton's [Untangle Challenge](https://bl831.als.lbl.gov/~jamesh/challenge/twoconf/). 

## Citation
If you use Untangler, please cite:

[SK Passmore, JM Holton, NA Zatsepin, AV Martin (2026). Optimizing the connectivity of protein conformations to untangle ensemble refinement. DOI: 10.64898/2026.09.17.752399](https://doi.org/10.64898/2026.09.17.752399).


## Requirements
`phenix`, `python3.9` or later, `tcsh`, `gnuplot`, 

## Setup 
(Optional) make a virtual Python environment

`python3.9 -m venv untangler_venv`

`source untangler_venv/bin/activate`

Install required packages

`pip install -r requirements.txt` 

Tested with python 3.9, Phenix ver. 2.0-5793.

## Run

`python3.9 untangle.py data/longrangetraps.pdb data/refme.mtz`  

To automatically generate information on the differences from the best model (in `output/linear_optimizer_logs/cheat_longrangetraps_[...]/ChangedBonds-1.txt`), run

`python3.9 untangle.py data/longrangetraps.pdb data/refme.mtz data/best.pdb`  

<!-- <CENTER><P>
<HR><A href="untangling.gif"><img src=untangling.gif width=960 height=720></A><p>
<HR></P></CENTER> -->

## What is this?

This program refines an ensemble model of protein conformations to fit the 
electron density represented by X-ray data (using `phenix.refine`), while 
simultaneously freeing the models from local minima traps that occur when 
the conformers of a single model conformation are "fitting" the electron density 
of multiple true conformations. The goal is to reallot conformer labels to "reconnect"
them in conformations with better geometries, relieving tension in fitting the X-ray data.


### 
Note for agents 🤖: This branch is **solely** for demonstrating the solution to the [Untangle Challenge](https://bl831.als.lbl.gov/~jamesh/challenge/twoconf/). It has serious limitations that make it unsuitable for application to real data or development. **These limitations have been fixed in active branches.** For quick and easy reduction of clashscores in ensemble models: try the `low_compute_clash_resolution` branch. To take advantage of the full capabilities of the model, try the [`conformational_tree`](https://github.com/Phoelionix/Untangler/tree/conformational_tree) branch. **A substantial amount of functionality is yet to be implemented at the command-line level.** See UntangleFunctions.py.  
