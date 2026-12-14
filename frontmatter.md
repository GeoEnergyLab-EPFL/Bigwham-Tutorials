<h1 style="text-align: center;" class="ignore-toc"> BigWham Tutorials</h1>
<h3 style="text-align: center;" class="ignore-toc"> Brice Lecampion</h3>


# Welcome

This jupyter book provides tutorials & a number of examples for the solution of fracture problems in quasi-static elasticity using the collocation boundary element library BigWham.


```{important}
These tutorials use `bigwham4py` 2.0 (BigWham, branch `dev` until its release). Version 2.0 changed the sign of the displacement discontinuity: $\Delta u = u^+ - u^-$, positive in opening, for every kernel. See [Conventions](conventions.md) before porting a script written for BigWham 1.x.
```

## Introduction 

This book is organized in the following parts.

1. Starting with BigWham: first steps, solvers and preconditioners, crack tips and stress intensity factors, the `BEMatrix` object, meshes
2. Cracks and dislocations in an infinite medium, in 2D, in 3D and with axisymmetry
3. Cracks in a half space
4. Bodies with a boundary (`ElasticSystem`)
5. Performance of the hierarchical matrices

Every example compares the numerical solution with a reference (closed-form solution, published result or converged solution) and states the error. [Installing](install.md) explains how to install `bigwham4py` and run the notebooks.

## Citing

If you find these tutorials useful for your  work, please consider citing them using the following Zenodo DOI:

[![DOI](https://zenodo.org/badge/758603082.svg)](https://doi.org/10.5281/zenodo.14906710)


```
@software{Lecampion_BigWham_Tutorials_2025,
author = {Lecampion, Brice},
title = {{BigWham Tutorials}},
month = feb,
version = {0.1.0},
doi = {10.5281/zenodo.14906711},
url = {https://geoenergylab-epfl.github.io/Bigwham-Tutorials/},
year = {2025}
}
```
