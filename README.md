# RDE Reduced-Order Model Prototype

This Python prototype combines a one-dimensional Zeldovich–von Neumann–Döring (ZND) calculation with a two-dimensional method of characteristics for the unwrapped flow in a rotating detonation combustor. The ZND endpoint supplies the post-detonation state, and variable-specific-heat Prandtl–Meyer expansion supplies the characteristic inlet states. The outer iteration adjusts the injection velocity and the Mach number upstream of the oblique shock to match the refill-onset pressure and close the periodic flow solution.

## 92 mm detonation-height case

This example uses the Ó Conaire et al. hydrogen oxidation mechanism from the University of Galway's Hydrogen (2004) release. The Cantera mechanism file is an external input. [Mechanism paper](https://doi.org/10.1002/kin.20036) · [Mechanism archive](https://nuigalway.ie/combustionchemistrycentre/mechanismdownloads/)

The periodic solution converged to an injection velocity of 351.2 m/s and a refill-onset phase of 0.444. The figure compares the inlet wall pressure, outlet total pressure, and outlet total temperature with the digitized URANS curves from Figs. 8 and 9 of Sousa et al. The outlet profiles run from the slip-line intersection to the upstream side of the oblique shock. [Sousa et al.](https://doi.org/10.1016/j.apm.2017.07.019)

![Ó Conaire reduced-order model and Sousa URANS results for the 92 mm case](comparison_92mm.png)

The converged fresh-gas static temperature is 285.6 K, below the 300 K lower bound of the mechanism's fresh-gas thermodynamic fits.

## Theory and solver notes

Start with the annotated wave diagram and solver flowchart to see how the ZND solution, triple-point matching, and method of characteristics fit into the periodic calculation.

The notes then work through the Rankine–Hugoniot jump, the steady reacting Euler equations, Prandtl–Meyer expansion with variable specific heats, and the ZND reaction zone. They also discuss Sousa et al.’s assumptions for the refill interface and slip line and lay out the governing equations for a two-phase extension.

**[Read the theory and solver notes](docs/RDE_solvers.md)**
