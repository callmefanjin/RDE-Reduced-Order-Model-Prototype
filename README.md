# RDE Reduced-Order Model Prototype

This Python prototype combines a one-dimensional Zeldovich–von Neumann–Döring (ZND) calculation with a two-dimensional method of characteristics for the unwrapped flow in a rotating detonation combustor. The ZND endpoint supplies the post-detonation state, and variable-specific-heat Prandtl–Meyer expansion supplies the characteristic inlet states. The outer iteration adjusts the injection velocity and the Mach number upstream of the oblique shock to match the refill-onset pressure and close the periodic flow solution.

## 92 mm detonation-height case

The reduced-order model converged to an injection velocity of 345.1 m/s. The comparison shows the inlet wall pressure, outlet total pressure, and outlet total temperature against URANS curves digitized from Figs. 8 and 9 of Sousa et al. The outlet profiles start at the slip-line intersection and end upstream of the oblique shock. [Sousa et al.](https://doi.org/10.1016/j.apm.2017.07.019)

![Inlet wall pressure, outlet total pressure, and outlet total temperature for the 92 mm case](comparison_92mm.png)

The example uses the Li et al. hydrogen oxidation mechanism. The mechanism file is an external input. [Li et al.](https://doi.org/10.1002/kin.20026)
