# Analytic_Solutions_Spinning-Body-Hamilton-Jacobi

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24003469.svg)](https://doi.org/10.5281/zenodo.24003469)

Code for the computation of the analytic solutions to the nearly-equatorial motion of a test particle with precessing spin in Kerr spacetime. The solutions are valid up to linear order in the spin for eccentric and homoclinic orbits.
Companion repo of "Piovano" arXiv:2510.09597 (https://arxiv.org/abs/2510.09597 ) and "Piovano" arXiv:2603.04682 (https://arxiv.org/abs/2603.04682 ) 

Mathematica files
- ```AnalyticSpinOrbitsHamiltonJacobi.wl```: the package includes the analytic spin corrections to nearly equatorial periodic orbits, homoclinic orbits, and bound plunges.
- ```AnalyticSpinOrbitsHamiltonJacobiSpectral.wl```: the package includes the numerical spin corrections to nearly equatorial periodic orbits constructed via Fourier series
  
Mathematica files - "Periodic_homoclinic orbits" folder
- ```Spin_corrections_to_orbits_near_equatorial_motion.nb```: presents the functions available in the package ```AnalyticSpinOrbitsHamiltonJacobi.wl``` for periodic and homoclinic motion.
- ```Derivatives_geodesic_frequencies_wrt_orbital_elements.nb```: notebook with the derivatives of the geodesic frequencies on the equatorial plane wrt to the constants of motion, radial turning points, or (p,e)
  
Mathematica files - "Boud_plunges" folder
- ```Spin_corrections_to_orbits_near_equatorial_motion_Bound_Plunge.nb```: presents the functions available in the package ```AnalyticSpinOrbitsHamiltonJacobi.wl``` for bound plunges.
- ```Numerical_checks_solutions.nb```: includes consistency checks of the analytic trajectories, which are compared against the numerical solutions of the equations of motion in first-order form.
- ```Numerical_checks_partially_expanded_solutions.nb```: includes consistency checks of the partially expanded analytic trajectories.

Author:
- Gabriel Andres Piovano
