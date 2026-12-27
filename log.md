# Log

26 December 2026, times US Eastern.

- **10:04** Question. A Monte Carlo estimator of the dynamic current vertex of a four-copper plaquette needs an exact reference on a doped cluster with a realistic bath. The dipole operator is diagonal in the occupation basis, so its response needs one Lanczos run per state.
- **10:05** `small.py` at U = 0 gives R = 1 to 10⁻⁹ in its first version, which summed over all pairs of poles in closed form. That sum was too slow at 400 K.
- **10:14** The frequency sum is now done over 4000 frequencies, with one pole per momentum summed in closed form. R = 1 at U = 0 holds to 7×10⁻⁶ at 200 K, where D is only 2×10⁻⁴, and to 10⁻⁶ above. The error of B is 1.5×10⁻⁹ in absolute terms.
- **By 10:23** `small.py` with U: R = 0.155 at 200 K. ⟨N⟩ and Z agree with the reference file of PC-90832 to 10⁻¹².
- **10:37** Second operator P′ added, with the bath orbitals displaced. With the bath at the centre, P does not act on the levels near zero energy, and their slow motion is not tested.
- **10:37** Ground-state runs for the labels 0.15 and 0.26. The energies agree with those published in PC-90832, −50.811570 and −47.887344 eV. 90 and 120 Lanczos steps give the same digits of D and D′; B was computed with 120 steps only.
- **12:04** `zero.py 0.26 18` finished.
- **12:17** An independent review rebuilt the small case with its own program (B to 2×10⁻⁶, the rest to all digits) and `zero.py` with 8 orbitals. It found two faults: a wrong general statement that published plaquette conductivities neglect vertex corrections, and a comparison of temperatures at different frequencies. Both are corrected. It did not recompute the 16-orbital values of D, B and D′.
- **12:21** A second review found broken formulas in the issue text and an overstated precision of D′. Corrected. Its indirect checks of the 16-orbital run (levels, site occupation, ground-state energy) agree with the public solution of PC-90832.
- **12:24** A third review confirmed the formulas, the tables and the 8-orbital ground state with its own program. It asked for three text corrections (B is not an average over states; the step number was varied for D and D′ only; one wrong time in this log). Corrected.
- **27 December, 10:36** A fourth review computed the 8-orbital thermal case with its own program in a momentum basis (B to 3×10⁻⁶, the rest to all printed digits) and D and D′ of the 16-orbital ground state for the label 0.15 (D to 10⁻⁴, D′ to 0.15% with a larger residual). It did not check B with 16 orbitals or the label 0.26. Two wording corrections and formulas that GitHub would have garbled.
- **Not tried.** Any thermal calculation of the full model. Point-group symmetry, which `impurity.py` does not use. A Monte Carlo solver.
