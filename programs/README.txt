Programs for "Sharp quantum energy inequalities for free massless fields: stationary worldlines and Lorentzian sampling"
(Arhan Canli, Quantavane), version 1.1
https://github.com/arhancanli/quantavane-sharp-energy-inequalities

Python 3.9 or newer with numpy, scipy and python-flint (python3 -m pip install numpy scipy python-flint). Run them inside this folder.
The last line is RESULT ALL CHECKS PASSED, or RESULT CHECKS FAILED and an exit code different from zero.
./run_and_check.sh COMMAND runs a program and fails unless this line is in the output and no check failed.
Each program contains controls: wrong statements that it has to reject.

1. python3 symbol_exact.py
   Exact rational arithmetic. The commutator matrices (scalar field and electromagnetic field) and the constants c_0 of Lemma 5, compared
   with the Taylor series of the worldline at 125 integer points. All entries are polynomials of degree at most four, so this proves them.
   Controls: a wrong coefficient for each field.
2. python3 density_table.py
   Table 1: lower and upper bounds for rho_* (discretisation error bounded, rounding errors not enclosed), the best earlier bound, the
   Fulling-Rindler vacuum; the 3 x 3 matrices D_+ and D_- against the 6 x 6 matrix; a straight line and uniform acceleration in rotating
   tetrads; the four values printed by X. Wang. Control: the matrix C(E) without its constant term.
3. python3 check_construction.py
   Floating point tests, not proofs, for the scalar field. The construction of Section 4 for finitely many modes with random coefficients;
   Lemma 5 by integration along a line in the complex plane; reality, symmetry and invariance of the kernel N_beta at one frequency;
   the pair of modes of Appendix A for one worldline. Controls: a spectral matrix that is too small, and a wrong sign in N_beta.
4. python3 constants.py
   The numbers X_n for n = 0, 1, 2, 3 from the formula (floating point) and from finitely many modes. Test: X_1 = 1/6. Control: a wrong m.
5. python3 modes_exact.py
   Lower bounds for X_1, X_2, X_3 in ball arithmetic (python-flint). Control: a bound that 16 modes cannot give.
6. python3 double_null.py
   The constant of Theorem 3 from the formula and from finitely many modes (floating point). Control: a wrong sign.
7. python3 certificates.py                                                             (new in version 1.1)
   Floating point test for the proof of Theorem 10, n = 2 and 3, on a grid with a smooth cut-off at large frequencies: the minimiser B_* of
   the dual problem gives X_n/4; the operators B_j are admissible; c(B_j; f) tends to X_n/4 for growing j, and c(B_j; f theta_R^2) tends to
   c(B_j; f) for growing R. Controls: B = 0, a missing term, and the wrong sign of the frequencies.
8. python3 attainment_em.py                                                            (new in version 1.1)
   Floating point test for Lemma 13 (Theorem 12) and the electromagnetic field, four motions: equations (6) and (8) agree; the two-form
   U belonging to a zero of C(E) vanishes on the worldline but not elsewhere; the residue on the horizon has the form used in the proof.
   Controls: a wrong sign in equation (8), and a polynomial of too low degree.
