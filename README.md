# Conservative RK-BUG integrator for the Vlasov--Poisson equations

MATLAB implementation of the standard and conservative Runge--Kutta
Basis-Update & Galerkin (RK-BUG) integrators for the 1D1V Vlasov--Poisson
equations.

This code supports the paper:

Fabio Nobile and Sébastien Riffaud,
*High-Order BUG Dynamical Low-Rank Integrators Based on Explicit Runge--Kutta
Methods*, Journal of Scientific Computing **107**, 102 (2026),
[doi:10.1007/s10915-026-03317-5](https://doi.org/10.1007/s10915-026-03317-5).

If you use this code, please cite the article above. The code implements the
two-stream instability experiment from Section 4.4 and compares full-order
Runge--Kutta, RK-BUG (Algorithm 2), and conservative RK-BUG (Algorithm 3).

## Contents

- `main.m` runs the two-stream experiment and produces the figures.
- `setup.m` builds the test problem, time grid, and discrete data.
- `vlasov_poisson.m` evaluates the semi-discrete right-hand side.
- `poisson_field.m` computes the electric field by FFT.
- `sbp_upwind_operators.m` constructs the periodic and SBP(2,1) operators.
- `rk.m` computes the full-order Runge--Kutta solution.
- `rk_bug.m` computes the fixed-rank RK-BUG solution (Algorithm 2).
- `rk_bug_cons.m` computes the conservative RK-BUG solution (Algorithm 3).
- `augmented_bases.m` constructs the augmented RK-BUG bases.
- `truncate.m` compresses a low-rank factorization to a prescribed rank.
- `butcher_tableaux.m` returns the Runge--Kutta coefficients.
- `invariants.m` evaluates the total mass and momentum of a distribution function.
- `int_x.m` and `int_v.m` apply the SBP quadrature rules.

## Requirements

- MATLAB R2019b or newer (the code uses `arguments` blocks).
- No additional MATLAB toolboxes.

## Quick start

1. Open MATLAB and add the repository folder to the path.
2. Edit the parameters in 'main.m' if needed:
   - `scheme` for the Runge--Kutta method,
   - `dt` for the time-step size,
   - `rank` for the fixed rank used by RK-BUG.
3. Run `main.m`.

The script plots the final conservative RK-BUG solution, the relative mass
error, and the absolute momentum error.

Supported schemes are `midpoint`, `heun`, `heun3`, `ssp33`, and `rk4`.

## Reproducibility notes

This implementation contains two modifications compared to the numerical
experiment described in the article:

1. The SBP operator in `x` uses the second-order stencil

   ```text
   (D+ f)_i = (-3*f_i + 4*f_(i+1) - f_(i+2))/(2*dx),
   D- = -(D+)'.
   ```

   The stencil described in Appendix B is only first-order accurate.

2. The smooth velocity window used in the published experiment is no longer
   necessary and has been removed. The numerical results may therefore
   differ slightly from the published figures.

## Author

Sébastien Riffaud

## License

MIT License. Copyright (c) 2026 Sébastien Riffaud. See the `LICENSE` file for details.
