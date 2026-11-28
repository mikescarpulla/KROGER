# Solvers of the KROGER2 equilibrium and full-quench problems

## E_F alone (methods 1 and 2, and the full quench)

The charge balance Q(E_F) is strictly decreasing in E_F for every KROGER option (defects, fixed defects, Fermi–Dirac and localized carriers, site blocking), so it has one root. That root always lies in [E_v − 3 eV, E_c + 3 eV]; the bracket is widened automatically if not. The regions where Q looks flat are a scale effect: Q spans ~40 decades, while its relative slope is ~1/kT everywhere.

`EF_solver_flag = 'bracketed_newton'` (the default) solves r = ln(positive charge) − ln(negative charge) = 0 with Newton steps. Any step that leaves the current bracket is replaced by bisection, so convergence is guaranteed from any starting point. It takes 3–10 evaluations per temperature with no grid search. `'grid_fzero'` keeps the original grid search + `fzero`.

The same solver is used in `KROGER.FQ (core/+KROGER/FQ.m)`, where the grid was repeated at every temperature. On the Ga₂O₃ Varley database with 9 temperatures, the full quench drops from 35 s to 0.65 s. E_F agrees with the old solver to 10⁻¹⁴ eV and concentrations to 10⁻¹². For methods 1 and 2, E_F agrees to 3·10⁻¹² eV, including fixed defects with site blocking. The outputs `newton_iterations` (equilibrium) and `EF_iterations` (full quench) give the evaluations per T.

# Fixed-composition equilibrium (`search_method_flag = 'Newton'`, now the default)

`KROGER.EQ (core/+KROGER/EQ.m)` can now solve problems in which the **composition** is specified instead of (some of) the chemical potentials, with a Newton method that converges in a few iterations per temperature. It covers both cases:

1. **Fixed element totals** (the existing `fixed_conc_flag` / `fixed_conc_values` inputs, methods 3 and 4). The old particle-swarm and `fminsearch` searches still work. `search_method_flag = 'Newton'` replaces them for these problems.
2. **Host composition** (new). You give the deviation from stoichiometry as linear combinations of element totals, for example [O] − 1.5·[Ga] in Ga₂O₃ or [Te] − [Cd] in CdTe.

Nothing new is written into `conditions` or `defects`. The constraint matrix and the targets are local working variables inside the solver.

## Inputs

```matlab
conditions.search_method_flag = 'Newton';    % default when the field is absent

% (a) fixed element totals, as before
conditions.fixed_conc_flag(iSn) = 1;
conditions.fixed_conc_values(iSn) = 1e18;      % cm^-3
conditions.num_fixed_elements = 1;
conditions.indices_of_fixed_elements = iSn;

% (b) host composition: rows a_k of A, targets b_k  (a_k * element_totals = b_k)
conditions.fixed_composition_flag = 'On';
A = zeros(1, defects.num_elements);
A(iGa) = -1.5;
A(iO) = 1;                                     % [O] - 1.5*[Ga]
conditions.fixed_composition_A = A;
conditions.fixed_composition_b = 1e16;         % one value, or one row per T (num_T x rows of A)
conditions.fixed_composition_host_coeffs = zeros(1, defects.num_elements);
conditions.fixed_composition_host_coeffs([iGa iO]) = [2 3];   % optional check: Ga2O3

% optional solver controls (defaults shown)
conditions.newton_tol = 1e-10;       % on the log-balance residuals
conditions.newton_maxit = 100;
conditions.newton_max_step = 5;      % eV, largest change of EF or mu per iteration
```

Here element totals mean Σ dm·N over all chargestates, the same quantity that `Fixed_Element_Balance34` uses. They count atoms added to or removed from the perfect crystal, so perfect formula units do not appear in them. `conditions.muT_equilibrium` must still hold a starting chemical potential for every element. For the host elements it must lie on the host-phase line (for example 2μ_Ga + 3μ_O = G_Ga₂O₃). The solver moves μ only along the directions of the constraints. Impurities whose totals are fixed may start at any value, for example the usual −30.

`equilib_dark_sol.newton_iterations` reports the Newton iterations at each T. It is zero for the other methods. `element_bal_err` is Σ|A·totals − b|.

## Method

The unknowns are x = [E_F; s], with μ = μ₀ + sᵀA. Each chemical-potential direction is the row a_k of its own constraint. The residuals are log-balances:

- charge: ln(positive charge) − ln(negative charge), where carriers and N_d/N_a are included;
- constraint k: ln(T⁺_k) − ln(T⁻_k), where T± are the positive and negative contributions to a_k·totals − b_k.

These residuals are nearly linear in E_F and s even far from the solution, because each side is dominated by one exponential. Newton therefore converges in 3–8 iterations, starting from E_F at mid-gap and an impurity μ of −30 eV. The method uses analytic derivatives, including site blocking (`On_Infinite`, `On_Finite`), fixed defects (method 4) and Fermi–Dirac carriers. It uses column equilibration, a step cap and backtracking on the residual norm.


## Line search, fallback and feasibility check

- **Line search on the convex potential.** For dilute defects (`site_blocking_flag = 'Off'`), each Newton step is accepted by an Armijo test on Φ = kT·ΣN + Σ_fixed kT·C·ln Z + Φ_carriers(E_F) − E_F(N_d − N_a) − b·s, whose gradient is the balance vector.
  - Φ_carriers is the integral of the carrier charge (`core/carrier_potential.m`; it matches `carrier_concentrations` for every statistics option).
  - If the log-residual Newton direction is not a descent direction of Φ, the Newton direction of Φ itself is used.
  - Damped Newton on a smooth, strictly convex function converges from any start.
  - Near the solution (max|r| < 10⁻⁶), and with site blocking, the residual norm is used instead.
- **Guaranteed fallback.** If Newton has not converged after `newton_maxit` iterations, the solver switches to `Nested_Composition`.
  - The outer loop is bisection on E_F. At each E_F the constraints are solved for s by damped Newton on their own convex potential.
  - Eliminating s keeps the reduced charge balance strictly decreasing, so the bisection converges. A final Newton polish follows.
  - `newton_fallbacks` (per T) flags where this happened. In a test that forced the fallback (`newton_maxit = 2`), the known solution was recovered to 3·10⁻¹² eV in about 60 evaluations per T.
- **Feasibility check before solving** (`composition_feasibility_check_flag = 'On'`, default).
  - The targets are reachable only if they lie strictly inside the cone spanned by the constraint vectors A·dm_i of the free chargestates, after subtracting the element content of fixed defects. The carriers always make the charge balance reachable.
  - The check is a small linear program: `linprog`, or `glpk` in Octave. Without either it is skipped with a warning.
  - Unreachable targets stop with an error instead of a non-converged search. Examples: a negative impurity total, or a host deviation together with a fixed impurity that would need a negative concentration of another element.
- **Starting point.** E_F starts from the bracketed 1D charge balance at the starting μ. The previous temperature's solution is used from the second temperature on.

`search_method_flag` values `particleswarm_pattern`, `particleswarm_pattern_simplex` and `grid_fminsearch` still select the older searches. `Ga2O3_script.m` and `Ga2O3_defect_equilib_script_with_frozen.m` set `particleswarm_pattern_simplex` explicitly; change that line to `'Newton'` (or delete it) to use the new solver.

## Uniqueness

For dilute (Boltzmann) defects, N_i ∝ exp(−(E_i + q_iE_F − dm_i·μ)/kT), the function Φ(E_F, μ) = kT·Σ N_i plus the carrier term is strictly convex in (E_F, μ) along every direction that changes some concentration. Charge balance and the element totals are its gradient. When each free μ direction equals its own constraint row (μ = μ₀ + sᵀA, as here), the Jacobian is symmetric and definite, so the solution is unique.

You may suspect non-uniqueness when several defects shift the composition in linearly dependent ways. The answer is no in equilibrium. Linear dependence among the defects' dm vectors does not create multiple solutions. It only means that their concentrations are tied together by one chemical potential. What can fail:

- **Rank-deficient constraints.** Two constraint rows that are linearly dependent, or a row that no chargestate can change. The solver checks the rank, and stops with an error if a constraint has no contributions with the needed sign.
- **Host constraints that count perfect formula units** (a·ν ≠ 0 for host formula ν). Moving μ along such a direction would leave the host-phase line. Give `fixed_composition_host_coeffs` to have this checked. One exception is an exact atomic fraction away from the stoichiometric point. For example, x = [Te]/([Te]+[Cd]) is the row (1 − x)·[Te] − x·[Cd] = (2x − 1)·N_FU on the defect totals, whose a·ν = 1 − 2x is not zero. That row is well posed, so leave out the host coefficients for it (`KROGER_CdTe_set_stoichiometry` does this).
- **Directions that change nothing.** For example, the full μ vector shifted along ν changes no defect. These are excluded by construction.

Multiple solutions are possible only out of equilibrium, for example in kinetic models with frozen subsets or non-convex rate laws. They do not occur in this equilibrium problem.

## Validation (GNU Octave 8, Ga₂O₃ Varley database, 9 temperatures 2100–500 K)

| Test | Result |
|---|---|
| μ-specified solution (method 1) → its Sn and Fe totals fixed, μ restarted at −30 | E_F, μ_Sn, μ_Fe recovered to ≤ 5·10⁻¹⁴ eV; 4–7 iterations per T; 0.17 s for 9 T |
| host [O] − 1.5[Ga] fixed at the method-1 values (per T), μ₀ moved 0.7 eV off along the host line | E_F, μ_Ga, μ_O recovered to ≤ 3·10⁻¹² eV; host line kept to 10⁻¹⁵ |
| host + Sn + Fe together, all started far away | recovered to 10⁻¹³ eV in 8 iterations |
| method 4 (one fixed defect) with `On_Infinite` site blocking | recovered to 2·10⁻¹³ eV |
| method 1 results with the new code | bit-identical to before |
