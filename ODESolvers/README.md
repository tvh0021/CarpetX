# ODESolvers

| Author(s)      | Erik Schnetter and Liwei Ji |
|:---------------|:----------------------------|
| Maintainer(s)  | Erik Schnetter and Liwei Ji |
| Licence        | LGPL |


## Purpose

Solve systems of coupled ordinary differential equations


## Subcycling

Add the following parameters to your parameter file

```
CarpetX::use_subcycling = yes
CarpetX::restrict_during_sync = no
```


## IMEX methods

Both drivers use `src/imex_tableaux.hxx`. Implicit increments are recovered
before `PostStep` numerical projections. No extra final implicit projection
is applied. Copies of the evolved state taken after `PostStep` are marked valid
everywhere, so the next RHS call sees the outer boundaries valid.

- `ARK436L2SA` implements the 6-stage Kennedy & Carpenter ARK4(3)6L[2]SA
  additive Runge-Kutta scheme (`a_imp[0][0] = 0`, stiffly accurate implicit
  part `b_imp == a_imp[5]`, explicit part not stiffly accurate because
  `a_exp[5] != b_exp`). It is fourth order in non-stiff variables and third
  order in stiff variables in the stiff limit, and is not supported under
  subcycling.
- `IMEX42L` retains Table 10 of [Izquierdo et al.](https://arxiv.org/html/2211.00027v2).
  The explicit part is RK4; the additive scheme is second order. Its implicit
  part is L-stable, but that alone is not a stiff coupled-transport guarantee.
- `IMEX32L` now uses the L-stable IMEX-SSP3(3,3,2) in Table 5 of
  [Pareschi and Russo](https://arxiv.org/pdf/1009.2757). Its explicit part is
  SSPRK3, and its implicit diagonal is `gamma=1-1/sqrt(2)` at all three stages.
  Explicit times `(0,1,1/2)` differ from implicit times `(gamma,1-gamma,1/2)`;
  each partition's time-dependent fields and boundaries are refreshed there.
  **This deliberately changes results from the former IMEX32L.** The old
  printed CK tableau has `b.A_I.1=5/6`, not `1/2`, and is only first order
  for pure implicit decay. Matching the printed table was not sufficient.
- `IMEX122` is explicit/implicit midpoint. The second RHS is evaluated at the
  midpoint and the implicit increment is scaled exactly once. It is second
  order and A-stable, not L-stable, and is not supported under subcycling.
  `Implicit Euler` remains a deprecated compatibility alias with a startup
  warning: it does not mean backward Euler.

Under subcycling (`IMEX42L` and `IMEX32L` only), each partition's physical time
is set to its own stage abscissa, but the coarse-fine boundary is still filled
from the stage-indexed RK dense output of the parent's stored stage RHS
(explicit plus implicit). That fill does not distinguish the two partition
times, so the subcycled boundary time is only consistent to the dense-output
order of the boundary stage. The parent-endpoint-secant boundary treatment of
the upstream `jaykalinani/imex-scheme-fixes` branch is not ported.

For the scalar split `y'=(lambda_E+lambda_I)*y`, at fixed `z_E=lambda_E*dt`,
the unprepared stiff limit `z_I -> -infinity` is zero for corrected `IMEX32L`,
but `-z_E/2` for `IMEX42L`. Midpoint's pure implicit amplification tends to
`-1`. Do not equate pure-implicit L-stability, nonautonomous order, prepared
diffusion accuracy, or nonlinear radiation-matter stability: test each.

Corrected `IMEX32L` is not globally stiffly accurate. In a relaxation problem,
its internal stages approach the equilibrium manifold and its conserved
variables approach the explicit reduced-system update, but the accepted fast
variables need not lie exactly on that manifold. The next first implicit stage
relaxes them again. This distinction matters when examining output flux
speckles; it is not permission to append an unweighted implicit projection.

With `ODESolvers::imex_stage_base_poststep = "auto"` (the default) or `"light"`,
an implicit stage can run `ODESolvers_PreImplicitStep` before and
`ODESolvers_PostImplicitStep` after its solve, instead of `ODESolvers_PostStep`
both times. This needs an evolved group with the tag `implicit_step_sets`, which
lists the dependents that the implicit step leaves for the solved state. The
driver uses `ODESolvers_PostStep` both times without such a group, under
subcycling, if an outer face has neither a symmetry nor a boundary condition, if
another thorn writes in `ODESolvers_ImplicitStep`, and if a routine of another
thorn runs in `ODESolvers_PostStep` only (an evolved spacetime, a metric or
boundary that depends on time, any other hook). Thorns whose routines there do
not change anything within a step are named in the tag
`implicit_step_static_thorns`. A log line gives the path and the reason.
`"light"` is refused under subcycling and warns with an explicit method.

Run the source-reading math checks without a Cactus build:

```
python3 ODESolvers/test/test_imex_tableaux.py
python3 ODESolvers/test/test_imex_order_conditions.py
```

They check the actual shared coefficients, additive order through order 4,
scalar autonomous and time-dependent convergence, stiff limits, and
partition-time/source contracts (17 tests pass). They do not execute the
compiled schedules.
These checks do not establish all-method AMR order, nonlinear diffusion
accuracy or long coupled TOV stability; those validations remain required.
The upstream CUDA and TOV smoke results were obtained on a different branch
and do not apply to this tree.
