# Pinching4ModelFit

Fit the parameters of the OpenSees `Pinching4` hysteretic model to a cyclic force-displacement history: a connection
test, or the cyclic response of a finite element model. The model itself is [Pinching4Model.jl](https://github.com/runtosolve/Pinching4Model.jl).

```julia
using Pinching4ModelFit

fit = fit_pinching4(d, P)              # d, P: displacement and force history, any consistent units
fit.metrics                            # force error, dissipated energy and peak forces, model against data
fit.backbone                           # the envelope as fitted
opensees_command(fit; tag = 1)         # "uniaxialMaterial Pinching4 1 ... cycle"
write_parameters("parameters.csv", fit)
```

## Method

The method is the "float-backbone, two-stage" calibration that Zubayer Yeaser developed at RunToSolve for cyclic tests
of steel deck connections, where it was run over 75 fastener tests.

1. **Backbone.** `cyclic_backbone(d, P)` takes the first-cycle envelope of the history and reduces each side to four
   points with the peak at point 2, keeping the area under the rising and under the softening branch. Pass
   `monotonic = (D, P)` to take the positive side from a monotonic curve instead.
2. **Fit.** The backbone displacements and the forces of points 3 and 4 are kept. The forces of point 1 (±40 %) and of
   the peak (±20 %) float in each direction, together with 15 pinching and damage parameters: `rDisp`, `rForce`, `uForce`
   each way, `gammaD1-4`, `gammaDLimit`, `gammaF1`, `gammaF3`, `gammaFLimit` and `gE`. The stiffness damage is off
   (`gammaK = 0 0 1 1 0`), `gammaF2 = 0`, `gammaF4 = 1`, and the damage type is `"cycle"`.
3. **Objective.** The squared force error relative to the squared force, plus 50 times the squared relative error of
   the total dissipated energy, 3 times the squared errors of the peak forces of each significant cycle, and 0.2 times
   the squared relative change of the floated backbone forces.
4. **Search.** A Nelder-Mead refinement from a default start, then particle swarm searches (two seeds by default) each
   polished with Nelder-Mead. The best result is returned. A fit of 20,000 points takes a few minutes.

A history needs more than 10 points between its zero crossings; `resample(d, P, n)` gives a history at `n` points
equally spaced along the travel, e.g. from the converged increments of a finite element run.

## Tests

`test/opensees_reference` holds responses of the official OpenSees Pinching4 material (openseespy 3.8.0) for the
[OpenSees wiki example](https://opensees.berkeley.edu/wiki/index.php/Pinching4_Material) with both damage types, and for
a model with a softening envelope cycled past its peak; `opensees_reference.py` regenerates them. The tests check that

- the model reproduces the three OpenSees responses (to the 12 digits of the reference files);
- the backbone reduction keeps the peak and the areas;
- a fit to the OpenSees response of the softening model recovers it: force error below 4 % of the force range,
  dissipated energy within 1 %, and the pinching point and envelope peak of the model that produced it.

## Earlier functions

`define_cyclic_loops`, `calculate_energy_per_loop`, `P4_objective_function` and the other loop-energy functions of the
first version are unchanged.
