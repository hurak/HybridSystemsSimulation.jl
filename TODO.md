# TODO

Remarks and ideas for later: known limitations, possible improvements, postponed decisions.

## Performance

- **Abstract element type of the segments in `HybridSolution`** (`src/solution.jl`). Each mode has its own vector-field closure, so the `ODESolution` types (and hence the `Segment` types) differ between modes, and `Vector{Segment}` ends up with an abstract element type. Harmless for a container of results; if it ever shows up in profiling, fix it in `src/flow.jl` (e.g. by wrapping the vector fields in a common function type) rather than in `src/solution.jl`.

## Accuracy

- **Very short enabling windows can be missed** (`src/enabledness.jl`). The boundaries of the enabling windows are located exactly (by bisection), but only after a change of membership in a guard has been detected at the sample times (the solver steps, each subdivided into `interp_points = 10` parts). A window shorter than the spacing of the samples (e.g. a guard only touched by the trajectory) can go unnoticed, as in any sampling-based event detection. If needed: make `interp_points` user-adjustable via `simulate`, or for polyhedral guards bound the margins on each step.
- **Grazing (tangential) exits from the invariant** (`src/flow.jl`). Whether the state is leaving the invariant is decided by the sign of `aᵀf(x)` at the crossing. If the vector field is tangent to the boundary there (`aᵀf(x) = 0`) and only higher-order terms push the state out, the integration does not stop and the state continues outside the invariant. Rare, but possible; could be handled by checking the margins after the event, or by a second-order test.
- **Absolute tolerance `tol` fails for large states** (`src/sets.jl`, `src/flow.jl`, `src/enabledness.jl`). Membership in invariants and guards tolerates a violation `aᵀx - b ≤ tol` with an absolute `tol = 1e-8`. For large states (e.g. `|x| ≈ 4e7` in `examples/switching_stable_modes.jl` run until t ≈ 1), the time resolution of the event location translates into state errors larger than `tol`, the flow stops farther than `tol` from the boundary, the complementary guard does not hold, and the simulation is falsely reported as blocked. Proposed fix: a tolerance relative to the magnitude of the state and scale-invariant with respect to the halfspace, e.g. `tol·‖a‖·max(1, ‖x‖)`, with the guards tested with twice the tolerance used for stopping the flow (so that a guard complementary to an invariant always holds where the flow stopped). Changes the meaning of `tol`, and widens the enabling windows for states larger than 1 (tests with tight `atol` to be revised).

## Code quality

- **Explicit imports.** `src/HybridSystemsSimulation.jl` does `using` of whole packages (LazySets and MathematicalSystems export a lot). Once it is clear which functions are needed, switch to explicit lists (`using LazySets: constraints_list, ...`). Note that LazySets and MathematicalSystems both export `LinearMap` and `AffineMap` (with different meanings), so these names must always be qualified.

## Features

- **Makie recipes** as a package extension (Makie is heavy, unlike RecipesBase). Motivation: interactive plots (sliders for the initial state), animations of executions, 3D phase portraits.
- **More system types in the modes** (`src/dynamics.jl`). Currently only linear, affine and black-box continuous-time systems without inputs. Candidates: polynomial, second-order and descriptor systems; systems with inputs (with a given input signal or a state feedback).
- **Non-polyhedral invariants** (`src/sets.jl`, `src/flow.jl`). Detecting when the state leaves the invariant needs a function that crosses zero at its boundary; for polyhedra it is `b - aᵀx` per halfspace. Other sets (e.g. `Ball2`, or sets given by `x ∈ X` only) would need such a function too.
- **Plotting ensembles of executions** (`src/recipes.jl`). Currently each execution is added by `plot!`, and the legend entries of the further executions must be suppressed by hand (`label=""`). A recipe for a vector of `HybridSolution`s could do that automatically (and perhaps a function for simulating an ensemble from a set of initial states). Also possibly: drawing the invariants and guards (thresholds) into the plots, which needs the hybrid system, not only the solution. Worth documenting: the recipe sets default axis labels (`t`, `x1`), which override labels given earlier to an empty `plot(...)`; labels must be given in the `plot(sol; ...)` call or set afterwards by `plot!(p; xlabel=..., ylabel=...)` (as in `examples/thermostat.jl`).
- **Discrete state variables besides the modes** (e.g. the spoke counter `s` in `examples/rimless_wheel.jl`). Currently such a variable must be either encoded in the modes (six modes for the rimless wheel) or stored as a floating-point component of the continuous state with zero derivative (exact, but integrated by the ODE solver needlessly). A separate discrete state, updated only by the reset maps and invisible to the ODE solver, would need its own design, as HybridSystems.jl has no notion of it.

## Release

- **Add the "Stable" documentation badge to `README.md`** after the first tagged release (the stable docs are deployed by the docs job only for tagged versions; once the package is registered, TagBot creates the tags). Put it before the "Dev" badge: `[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://hurak.github.io/HybridSystemsSimulation.jl/stable/)`. Also consider pointing the documentation links in `README.md` (currently to `dev`) to `stable`.

## Upstream (issues to consider reporting)

- **`guard` in HybridSystems.jl fails for unconstrained reset maps.** `guard(H, tr) = stateset(resetmap(H, tr))` throws a `MethodError` for `IdentityMap`, `LinearMap`, `ResetMap`, … (meaning: the transition is always enabled). Neither HybridSystems.jl nor MathematicalSystems.jl depends on a set library, so they cannot simply return the whole state space. Root cause in MathematicalSystems.jl: `isconstrained` is defined for systems but not for maps; adding it there would let HybridSystems.jl document/handle this case. Our workaround: `guard_set` in `src/sets.jl`. No existing issue as of 2026-12-12 (blegat/HybridSystems.jl#19 only added `guard`).
