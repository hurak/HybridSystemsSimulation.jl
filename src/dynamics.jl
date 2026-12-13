# Vector fields of the continuous dynamics in the individual modes, one method per MathematicalSystems.jl system type,
# and the reset maps applied at the jumps.

const LinearSystems = Union{LinearContinuousSystem, ConstrainedLinearContinuousSystem}
const AffineSystems = Union{AffineContinuousSystem, ConstrainedAffineContinuousSystem}
const BlackBoxSystems = Union{BlackBoxContinuousSystem, ConstrainedBlackBoxContinuousSystem}

"""
    vectorfield(sys)

The vector field `f` of the autonomous continuous-time system `sys` (the dynamics `ẋ = f(x)` within a mode), as a
function of the state. Supported are the linear (`ẋ = Ax`), affine (`ẋ = Ax + c`) and nonlinear (`ẋ = f(x)`) systems
from MathematicalSystems.jl, with or without state constraints. The nonlinear systems are called (a bit confusingly)
black-box in that package (`BlackBoxContinuousSystem`, `ConstrainedBlackBoxContinuousSystem`), although the function
`f` is known; in systems and control, a black box usually means a system known only through its inputs and outputs.
"""
vectorfield(sys::LinearSystems) = x -> sys.A * x
vectorfield(sys::AffineSystems) = x -> sys.A * x + sys.c
vectorfield(sys::BlackBoxSystems) = sys.f

function vectorfield(sys)
    throw(ArgumentError("Systems of type $(nameof(typeof(sys))) are not supported. Supported are linear, affine and " *
                        "nonlinear (BlackBox in MathematicalSystems.jl) continuous-time systems without inputs " *
                        "(with or without state constraints)."))
end

"""
    apply_reset(H, transition, x)

The state after the jump along the `transition` of the hybrid system `H` from the state `x` (the reset map applied
to `x`).
"""
apply_reset(H, transition, x) = apply(resetmap(H, transition), x)
