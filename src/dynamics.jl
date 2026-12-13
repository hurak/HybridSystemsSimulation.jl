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

const LinearControlSystems = Union{LinearControlContinuousSystem, ConstrainedLinearControlContinuousSystem}
const AffineControlSystems = Union{AffineControlContinuousSystem, ConstrainedAffineControlContinuousSystem}
const BlackBoxControlSystems = Union{BlackBoxControlContinuousSystem, ConstrainedBlackBoxControlContinuousSystem}

"""
    vectorfield(sys, input)

The vector field of the continuous-time system `sys` with inputs (the dynamics `ẋ = f(x, u)` within a mode), with the
input given by the function `input(x, t)` substituted: a function `(x, t) -> f(x, input(x, t))`. Supported are the
linear (`ẋ = Ax + Bu`), affine (`ẋ = Ax + Bu + c`) and nonlinear (`ẋ = f(x, u)`, called black-box in
MathematicalSystems.jl) systems with inputs, with or without state and input constraints. For a system without inputs,
`input` is ignored, and the function `(x, t) -> f(x)` is returned.

A scalar input is converted to a vector with a single element (see [`input_vector`](@ref)).
"""
function vectorfield(sys, input)
    if !hasinputs(sys)
        f = vectorfield(sys)
        return (x, t) -> f(x)
    end
    isnothing(input) && throw(ArgumentError("The system has inputs, but no input is given (the keyword argument " *
                                            "`input` of `simulate`)."))
    f = controlled_vectorfield(sys)
    return (x, t) -> f(x, input_vector(input(x, t)))
end

controlled_vectorfield(sys::LinearControlSystems) = (x, u) -> sys.A * x + sys.B * u
controlled_vectorfield(sys::AffineControlSystems) = (x, u) -> sys.A * x + sys.B * u + sys.c
controlled_vectorfield(sys::BlackBoxControlSystems) = sys.f

function vectorfield(sys)
    hasinputs(sys) && throw(ArgumentError("The system of type $(nameof(typeof(sys))) has inputs; the input must be " *
                                          "given (the keyword argument `input` of `simulate`)."))
    unsupported(sys)
end

controlled_vectorfield(sys) = unsupported(sys)

function unsupported(sys)
    throw(ArgumentError("Systems of type $(nameof(typeof(sys))) are not supported. Supported are linear, affine and " *
                        "nonlinear (BlackBox in MathematicalSystems.jl) continuous-time systems, without or with " *
                        "inputs (with or without state and input constraints)."))
end

"""
    hasinputs(sys_or_map)

Whether the system (or the map) from MathematicalSystems.jl has inputs.
"""
hasinputs(s) = applicable(inputdim, s) && inputdim(s) > 0

"""
    input_vector(u)

The input `u` as a vector: a scalar is converted to a vector with a single element, a vector is returned as is.
"""
input_vector(u::Number) = [u]
input_vector(u::AbstractVector) = u
input_vector(u) = throw(ArgumentError("The input must be a vector or a scalar, got $(repr(u))."))

"""
    input_constraint_set(sys_or_map)

The set of admissible inputs of a system (or of a reset map) with inputs and input constraints, otherwise `nothing`.
"""
input_constraint_set(s) = hasinputs(s) && hasmethod(inputset, Tuple{typeof(s)}) ? inputset(s) : nothing

"""
    apply_reset(H, transition, x, u=nothing)

The state after the jump along the `transition` of the hybrid system `H` from the state `x` (the reset map applied
to `x`). If the reset map has inputs, it is applied to `x` and the input `u` (the input at the time of the jump).
"""
function apply_reset(H, transition, x, u=nothing)
    map = resetmap(H, transition)
    hasinputs(map) || return apply(map, x)
    isnothing(u) && throw(ArgumentError("The reset map of the transition has inputs, but no input is given (the " *
                                        "keyword argument `input` of `simulate`)."))
    return apply(map, x, input_vector(u))
end
