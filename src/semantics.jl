# Resolution of the nondeterminism of a hybrid automaton (its execution semantics), given by two independent choices
# that users pass to `simulate` as keyword arguments:
#
# - `transition_timing` (<: AbstractTransitionTiming): when to take a transition –
#   `Earliest()`, `Latest()`, `RandomTime(rng)`,
# - `transition_choice` (<: AbstractTransitionChoice): which transition to take if several are enabled –
#   `FirstTransition()`, `RandomTransition(rng)`.
