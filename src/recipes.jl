# Plotting recipes for Plots.jl (via the lightweight RecipesBase.jl, which SciMLBase.jl loads anyway).

# Documented in the docstring of `HybridSolution` (section Plotting).
@recipe function f(sol::HybridSolution; idxs=nothing, color_by=nothing, show_jumps=true, plotdensity=1000)
    n = length(first(sol.segments).sol.u[1])
    idxs = something(idxs, n == 1 ? 1 : collect(1:n))
    phase = idxs isa Tuple
    phase && length(idxs) != 2 && throw(ArgumentError("A phase portrait needs two components, got idxs = $idxs."))
    components = phase ? collect(idxs) : vcat(idxs)
    all(i -> 1 <= i <= n, components) ||
        throw(ArgumentError("The components to plot must be between 1 and $n, got idxs = $idxs."))
    color_by = something(color_by, phase || length(components) == 1 ? :mode : :component)
    color_by in (:mode, :component) ||
        throw(ArgumentError("color_by must be :mode or :component, got $(repr(color_by))."))

    # Modes that are integers are colored by the corresponding color of the palette (consistent across executions);
    # other modes by the order in which they are visited.
    modes = unique(visited_modes(sol))
    mode_color(q) = q isa Integer ? q : findfirst(==(q), modes)

    if phase
        xguide --> "x$(components[1])"
        yguide --> "x$(components[2])"
    else
        xguide --> "t"
        yguide --> (length(components) == 1 ? "x$(only(components))" : "x")
    end

    t_start, t_stop = tspan(sol)
    labeled = Set{Any}()                                    # Modes or components already in the legend.
    for segment in sol.segments
        ts = plot_times(segment, plotdensity, t_stop - t_start)
        xs = [state_at(segment.sol, t) for t in ts]
        for (k, i) in enumerate(phase ? components[1:1] : components)
            key = color_by == :mode ? (:mode, segment.mode) : (:component, i)
            @series begin
                seriestype := :path
                seriescolor --> (color_by == :mode ? mode_color(segment.mode) : k)
                if key in labeled
                    primary := false                        # No legend entry, no advance of the color cycle.
                else
                    label --> (color_by == :mode ? "mode $(segment.mode)" : "x$i")
                    push!(labeled, key)
                end
                phase ? (getindex.(xs, components[1]), getindex.(xs, components[2])) : (ts, getindex.(xs, i))
            end
        end
    end

    if show_jumps
        for jump in sol.jumps, i in (phase ? components[1:1] : components)
            @series begin
                seriestype := :path
                primary := false
                seriescolor --> :gray
                linestyle --> :dash
                if phase
                    j1, j2 = components
                    [jump.state_before[j1], jump.state_after[j1]], [jump.state_before[j2], jump.state_after[j2]]
                else
                    [jump.time, jump.time], [jump.state_before[i], jump.state_after[i]]
                end
            end
        end
    end
end

# The times at which a segment is plotted: the time steps of the solver within the segment, complemented by equally
# spaced times so that the whole execution (of the duration `duration`) has approximately `plotdensity` points.
function plot_times(segment::Segment, plotdensity, duration)
    t_start, t_stop = segment.tspan
    k = duration > 0 ? max(2, ceil(Int, plotdensity * (t_stop - t_start) / duration)) : 2
    return unique!(sort!([times(segment); range(t_start, t_stop; length=k)]))
end
