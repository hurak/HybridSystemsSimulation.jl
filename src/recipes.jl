# Plotting recipes for Plots.jl (via the lightweight RecipesBase.jl, which SciMLBase.jl loads anyway).

# Documented in the docstring of `HybridSolution` (section Plotting).
@recipe function f(sol::HybridSolution; variable=:state, idxs=nothing, color_by=nothing, mode_labels=nothing,
                   show_jumps=true, show_events=true, plotdensity=1000)
    variable in (:state, :input) ||
        throw(ArgumentError("variable must be :state or :input, got $(repr(variable))."))
    # The values of the plotted variable in a segment for the states `xs` at the times `ts`.
    values(segment, ts, xs) = variable == :state ? xs : [input_of(segment, x, t) for (x, t) in zip(xs, ts)]
    name = variable == :state ? "x" : "u"
    first_segment = first(sol.segments)
    n = length(only(values(first_segment, [first_segment.tspan[1]], [first_segment.sol.u[1]])))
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
        xguide --> "$name$(components[1])"
        yguide --> "$name$(components[2])"
    else
        xguide --> "t"
        yguide --> (length(components) == 1 ? "$name$(only(components))" : name)
    end

    t_start, t_stop = tspan(sol)
    labeled = Set{Any}()                                    # Modes or components already in the legend.
    for segment in sol.segments
        ts = plot_times(segment, plotdensity, t_stop - t_start)
        xs = values(segment, ts, [state_at(segment.sol, t) for t in ts])
        for (k, i) in enumerate(phase ? components[1:1] : components)
            key = color_by == :mode ? (:mode, segment.mode) : (:component, i)
            @series begin
                seriestype := :path
                seriescolor --> (color_by == :mode ? mode_color(segment.mode) : k)
                if key in labeled
                    primary := false                        # No legend entry, no advance of the color cycle.
                else
                    label --> (color_by == :mode ? mode_label(mode_labels, segment.mode) : "$name$i")
                    push!(labeled, key)
                end
                phase ? (getindex.(xs, components[1]), getindex.(xs, components[2])) : (ts, getindex.(xs, i))
            end
        end
    end

    if show_jumps
        for (k, jump) in enumerate(sol.jumps), i in (phase ? components[1:1] : components)
            before = only(values(sol.segments[k], [jump.time], [jump.state_before]))
            after = only(values(sol.segments[k + 1], [jump.time], [jump.state_after]))
            @series begin
                seriestype := :path
                primary := false
                seriescolor --> :gray
                linestyle --> :dash
                if phase
                    j1, j2 = components
                    [before[j1], after[j1]], [before[j2], after[j2]]
                else
                    [jump.time, jump.time], [before[i], after[i]]
                end
            end
        end
    end

    # The external events: each event name with its own marker shape; filled for the events that triggered a jump
    # (at the state before the jump), hollow for the ignored ones. One series (one legend entry) per name and kind.
    if show_events
        effective = [(jump.time, jump.event, k) for (k, jump) in enumerate(sol.jumps) if !isnothing(jump.event)]
        names = unique([[name for (_, name, _) in effective]; [e.event for e in sol.ignored_events]])
        for (n, name) in enumerate(names), ignored in (false, true)
            points = Tuple{Float64, Any}[]                # (time, value of the plotted variable)
            if ignored
                for e in sol.ignored_events
                    isequal(e.event, name) || continue
                    segment = segment_of(sol, e.time, e.mode)
                    push!(points, (e.time, only(values(segment, [e.time], [e.state]))))
                end
            else
                for (t, event, k) in effective
                    isequal(event, name) || continue
                    push!(points, (t, only(values(sol.segments[k], [t], [sol.jumps[k].state_before]))))
                end
            end
            isempty(points) && continue
            @series begin
                seriestype := :scatter
                label := ignored ? "$name (ignored)" : string(name)
                markershape --> EVENT_MARKERS[mod1(n, length(EVENT_MARKERS))]
                markercolor --> (ignored ? :white : :black)
                markerstrokecolor --> (ignored ? :gray : :black)
                if phase
                    j1, j2 = components
                    [v[j1] for (_, v) in points], [v[j2] for (_, v) in points]
                else
                    [t for (t, _) in points for _ in components], [v[i] for (_, v) in points for i in components]
                end
            end
        end
    end
end

# The marker shapes of the event names (in the order of their first occurrence).
const EVENT_MARKERS = [:circle, :diamond, :utriangle, :rect, :star5, :dtriangle, :hexagon]

# The segment in which an event at the time `t` was processed in the mode `q` (the last such one, if the mode was
# visited several times at the same time instant).
segment_of(sol::HybridSolution, t, q) =
    sol.segments[findlast(seg -> seg.mode == q && seg.tspan[1] <= t <= seg.tspan[2], sol.segments)]

# The times at which a segment is plotted: the time steps of the solver within the segment, complemented by equally
# spaced times so that the whole execution (of the duration `duration`) has approximately `plotdensity` points.
function plot_times(segment::Segment, plotdensity, duration)
    t_start, t_stop = segment.tspan
    k = duration > 0 ? max(2, ceil(Int, plotdensity * (t_stop - t_start) / duration)) : 2
    return unique!(sort!([times(segment); range(t_start, t_stop; length=k)]))
end

# The legend entry of a mode: given by `mode_labels[q]` (a vector, a dictionary, …), or "mode q" by default.
mode_label(::Nothing, q) = "mode $q"
mode_label(mode_labels, q) = string(mode_labels[q])
