export linpath
export momentumpath

"""
    linpath(anchorpoints; nseg=64)

Generate a list of points along the piecewise linear path through `anchorpoints`.
Each of the `length(anchorpoints) - 1` segments is divided into `nseg` equal steps,
and the last anchor point is appended at the end, so that the result contains
`nseg * (length(anchorpoints) - 1) + 1` points.

# Arguments
* `anchorpoints ::Vector{Vector{Float64}}`: two or more points of the same dimension
* (Optional) `nseg=64` - number of steps in each segment
"""
function linpath(anchorpoints ::Vector{Vector{Float64}}; nseg=64)
    n = length(anchorpoints)
    if n <= 1
        throw(ArgumentError("Number of anchor points should be more than one"))
    end

    d = length(anchorpoints[1])
    for i in 2:n
        if length(anchorpoints[i]) != d
            throw(ArgumentError("All anchor points should have the same dimension"))
        end
    end

    out = Vector{Float64}[]
    for i in 1:n-1
        from = anchorpoints[i]
        to = anchorpoints[i+1]
        dvec = (to - from) ./ nseg
        append!(out, [from + dvec * iseg for iseg in 0:(nseg-1)])
    end
    push!(out, anchorpoints[end])
    return out
end


"""
    momentumpath(unitcell, anchorpoints; nseg=64)

Generate a list of momenta (in cartesian coordinates) along the piecewise linear
path through `anchorpoints`, using [`linpath`](@ref).
The anchorpoints are given in units of the reciprocal lattice vectors.

# Arguments
* `unitcell ::UnitCell`
* `anchorpoints ::Vector{Vector{Float64}}`
* (Optional) `nseg=64` - number of steps in each segment
"""
function momentumpath(unitcell ::UnitCell,
                      anchorpoints ::Vector{Vector{Float64}};
                      nseg=64)
    real_anchorpoints = [unitcell.reciprocallatticevectors * ap for ap in anchorpoints]
    return linpath(real_anchorpoints; nseg=nseg)
end
