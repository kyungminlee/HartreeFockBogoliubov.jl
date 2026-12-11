export isvalidtimereversalmatrix
export istimereversal,
       timereversalindexgrid,
       degenerategroups
export kramerpairup!,
       kramerpairupblock!

using LinearAlgebra
import DataStructures: OrderedDict

using ..Lattice
using ..Spec


"""
    isvalidtimereversalmatrix(mat; tol=sqrt(eps(Float64)))

Test whether the given matrix is a valid unitary matrix for the time reversal operation
``T = U ⋅ K``, where ``K`` is the complex conjugation.

``U`` must satisfy the two conditions:
1. ``U U^{\\dagger} = 1`` (from unitarity of ``U``)
2. ``U = - U^{\\mathsf{T}}`` (from ``T^2 = -1``)
"""
function isvalidtimereversalmatrix(
            mat::AbstractMatrix{<:Number};
            tol::Real=sqrt(eps(Float64)))
    (nr, nc) = size(mat)
    if nr != nc
        return false
    elseif ! isapprox(mat + transpose(mat), zero(mat); atol=tol)
        return false
    elseif ! isapprox(mat * adjoint(mat), I; atol=tol)
        return false
    else
        return true
    end
end


"""
    istimereversal(a, theta)

Test whether the matrix `a` is invariant under the time reversal operation
whose unitary part is `theta`, i.e. whether `a == conj(theta' * a * theta)`
within the absolute tolerance `sqrt(eps(Float64))`.
"""
function istimereversal(a ::AbstractMatrix{C2}, theta ::AbstractMatrix{C1}) where {C1 <: Number, C2 <: Number}
  return all(isapprox.( a - conj(adjoint(theta) * a * theta), 0
                          ; atol=sqrt(eps(Float64))))
end


"""
    timereversalindexgrid(n1, n2)

Generate k-space grid
(which has (2 n1, 2 n2) points TOTAL in the Brillouin zone).
The keys are the zero-based indices `[i1, i2]`, and the values are tuples of
the type of the point and the index of the point it is determined by
(its time reversal partner for the `NEG` types, itself otherwise).

# Example

When n1 = 4, n2 = 3, this function returns an `OrderedDict` that represents the following structure

```
i2|
  |
5 | -i -i -i -i -i -i -i -i
4 | -i -i -i -i -i -i -i -i
3 | 0h +h +h +h 0h -h -h -h
2 | +i +i +i +i +i +i +i +i
1 | +i +i +i +i +i +i +i +i
0 | 0z +z +z +z 0z -z -z -z
--+----------------------------
  |  0  1  2  3  4  5  6  7  i1
```

where 0z, +z, -z are represented respectively by `:TRIZERO`, `:POSZERO`, and `:NEGZERO`,
and   0h, +h, -h by `:TRIHALF`, `:POSHALF`, and `:NEGHALF`,
and   +i, -i by `:POSINT`, `:NEGINT`.
"""
function timereversalindexgrid(n1 ::Integer, n2 ::Integer)
    pointtypes = OrderedDict{Vector{Int}, Tuple{Symbol, Vector{Int}}}()
    for i2 in 0:(2*n2-1), i1 in 0:(2*n1-1)
        j1 = mod(-i1, 2*n1)
        j2 = mod(-i2, 2*n2)
        if i2 == 0
            if (i1, i2) == (j1, j2)
                pointtypes[[i1,i2]] = (:TRIZERO, [i1,i2])
            elseif haskey(pointtypes, [j1,j2])
                pointtypes[[i1,i2]] = (:NEGZERO, [j1,j2])
            else
                pointtypes[[i1,i2]] = (:POSZERO, [i1,i2])
            end
        elseif i2 == n2
            if (i1, i2) == (j1, j2)
                pointtypes[[i1,i2]] = (:TRIHALF, [i1,i2])
            elseif haskey(pointtypes, [j1,j2])
                pointtypes[[i1,i2]] = (:NEGHALF, [j1,j2])
            else
                pointtypes[[i1,i2]] = (:POSHALF, [i1,i2])
            end
        else
            if (i1, i2) == (j1, j2)
                @assert(false)
            elseif haskey(pointtypes, [j1,j2])
                pointtypes[[i1,i2]] = (:NEGINT, [j1,j2])
            else
                pointtypes[[i1,i2]] = (:POSINT, [i1,i2])
            end
        end
    end
    return pointtypes
end


"""
    degenerategroups(values; tolerance=sqrt(eps(Float64)))

Group the indices of the sorted `values` into runs of degenerate values:
neighboring values whose difference is less than `tolerance` belong to the
same group. Returns a vector of vectors of indices.
"""
function degenerategroups(values::AbstractVector{<:Real};
                          tolerance::Real = sqrt(eps(Float64))) ::Vector{Vector{Int}}
    @assert(tolerance > 0)

    n = length(values)

    diffs = values[2:end] - values[1:end-1]

    dgs = Vector{Int}[]
    cg = Int[1]

    for i in 2:n
        if diffs[i-1] < tolerance
            push!(cg, i)
        else
            push!(dgs, cg)
            cg = Int[i]
        end
    end

    if !isempty(cg)
        push!(dgs, cg)
    end
    @debug "Degenerate groups"
    @debug "  values: $values"
    @debug "  groups: $dgs"
    return dgs
end


"""
    kramerpairup!(eigenvalues, eigenvectors, theta; tolerance=sqrt(eps(Float64)))

Rotate the `eigenvectors` (columns) within each degenerate group of
`eigenvalues` in place, such that the columns `2p-1` and `2p` of each group
form a Kramers pair: `ψ[2p] = theta * conj(ψ[2p-1])`.
Every degenerate group needs to contain an even number of eigenvalues.
"""
function kramerpairup!(eigenvalues::AbstractVector{<:Real},
                      eigenvectors::AbstractMatrix{<:Number},
                      theta::AbstractMatrix{<:Number};
                      tolerance::Real = sqrt(eps(Float64)))

    n = length(eigenvalues)
    n1, n2 = size(eigenvectors)
    @assert(n == n1 && n == n2)

    dgs = degenerategroups(eigenvalues; tolerance=tolerance)
    @assert(all(mod(length(x), 2) == 0 for x in dgs), "eigenvalues should come in pairs ($eigenvalues)")

    for dg in dgs
        kramerpairupblock!(view(eigenvectors, :, dg), theta; tolerance=tolerance)
    end
    return eigenvectors
end


"""
    kramerpairupblock!(a, theta; tolerance=sqrt(eps(Float64)))

Replace the columns of `a`, which span a subspace invariant under the time
reversal operation with unitary part `theta`, in place by an orthonormal basis
of the same subspace made of Kramers pairs: column `2p` is
`theta * conj(column 2p-1)`.
"""
function kramerpairupblock!(a ::AbstractMatrix{C1},
                            theta ::AbstractMatrix{C2};
                            tolerance::Real = sqrt(eps(Float64))) where {C1<:Number, C2<:Number}
    @assert(promote_type(C1, C2) == C1)

    n, m = size(a)
    @debug "n = $n, m = $m"

    vectorqueue = Vector{C1}[a[:,i] for i in 1:m]
    vectorout = Vector{C1}[]
    @assert(mod(m, 2) == 0)


    for i in 1:(div(m, 2))
        sort!(vectorqueue, by=norm, rev=true)

        largestnorm = norm(vectorqueue[1])
        for (j, vec) in enumerate(vectorqueue)
          vectorqueue[j] /= largestnorm
        end

        psi1 = vectorqueue[1]
        psi2 = theta * conj(psi1)
        @assert(isapprox(dot(psi1, psi2), 0; atol=tolerance), "psi1 not orthogonal to psi2")
        normalize!(psi1)
        normalize!(psi2)

        push!(vectorout, psi1)
        push!(vectorout, psi2)

        newvectornorm = norm(vectorqueue[1])
        newvectorqueue = Vector{C1}[]
        for j in 2:length(vectorqueue)
            vec = vectorqueue[j]
            for psi in vectorout
                vec -= psi * dot(psi, vec)
            end
            push!(newvectorqueue, vec)
        end
        vectorqueue = newvectorqueue
    end

    let
        norms = [norm(vec) for vec in vectorqueue]
        if maximum(norms) > tolerance
            @warn "norms of remaining vectors exceed tolerance" norms tolerance
        end
    end
    for i in 1:m
        a[:, i] = vectorout[i]
    end
end
