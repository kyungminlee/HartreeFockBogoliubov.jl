export HFBSolver
export next_hfbamplitude,
       next_hfbamplitude!,
       next_hfbfield,
       next_hfbamplitude_threaded,
       next_hfbamplitude_threaded!,
       loop,
       loop_threaded,
       simpleupdate,
       isvalid

import LinearAlgebra

function eigh(mat ::Matrix{R}) where {R<:AbstractFloat}
    return (LinearAlgebra.eigen(LinearAlgebra.Symmetric(mat))...,)
end

function eigh(mat ::Matrix{C}) where {C<:Complex}
    return (LinearAlgebra.eigen(LinearAlgebra.Hermitian(mat))...,)
end


# Default eigensolver of a bosonic solver: paraunitary diagonalization of the
# Hamiltonian in the basis (b(k,1), b†(-k,1), b(k,2), b†(-k,2), ...)
function paraeigh(mat ::AbstractMatrix{<:Number}; momentum=nothing)
    return nambuparaunitaryeigen(mat; momentum=momentum)
end

_defaulteigensolver(::Fermionic) = eigh
_defaulteigensolver(::Bosonic) = paraeigh


"""
    HFBSolver{O}

Solver of the Hartree-Fock-Bogoliubov selfconsistency equations of a Hamiltonian
on a uniform momentum grid, at a given temperature.

# Members
* `hamiltonian ::FullHamiltonian{O}`: the interacting Hamiltonian
* `size ::Vector{Int}`: number of momentum points along each reciprocal lattice vector
* `temperature ::Float64`
* `momentumgrid ::Array{Vector{Float64}}`: momentum points, made by `momentumgrid`
* `hfbhamiltonian ::HFBHamiltonian{O}`: mean-field decomposition of `hamiltonian`
* `hfbcomputer ::HFBComputer{O}`: indexed (registry) form of `hfbhamiltonian`
* `greencollector ::Function`: accumulator of `ρ` and `t`, from [`make_greencollector`](@ref)
* `eigensolver ::Function`: function which takes a Hermitian matrix and
  returns `(eigenvalues, eigenvectors)`. For a bosonic Hamiltonian, it returns
  the eigenvalues of `ηH` and the paraunitary matrix of eigenmodes
  (see [`paraunitaryeigen`](@ref)).

The particle statistics is that of `hamiltonian`. The Hartree-Fock-Bogoliubov
Hamiltonian of a bosonic Hamiltonian must be positive definite at every
momentum of the grid, otherwise an `ArgumentError` is thrown. If the bosons
condense, use the methods of [`loop`](@ref) which take a condensate.
"""
mutable struct HFBSolver{O}
    # Originals
    hamiltonian ::FullHamiltonian{O}
    size ::Vector{Int}
    temperature ::Float64

    # Derivatives
    momentumgrid ::Array{Vector{Float64}}
    hfbhamiltonian ::HFBHamiltonian{O}
    hfbcomputer ::HFBComputer{O}
    greencollector ::Function

    # Optional
    eigensolver ::Function
end


"""
    HFBSolver(fullhamiltonian, size, temperature; eigensolver=nothing)

Construct an `HFBSolver` for `fullhamiltonian`.

# Arguments
* `fullhamiltonian ::FullHamiltonian{O}`
* `size ::AbstractVector{<:Integer}`: shape of the momentum grid. Its length must
  match the dimension of the unit cell, and all its elements must be positive.
* `temperature ::Real`: non-negative temperature

# Optional Arguments
* `eigensolver ::Union{Function, Nothing}=nothing`: function which takes a
  Hermitian matrix and returns `(eigenvalues, eigenvectors)`. With `nothing`,
  Hermitian diagonalization is used for a fermionic Hamiltonian, and
  paraunitary diagonalization (Colpa's method) for a bosonic one. The latter
  throws an `ArgumentError` if the matrix is not positive definite, which
  signals a condensate (see the methods of [`loop`](@ref) with a condensate).
"""
function HFBSolver(fullhamiltonian::FullHamiltonian{O},
                   size ::AbstractVector{<:Integer},
                   temperature ::Real;
                   eigensolver::Union{Function, Nothing}=nothing) ::HFBSolver{O} where {O}
    dim = dimension(fullhamiltonian.unitcell)
    if length(size) != dim
        throw(ArgumentError("dimension and size do not match: size=$(size)"))
    elseif !all((x) -> x > 0, size)
        throw(ArgumentError("size should be positive: size=$(size)"))
    elseif temperature < 0
        throw(ArgumentError("temperature should be non-negative"))
    end
    momentumgrid = Lattice.momentumgrid(fullhamiltonian.unitcell, size)
    hfbhamiltonian = HFB.HFBHamiltonian(fullhamiltonian)
    hfbcomputer = HFB.HFBComputer(hfbhamiltonian, temperature)
    greencollector = HFB.make_greencollector(hfbcomputer)
    if eigensolver === nothing
        eigensolver = _defaulteigensolver(fullhamiltonian.statistics)
    end
    return HFBSolver{O}(fullhamiltonian, size, temperature,
                        momentumgrid,
                        hfbhamiltonian, hfbcomputer, greencollector,
                        eigensolver)
end


# Diagonalize the Hamiltonian at `momentum`. The default bosonic eigensolver is
# told the momentum, so that it can report where the Hamiltonian is not positive definite.
function _eigensolve(solver ::HFBSolver, hk ::AbstractMatrix, momentum ::AbstractVector)
    if solver.eigensolver === paraeigh
        return paraeigh(hk; momentum=momentum)
    else
        return solver.eigensolver(hk)
    end
end


"""
    next_hfbamplitude!(next_hfbamplitude, solver, hfbfield)

Compute the HFB amplitudes `ρ` and `t` of the mean-field Hamiltonian defined by
`hfbfield`, and store them in `next_hfbamplitude`.
"""
function next_hfbamplitude!(next_hfbamplitude ::HFBAmplitude,
                            solver ::HFBSolver,
                            hfbfield ::HFBField)
    fill!(next_hfbamplitude.ρ, 0)
    fill!(next_hfbamplitude.t, 0)
    ham = make_hamiltonian(solver.hfbcomputer, hfbfield)
    for momentum in solver.momentumgrid
        hk = ham(momentum)
        (eivals, eivecs) = _eigensolve(solver, hk, momentum)
        solver.greencollector(momentum, eivals, eivecs, next_hfbamplitude)
    end
    next_hfbamplitude.ρ /= length(solver.momentumgrid)
    next_hfbamplitude.t /= length(solver.momentumgrid)
    next_hfbamplitude
end


"""
    next_hfbamplitude(solver, hfbfield)

Return the HFB amplitudes `ρ` and `t` of the mean-field Hamiltonian defined by
`hfbfield`.
"""
function next_hfbamplitude(solver ::HFBSolver,
                           hfbfield ::HFBField) ::HFBAmplitude
    next_hfbamplitude = make_hfbamplitude(solver.hfbcomputer)
    ham = make_hamiltonian(solver.hfbcomputer, hfbfield)
    for momentum in solver.momentumgrid
        hk = ham(momentum)
        (eivals, eivecs) = _eigensolve(solver, hk, momentum)
        solver.greencollector(momentum, eivals, eivecs, next_hfbamplitude)
    end
    next_hfbamplitude.ρ /= length(solver.momentumgrid)
    next_hfbamplitude.t /= length(solver.momentumgrid)
    return next_hfbamplitude
end


"""
    next_hfbamplitude(solver, hfbamplitude)

Return the HFB amplitudes of the mean-field Hamiltonian whose fields `Γ` and `Δ`
are produced by `hfbamplitude`.
"""
function next_hfbamplitude(solver ::HFBSolver,
                           hfbamplitude ::HFBAmplitude) ::HFBAmplitude
    hfbfield = make_hfbfield(solver.hfbcomputer, hfbamplitude)
    return next_hfbamplitude(solver, hfbfield)
end


"""
    next_hfbfield(solver, hfbfield)

Perform one step of the selfconsistency iteration: compute the HFB amplitudes of
the mean-field Hamiltonian defined by `hfbfield`, and return the mean field `Γ`
and `Δ` that they generate.
"""
function next_hfbfield(solver ::HFBSolver, hfbfield ::HFBField) ::HFBField
    nsf = make_hfbamplitude(solver.hfbcomputer)
    ham = make_hamiltonian(solver.hfbcomputer, hfbfield)
    for momentum in solver.momentumgrid
        hk = ham(momentum)
        (eivals, eivecs) = _eigensolve(solver, hk, momentum)
        solver.greencollector(momentum, eivals, eivecs, nsf)
    end
    nsf.ρ /= length(solver.momentumgrid)
    nsf.t /= length(solver.momentumgrid)
    return make_hfbfield(solver, nsf)
end


"""
    _collect_threaded(solver, ham)

Accumulate the Green's function contributions of all momenta in parallel.
Work is split into a fixed number of chunks, each with its own task and its own
accumulator. (Indexing accumulators by `Threads.threadid()` is unsafe: tasks may
migrate between threads, and `threadid()` can exceed `nthreads()`.)
Returns the per-chunk accumulators.
"""
function _collect_threaded(solver ::HFBSolver, ham)
    num_momentum = length(solver.momentumgrid)
    nchunks = max(1, min(Threads.nthreads(), num_momentum))
    chunks = Iterators.partition(1:num_momentum, cld(max(num_momentum, 1), nchunks))
    tasks = map(chunks) do chunk
        Threads.@spawn begin
            local local_nsf = make_hfbamplitude(solver)
            for idx_momentum in chunk
                momentum = solver.momentumgrid[idx_momentum]
                hk = ham(momentum)
                (eivals, eivecs) = _eigensolve(solver, hk, momentum)
                solver.greencollector(momentum, eivals, eivecs, local_nsf)
            end
            local_nsf
        end
    end
    return fetch.(tasks)
end


"""
    next_hfbamplitude_threaded(solver, hfbfield)

Same as [`next_hfbamplitude`](@ref), with the momentum sum done in parallel.
"""
function next_hfbamplitude_threaded(solver ::HFBSolver,
                                   hfbfield ::HFBField) ::HFBAmplitude
    nsf = make_hfbamplitude(solver.hfbcomputer)
    ham = make_hamiltonian(solver.hfbcomputer, hfbfield)

    threaded_nsf = _collect_threaded(solver, ham)

    for tnsf in threaded_nsf
        nsf.ρ += tnsf.ρ
        nsf.t += tnsf.t
    end

    nsf.ρ /= length(solver.momentumgrid)
    nsf.t /= length(solver.momentumgrid)
    return nsf
end



"""
    next_hfbamplitude_threaded!(next_hfbamplitude, solver, hfbfield)

Same as [`next_hfbamplitude!`](@ref), with the momentum sum done in parallel.
"""
function next_hfbamplitude_threaded!(next_hfbamplitude ::HFBAmplitude,
                                     solver ::HFBSolver,
                                     hfbfield ::HFBField)
    fill!(next_hfbamplitude.ρ, 0)
    fill!(next_hfbamplitude.t, 0)
    ham = make_hamiltonian(solver.hfbcomputer, hfbfield)

    threaded_nsf = _collect_threaded(solver, ham)

    for tnsf in threaded_nsf
        next_hfbamplitude.ρ += tnsf.ρ
        next_hfbamplitude.t += tnsf.t
    end

    next_hfbamplitude.ρ /= length(solver.momentumgrid)
    next_hfbamplitude.t /= length(solver.momentumgrid)
    return next_hfbamplitude
end


"""
    simpleupdate(sol, newsol)

Overwrite the mean field `sol` with `newsol` (i.e. update without mixing), and
return `sol`. This is the default `update` of [`loop`](@ref).
"""
function simpleupdate(sol::HFBField, newsol ::HFBField) ::HFBField
    # Tested anyway by the assignment
    sol.Γ[:] = newsol.Γ[:]
    sol.Δ[:] = newsol.Δ[:]
    sol
end



_noop(x...) = nothing


# Largest absolute change of the mean field, from the saved (Γ, Δ) to `hfbfield`
function _maxchange(previous_Γ ::AbstractVector, previous_Δ ::AbstractVector, hfbfield ::HFBField)
    change = 0.0
    for (x, y) in zip(previous_Γ, hfbfield.Γ)
        change = max(change, abs(y - x))
    end
    for (x, y) in zip(previous_Δ, hfbfield.Δ)
        change = max(change, abs(y - x))
    end
    return change
end


function _loop(next! ::Function,
               solver ::HFBSolver,
               hfbfield ::HFBField,
               run ::Integer,
               update ::Function,
               precondition ::Function,
               callback ::Function,
               tolerance ::Real)
    if tolerance < 0
        throw(ArgumentError("tolerance must be non-negative"))
    end
    hfbamplitude = make_hfbamplitude(solver)
    new_hfbfield = make_hfbfield(solver)
    previous_Γ = copy(hfbfield.Γ)
    previous_Δ = copy(hfbfield.Δ)
    for i in 1:run
        precondition(hfbfield)
        copyto!(previous_Γ, hfbfield.Γ)
        copyto!(previous_Δ, hfbfield.Δ)
        next!(hfbamplitude, solver, hfbfield)
        compute_hfbfield!(new_hfbfield, solver.hfbcomputer, hfbamplitude)
        update(hfbfield, new_hfbfield)
        change = _maxchange(previous_Γ, previous_Δ, hfbfield)
        if applicable(callback, i, run, change)
            callback(i, run, change)
        else
            callback(i, run)
        end
        if tolerance > 0 && change <= tolerance
            break
        end
    end
    (hfbamplitude, hfbfield)
end


"""
    loop(solver, hfbfield, run; update=simpleupdate, precondition=identity, callback=_noop, tolerance=0)

Perform selfconsistency loop a number of times with the given precondition and given update functions.

In every iteration, the change of the mean field is measured as the largest
absolute difference of the elements of `Γ` and `Δ` of `hfbfield` before and after
`update`. If `tolerance` is positive, the loop stops as soon as the change is not
larger than `tolerance`. With the default `tolerance=0`, exactly `run` iterations
are performed.

# Arguments
* `solver ::HFBSolver{T}`
* `hfbfield ::HFBField`: starting mean field, updated in place
* `run::Integer`: (maximum) number of iterations

# Optional Arguments
* `update::Function=simpleupdate`
* `precondition::Function=identity`: on target field
* `callback::Function=_noop`: Function called after every update as
  `callback(i, run, change)` if it accepts three arguments, and as `callback(i, run)`
  otherwise. Here `i` is the iteration number and `change` is the change of the
  mean field in that iteration. The callback is also called for the iteration at
  which the loop stops, so the last `i` and `change` tell when and whether the
  loop has converged.
* `tolerance::Real=0`: stop when the change of the mean field is `tolerance` or less.

# Returns
`(hfbamplitude, hfbfield)`, where `hfbamplitude` is the amplitude computed in
the last iteration, and `hfbfield` is the (updated) input field.
"""
function loop(solver ::HFBSolver,
              hfbfield ::HFBField,
              run::Integer;
              update::Function=simpleupdate,
              precondition::Function=identity,
              callback::Function=_noop,
              tolerance::Real=0)
    return _loop(next_hfbamplitude!, solver, hfbfield, run,
                 update, precondition, callback, tolerance)
end


"""
    loop_threaded(solver, hfbfield, run; update=simpleupdate, precondition=identity, callback=_noop, tolerance=0)

Same as [`loop`](@ref), with the momentum sum of every iteration done in parallel.

# Arguments
* `solver ::HFBSolver{T}`
* `hfbfield ::HFBField`: starting mean field, updated in place
* `run::Integer`: (maximum) number of iterations

# Optional Arguments
* `update::Function=simpleupdate`
* `precondition::Function=identity`
* `callback::Function=_noop`: Function called after every update as
  `callback(i, run, change)` or `callback(i, run)`. See [`loop`](@ref).
* `tolerance::Real=0`: stop when the change of the mean field is `tolerance` or less.
"""
function loop_threaded(solver ::HFBSolver,
                       hfbfield ::HFBField,
                       run ::Integer;
                       update::Function=simpleupdate,
                       precondition::Function=identity,
                       callback::Function=_noop,
                       tolerance::Real=0)
    return _loop(next_hfbamplitude_threaded!, solver, hfbfield, run,
                 update, precondition, callback, tolerance)
end


# ===== Functions from HFBComputer
for fname in [:make_hfbamplitude,
              :make_hfbfield,
              :make_hoppingmatrix, :make_Gammamatrix, :make_Deltamatrix, :make_pairingmatrix,
              :make_hamiltonian,
              :make_greencollector,
              :make_hint,
              :randomize!,
              :freeze,
              :isvalid
              ]
    @eval begin
        $fname(solver::HFBSolver, args...) = ($fname)(solver.hfbcomputer, args...)
    end
end
