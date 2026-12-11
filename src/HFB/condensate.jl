export condensateamplitude,
       condensateenergy,
       condensategradient,
       solvecondensate

# A condensate is the expectation value φ(i) = <b(i)> of the boson of orbital i,
# the same in every unit cell. With b = φ + (fluctuation), the expectation value
# of the Hamiltonian in a Gaussian state is that of the state without the
# condensate, with the amplitudes
#
#   ρ(i,j) = ρ̃(i,j) + φ(i) conj(φ(j)),    t(i,j) = t̃(i,j) + φ(i) φ(j),
#
# except that the term of the interaction with four condensate factors is
# counted three times (direct, exchange, and pairing) instead of once. With
# ψ = (φ(1), conj(φ(1)), φ(2), conj(φ(2)), ...), and H[A] the Hamiltonian matrix
# at zero momentum built from the amplitudes A, which is H₀ + Hint[A] with
# Hint linear in A, the energy per unit cell is therefore
#
#   e = e[ρ̃, t̃] + (1/2) ψ† (H₀ + Hint[ρ̃, t̃] + (1/6) Hint[φ]) ψ.
#
# Its derivative with respect to ρ̃ and t̃ is the Hamiltonian of the fluctuations,
# H₀ + Hint[ρ, t], and its derivative with respect to conj(φ) is
#
#   g = (H₀ + Hint[ρ̃, t̃] + (1/3) Hint[φ]) ψ.

function _requirebosonic(computer ::HFBComputer)
    if !isa(computer.statistics, Bosonic)
        throw(ArgumentError("a condensate requires a bosonic Hamiltonian"))
    end
end

function _checkcondensate(computer ::HFBComputer, condensate ::AbstractVector{<:Number})
    _requirebosonic(computer)
    norb = numorbitals(computer.unitcell)
    if length(condensate) != norb
        throw(ArgumentError(
            "length of condensate ($(length(condensate))) should be the number of orbitals ($(norb))"))
    end
end

function _nambucondensate(condensate ::AbstractVector{<:Number})
    ψ = Vector{ComplexF64}(undef, 2 * length(condensate))
    for (i, φ) in enumerate(condensate)
        ψ[2*i-1] = φ
        ψ[2*i] = conj(φ)
    end
    return ψ
end

# Zero momentum Hamiltonian matrix built from `hfbamplitude` + `weight` × (amplitude of the condensate)
function _condensatematrix(computer ::HFBComputer,
                           hfbamplitude ::HFBAmplitude,
                           condensate ::AbstractVector{<:Number},
                           weight ::Real)
    total = hfbamplitude + weight * condensateamplitude(computer, condensate)
    ham = make_hamiltonian(computer, make_hfbfield(computer, total))
    return ham(zeros(Float64, dimension(computer.unitcell)))
end


"""
    condensateamplitude(computer, condensate)
    condensateamplitude(solver, condensate)

Return the `HFBAmplitude` of a condensate: `ρ(i,j) = φ(i) conj(φ(j))` and
`t(i,j) = φ(i) φ(j)`, where `φ(i) = condensate[i]` is the expectation value
`<b(i)>` of the boson of orbital `i`, the same in every unit cell.

The amplitudes of a state with a condensate are the sum of this and the
amplitudes of the fluctuations (see [`next_hfbamplitude`](@ref)), and its mean
field is `make_hfbfield` of the sum.
"""
function condensateamplitude(computer ::HFBComputer, condensate ::AbstractVector{<:Number})
    _checkcondensate(computer, condensate)
    return make_hfbamplitude(computer,
                             (idx, i, j, r) -> condensate[i] * conj(condensate[j]),
                             (idx, i, j, r) -> condensate[i] * condensate[j])
end


"""
    condensateenergy(computer, hfbamplitude, condensate)
    condensateenergy(solver, hfbamplitude, condensate)

Return the energy per unit cell that the condensate adds to the energy of the
fluctuations, whose amplitudes are `hfbamplitude`: the energy of the condensate
by itself (the hoppings, the fixed pairings, and the interactions, with every
operator replaced by its expectation value), and the interaction between the
condensate and the fluctuations.

With `make_hfbamplitude(computer)` (zeros) as `hfbamplitude`, this is the
Gross-Pitaevskii energy functional.
"""
function condensateenergy(computer ::HFBComputer,
                          hfbamplitude ::HFBAmplitude,
                          condensate ::AbstractVector{<:Number})
    _checkcondensate(computer, condensate)
    ψ = _nambucondensate(condensate)
    H = _condensatematrix(computer, hfbamplitude, condensate, 1/6)
    return real(dot(ψ, H, ψ)) / 2
end


"""
    condensategradient(computer, hfbamplitude, condensate)
    condensategradient(solver, hfbamplitude, condensate)

Return the derivative of the energy per unit cell with respect to the complex
conjugate of the condensate, with the amplitudes of the fluctuations
`hfbamplitude` kept fixed. It is zero at a stationary condensate; this is the
generalized Gross-Pitaevskii equation.
"""
function condensategradient(computer ::HFBComputer,
                            hfbamplitude ::HFBAmplitude,
                            condensate ::AbstractVector{<:Number})
    _checkcondensate(computer, condensate)
    ψ = _nambucondensate(condensate)
    H = _condensatematrix(computer, hfbamplitude, condensate, 1/3)
    return (H * ψ)[1:2:end]
end


"""
    solvecondensate(computer, hfbamplitude, condensate; tolerance=1E-10, maxiter=100)
    solvecondensate(solver, hfbamplitude, condensate; tolerance=1E-10, maxiter=100)

Return the condensate which minimizes the energy with the amplitudes of the
fluctuations `hfbamplitude` kept fixed, starting from `condensate`, with
Newton's method and a line search. The iteration stops when no element of
[`condensategradient`](@ref) is larger than `tolerance` in absolute value;
an error is thrown if this is not reached within `maxiter` iterations, which
happens, for example, when the energy is not bounded from below (when the
interaction does not keep the density of every orbital finite).

Zero is always a stationary point, so the starting `condensate` should not be
zero. The overall phase of the condensate is arbitrary unless the Hamiltonian
has fixed pairing terms, and stays close to that of the starting point.
"""
function solvecondensate(computer ::HFBComputer,
                         hfbamplitude ::HFBAmplitude,
                         condensate ::AbstractVector{<:Number};
                         tolerance ::Real=1E-10,
                         maxiter ::Integer=100)
    _checkcondensate(computer, condensate)
    if tolerance <= 0
        throw(ArgumentError("tolerance must be positive"))
    end
    norb = length(condensate)
    tocomplex(x) = complex.(x[1:norb], x[norb+1:end])
    energy(x) = condensateenergy(computer, hfbamplitude, tocomplex(x))
    function gradient(x)
        g = condensategradient(computer, hfbamplitude, tocomplex(x))
        return 2 * vcat(real.(g), imag.(g))
    end

    x = Vector{Float64}(vcat(real.(condensate), imag.(condensate)))
    G = gradient(x)
    converged = maximum(abs, G) <= 2 * tolerance
    for _ in 1:maxiter
        converged && break
        # The gradient is a cubic polynomial, so that central differences are
        # exact up to rounding.
        h = 1E-4 * max(1.0, maximum(abs, x))
        hessian = zeros(Float64, (2*norb, 2*norb))
        for a in 1:2*norb
            step = zeros(Float64, 2*norb)
            step[a] = h
            hessian[:, a] = (gradient(x + step) - gradient(x - step)) / (2 * h)
        end
        (λ, V) = eigen(Symmetric((hessian + transpose(hessian)) / 2))
        # Descend along every direction with a curvature; a flat direction
        # (the overall phase) is left alone.
        floor = 1E-9 * max(maximum(abs, λ), 1E-300)
        coefficients = transpose(V) * G
        direction = zeros(Float64, 2*norb)
        for a in 1:2*norb
            if abs(λ[a]) > floor
                direction -= V[:, a] * (coefficients[a] / abs(λ[a]))
            end
        end
        slope = dot(G, direction)
        e0 = energy(x)
        scale = 1.0
        xnew = x + direction
        # Close to the minimum the decrease of the energy is below its rounding error.
        slack = 1E-13 * max(1.0, abs(e0), sum(abs2, x))
        while energy(xnew) > e0 + 1E-4 * scale * slope + slack && scale > 1E-12
            scale /= 2
            xnew = x + scale * direction
        end
        x = xnew
        G = gradient(x)
        converged = maximum(abs, G) <= 2 * tolerance
    end
    if !converged
        error("solvecondensate did not converge in $(maxiter) iterations " *
              "(gradient $(maximum(abs, G) / 2)); " *
              "the energy may not be bounded from below")
    end
    return tocomplex(x)
end


"""
    hfbgrandpotential(solver, hfbfield, condensate)

Grand potential of the Gaussian state with a condensate: the thermal state of
the fluctuations is that of the Bogoliubov-de Gennes Hamiltonian built from
`hfbfield` (the mean field of the fluctuations and the condensate together),
and `condensate[i]` is the expectation value of the boson of orbital `i`.

Returns `(E, S, Ω)` as the method without a condensate does, with the energy
of the condensate and its interaction with the fluctuations
([`condensateenergy`](@ref)) included. The result is variational in both
`hfbfield` and `condensate`.
"""
function hfbgrandpotential(solver ::HFBSolver,
                           hfbfield ::HFBField,
                           condensate ::AbstractVector{<:Number})
    computer = solver.hfbcomputer
    _checkcondensate(computer, condensate)
    fluctuation = next_hfbamplitude(solver, hfbfield)
    (E, S, Ω) = hfbfreeenergy(solver, hfbfield, make_hfbfield(computer, fluctuation))
    ec = condensateenergy(computer, fluctuation, condensate)
    return (E + ec * length(solver.momentumgrid), S, Ω + ec)
end


function _loop(next! ::Function,
               solver ::HFBSolver,
               hfbfield ::HFBField,
               condensate ::Vector{ComplexF64},
               run ::Integer,
               update ::Function,
               precondition ::Function,
               callback ::Function,
               tolerance ::Real)
    if tolerance < 0
        throw(ArgumentError("tolerance must be non-negative"))
    end
    computer = solver.hfbcomputer
    _checkcondensate(computer, condensate)
    hfbamplitude = make_hfbamplitude(solver)
    new_hfbfield = make_hfbfield(solver)
    previous_Γ = copy(hfbfield.Γ)
    previous_Δ = copy(hfbfield.Δ)
    for i in 1:run
        precondition(hfbfield)
        copyto!(previous_Γ, hfbfield.Γ)
        copyto!(previous_Δ, hfbfield.Δ)
        next!(hfbamplitude, solver, hfbfield)
        new_condensate = solvecondensate(computer, hfbamplitude, condensate)
        compute_hfbfield!(new_hfbfield, computer,
                          hfbamplitude + condensateamplitude(computer, new_condensate))
        update(hfbfield, new_hfbfield)
        change = max(_maxchange(previous_Γ, previous_Δ, hfbfield),
                     maximum(abs, new_condensate - condensate))
        copyto!(condensate, new_condensate)
        if applicable(callback, i, run, change)
            callback(i, run, change)
        else
            callback(i, run)
        end
        if tolerance > 0 && change <= tolerance
            break
        end
    end
    (hfbamplitude, hfbfield, condensate)
end


"""
    loop(solver, hfbfield, condensate, run; update=simpleupdate, precondition=identity, callback=_noop, tolerance=0)

Selfconsistency loop of a bosonic Hamiltonian with a condensate.
`condensate[i]` is the expectation value `<b(i)>` of the boson of orbital `i`,
the same in every unit cell, and `hfbfield` is the mean field of the
fluctuations and the condensate together. Both are updated in place, so
`condensate` has to be a `Vector{ComplexF64}`. Every iteration

1. computes the amplitudes of the fluctuations from the Bogoliubov-de Gennes
   Hamiltonian of `hfbfield` ([`next_hfbamplitude!`](@ref)),
2. minimizes the energy with respect to the condensate, with those amplitudes
   kept fixed ([`solvecondensate`](@ref)),
3. updates `hfbfield` with the mean field of the sum of the amplitudes of the
   fluctuations and of the condensate ([`condensateamplitude`](@ref)).

The change of an iteration is the larger of the change of the mean field and
that of the condensate. The other arguments are those of the method without a
condensate.

The chemical potential is part of the Hamiltonian (an on-site hopping), and
is kept fixed. A starting point is, for example,

```julia
condensate = solvecondensate(solver, make_hfbamplitude(solver), guess)   # Gross-Pitaevskii
condensate *= 1.1
hfbfield = make_hfbfield(solver, condensateamplitude(solver, condensate))
```

Without the fluctuations, the Bogoliubov-de Gennes Hamiltonian of the
Gross-Pitaevskii condensate has a zero mode at zero momentum, and it is not
positive definite for a smaller condensate; hence the factor. An
`ArgumentError` is thrown if the Hamiltonian of an iteration is not positive
definite or has a zero mode, and an error if the energy has no minimum with
respect to the condensate ([`solvecondensate`](@ref)).

The selfconsistent Hartree-Fock-Bogoliubov spectrum has a gap, unlike the
exact one (the approximation is conserving, not gapless). A condensate with a
nonzero momentum is not supported; enlarge the unit cell so that it is the
same in every unit cell.

# Returns
`(hfbamplitude, hfbfield, condensate)`, where `hfbamplitude` holds the
amplitudes of the fluctuations (without the condensate) of the last iteration,
and `hfbfield` and `condensate` are the (updated) inputs.
"""
function loop(solver ::HFBSolver,
              hfbfield ::HFBField,
              condensate ::Vector{ComplexF64},
              run ::Integer;
              update ::Function=simpleupdate,
              precondition ::Function=identity,
              callback ::Function=_noop,
              tolerance ::Real=0)
    return _loop(next_hfbamplitude!, solver, hfbfield, condensate, run,
                 update, precondition, callback, tolerance)
end


"""
    loop_threaded(solver, hfbfield, condensate, run; update=simpleupdate, precondition=identity, callback=_noop, tolerance=0)

Same as [`loop`](@ref) with a condensate, with the momentum sum of every
iteration done in parallel.
"""
function loop_threaded(solver ::HFBSolver,
                       hfbfield ::HFBField,
                       condensate ::Vector{ComplexF64},
                       run ::Integer;
                       update ::Function=simpleupdate,
                       precondition ::Function=identity,
                       callback ::Function=_noop,
                       tolerance ::Real=0)
    return _loop(next_hfbamplitude_threaded!, solver, hfbfield, condensate, run,
                 update, precondition, callback, tolerance)
end


for fname in [:condensateamplitude, :condensateenergy, :condensategradient]
    @eval begin
        $fname(solver ::HFBSolver, args...) = ($fname)(solver.hfbcomputer, args...)
    end
end

function solvecondensate(solver ::HFBSolver, args...; kwargs...)
    return solvecondensate(solver.hfbcomputer, args...; kwargs...)
end
