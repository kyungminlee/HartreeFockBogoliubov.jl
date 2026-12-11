export fermidirac
export boseeinstein
export ParticleStatistics, Fermionic, Bosonic
export paraunitaryeigen

using LinearAlgebra

"""
    ParticleStatistics

Supertype of the quantum statistics of the particles of a Hamiltonian:
[`Fermionic`](@ref) or [`Bosonic`](@ref).
"""
abstract type ParticleStatistics end

"""
    Fermionic()

Fermi statistics: the creation and annihilation operators anticommute.
This is the default of every Hamiltonian.
"""
struct Fermionic <: ParticleStatistics end

"""
    Bosonic()

Bose statistics: the creation and annihilation operators commute.
A Hamiltonian marked `Bosonic()` is decomposed and solved by the bosonic
Hartree-Fock-Bogoliubov theory. A condensate (a nonzero expectation value of
a single boson operator) which is the same in every unit cell is supported by
the methods of `HFB.loop` which take a condensate.
"""
struct Bosonic <: ParticleStatistics end

# Name used when a statistics is written to a file, and its inverse.
statisticsname(::Fermionic) = "Fermionic"
statisticsname(::Bosonic) = "Bosonic"
function parsestatistics(name ::AbstractString)
    if name == "Fermionic"
        return Fermionic()
    elseif name == "Bosonic"
        return Bosonic()
    else
        throw(ArgumentError("unknown particle statistics $(name)"))
    end
end

"""
    fermidirac(temperature; ttol, etol)

Return the Fermi-Dirac distribution function for the given temperature.
For energy whose absolute value is less than `etol`, return 0.5.
"""
function fermidirac(temperature ::T;
                    ttol::T=eps(T),
                    etol::T=sqrt(eps(T))) where {T <:AbstractFloat}
    if ttol < 0
        throw(ArgumentError("ttol should be non-negative"))
    elseif etol < 0
        throw(ArgumentError("etol should be non-negative"))
    elseif temperature < 0
        throw(ArgumentError("temperature should be non-negative"))
    end
    if temperature < ttol
        function(e ::T)
            if e <= -etol
                return T(1)
            elseif e < etol
                return T(0.5)
            else
                return T(0)
            end
        end
    else
        beta = 1.0 / temperature
        function(e ::T)
            return T(1 / (exp(beta * e) + 1))
        end
    end
end


"""
    fermidirac(temperature::Integer; ttol, etol)

Return the Fermi-Dirac distribution function for the given temperature.
For energy whose absolute value is less than `etol`, return 0.5.
"""
function fermidirac(temperature ::T;
                    ttol::Float64=eps(Float64),
                    etol::Float64=sqrt(eps(Float64))) where {T <:Integer}
    if ttol < 0
        throw(ArgumentError("ttol should be non-negative"))
    elseif etol < 0
        throw(ArgumentError("etol should be non-negative"))
    elseif temperature < 0
        throw(ArgumentError("temperature should be non-negative"))
    end
    if temperature == 0
        function(e ::Float64)
            if e <= -etol
                return 1.0
            elseif e < etol
                return 0.5
            else
                return 0.0
            end
        end
    else
        beta = 1 / Float64(temperature)
        function(e ::Float64)
            return 1 / (exp(beta * e) + 1)
        end
    end
end


"""
    boseeinstein(temperature; ttol)

Return the Bose-Einstein distribution function `e -> 1 / (exp(e / temperature) - 1)`
for the given temperature. It is defined for positive energy only, and throws a
`DomainError` otherwise. For temperature less than `ttol`, it returns zero.
"""
function boseeinstein(temperature ::Real;
                      ttol ::Real=eps(Float64))
    if ttol < 0
        throw(ArgumentError("ttol should be non-negative"))
    elseif temperature < 0
        throw(ArgumentError("temperature should be non-negative"))
    end
    if temperature < ttol
        function(e ::Real)
            e > 0 || throw(DomainError(e, "Bose-Einstein distribution requires positive energy"))
            return 0.0
        end
    else
        beta = 1 / Float64(temperature)
        function(e ::Real)
            e > 0 || throw(DomainError(e, "Bose-Einstein distribution requires positive energy"))
            return 1 / expm1(beta * e)
        end
    end
end


"""
    paraunitaryeigen(H; momentum=nothing)

Diagonalize the positive definite Hermitian matrix `H` of a quadratic bosonic
Hamiltonian `(1/2) ψ† H ψ` by a paraunitary transformation, with Colpa's method.

`H` is of size `(2n, 2n)`, in the basis `ψ = (b_1, …, b_n, b†_1, …, b†_n)`, so
that the commutators of the basis operators are `η = diag(1, …, 1, -1, …, -1)`.

# Returns
`(E, T)`, where `E` is a vector of `2n` positive energies and `T` is a
`(2n, 2n)` matrix with `T' * H * T ≈ Diagonal(E)` and `T' * η * T ≈ η`. The
first `n` and the last `n` elements of `E` are each sorted in increasing
order. If `H` has the particle-hole structure of a Bogoliubov-de Gennes matrix
at a momentum equivalent to its opposite, the two halves of `E` are equal.

Throws an `ArgumentError` if `H` is not positive definite, or is singular to
within rounding (a zero mode). This happens, for
example, when the chemical potential is not below the bottom of the band: the
bosons would condense, and the Hamiltonian has to be solved with a condensate
(see `HFB.loop`). If `momentum` is given, it is included in the error message.
"""
function paraunitaryeigen(H ::AbstractMatrix{<:Number}; momentum=nothing)
    (m, m2) = size(H)
    if m != m2 || isodd(m)
        throw(ArgumentError("H must be a square matrix of even size"))
    end
    n = div(m, 2)
    chol = cholesky(Hermitian(Matrix{ComplexF64}(H)); check=false)
    # A matrix with a zero mode can pass the factorization by rounding, with a
    # pivot which is only noise; its quasiparticles would be meaningless.
    if !issuccess(chol) || !_haspivots(chol.U)
        place = momentum === nothing ? "" : " at momentum $(momentum)"
        throw(ArgumentError(
            "the quadratic Hamiltonian is not positive definite$(place); " *
            "this signals a condensate, or a condensate which is too small " *
            "(see the methods of `loop` with a condensate)"))
    end
    K = chol.U    # H = K' K
    η = Diagonal(vcat(ones(n), -ones(n)))
    (L, U) = eigen(Hermitian(K * η * K'))
    # K η K' has n positive and n negative eigenvalues (Sylvester's law of inertia)
    order = vcat(n+1:2*n, n:-1:1)
    L = L[order]
    U = U[:, order]
    E = abs.(L)
    T = (K \ U) * Diagonal(sqrt.(E))
    return (E, T)
end


function _haspivots(K ::AbstractMatrix{<:Number})
    pivots = [abs2(K[i, i]) for i in 1:size(K, 1)]
    return minimum(pivots) > 1E-12 * maximum(pivots)
end


# Paraunitary diagonalization in the interleaved basis
# (b(k,1), b†(-k,1), b(k,2), b†(-k,2), ...) of the HFB module. Returns the
# eigenvalues of ηH, i.e. `n` positive and then `n` negative energies, and the
# paraunitary matrix of the matching eigenmodes.
function nambuparaunitaryeigen(H ::AbstractMatrix{<:Number}; momentum=nothing)
    n = div(size(H, 1), 2)
    perm = vcat(1:2:2*n, 2:2:2*n)
    (E, Tb) = paraunitaryeigen(H[perm, perm]; momentum=momentum)
    T = similar(Tb)
    T[perm, :] = Tb
    return (vcat(E[1:n], -E[n+1:end]), T)
end


# Occupation of the Nambu eigenmodes: for a fermion the Fermi-Dirac function;
# for a boson n(e) for a positive energy mode and 1 + n(-e) for a negative one.
nambuoccupation(::Fermionic, temperature ::Real) = fermidirac(temperature)
function nambuoccupation(::Bosonic, temperature ::Real)
    bose = boseeinstein(temperature)
    return function(e ::Real)
        return e > 0 ? bose(e) : 1 + bose(-e)
    end
end
