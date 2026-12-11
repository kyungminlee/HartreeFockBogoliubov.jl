export hfbgrandpotential
export hfbfreeenergy

# Eigenmodes of the Hartree-Fock-Bogoliubov Hamiltonian at momentum `k`
_modes(::Fermionic, H ::AbstractMatrix, k) = (eigen(Hermitian(H))...,)
_modes(::Bosonic, H ::AbstractMatrix, k) = nambuparaunitaryeigen(H; momentum=k)

# Entropy of the eigenmodes with eigenvalues `e` and occupations `f`.
# Both the positive and the negative modes are included, so that every
# quasiparticle is counted once in the sum over a momentum grid.
function _entropy(::Fermionic, e ::AbstractVector, f ::AbstractVector)
    # f log f + (1-f) log(1-f), the second term coming from the opposite mode
    fp = [max(x, sqrt(eps(Float64))) for x in f]
    return -sum( fp .* log.(fp) )
end

function _entropy(::Bosonic, e ::AbstractVector, f ::AbstractVector)
    # (1+n) log(1+n) - n log n, with f = n for e > 0 and f = 1+n for e < 0
    S = zero(Float64)
    for (ei, fi) in zip(e, f)
        if fi > 0
            S -= sign(ei) * fi * log(fi)
        end
    end
    return S
end


raw"""
    hfbfreeenergy_naive(solver, hfbfield)

Compute Ω = E - T S
where
```math
E = \mathrm{Tr}\left[ (T + \frac{1}{2} \Gamma) \rho + \frac{1}{2} \Delta t^{\dagger} \right]
```
```math
S = - \sum_{i} f_i \log f_i
```
Here i runs through all nambu indices. For bosons, the summand of `S` is
multiplied by the sign of the eigenvalue of the mode `i`.

**Should not be used**, since (Γ, Δ) and (ρ, t) are not self-consistent.
"""
function hfbfreeenergy_naive(solver::HFBSolver{O},
                             tf::HFBField) where {O}
    fermi = solver.hfbcomputer.fermi
    statistics = solver.hfbcomputer.statistics
    norb = numorbitals(solver.hfbcomputer.unitcell)

    computeH = make_hamiltonian(solver.hfbcomputer, tf)
    computeT = make_hoppingmatrix(solver.hfbcomputer)
    computeΓ = make_Gammamatrix(solver.hfbcomputer, tf)
    computeΔ = make_Deltamatrix(solver.hfbcomputer, tf)
    computeP = make_pairingmatrix(solver.hfbcomputer)

    E_T = zero(Float64)
    E_Γ = zero(Float64)
    E_Δ = zero(Float64)
    E_P = zero(Float64)
    S = zero(Float64)
    for k in solver.momentumgrid
        H = computeH(k)
        T = computeT(k)
        Γ = computeΓ(k)
        Δ = computeΔ(k)
        P = computeP(k)

        (eigenvalues, eigenvectors) = _modes(statistics, H, k)
        f = [fermi(e) for e in eigenvalues]
        ψ = reshape(eigenvectors, (2, norb, 2*norb))
        u = ψ[1, :, :]
        v = ψ[2, :, :]

        uf = u * Diagonal(f)
        ρmat = uf * (u')
        tmat = uf * (v')
        for i=1:norb, j=1:norb
            E_T += real( T[i,j] * ρmat[j,i] )
            E_Γ += real( Γ[i,j] * ρmat[j,i] )
            E_Δ += real( Δ[i,j] * conj(tmat[i,j]) )
            E_P += real( P[i,j] * conj(tmat[i,j]) )
        end
        # f already contains both positive and negative energy states
        S += _entropy(statistics, eigenvalues, f)
    end
    # the fixed pairing terms are part of the Hamiltonian: no factor 1/2
    E = E_T + E_P + 0.5 * E_Γ + 0.5 * E_Δ
    F = E - solver.hfbcomputer.temperature * S
    Ω = F / length(solver.momentumgrid)
    return (E,S,Ω)
end


"""
    hfbfreeenergy(solver, hfbfield; update=simpleupdate)
    hfbfreeenergy(solver, hfbfield, newhfbfield)

Compute the energy, entropy, and grand potential of the thermal state of the
Bogoliubov-de Gennes Hamiltonian built from `hfbfield`, with the interaction
energy evaluated using the mean fields `newhfbfield`.

In the two-argument form, `newhfbfield` is obtained from `hfbfield` by one
self-consistency step: the amplitudes of the thermal state are turned into
mean fields, which are merged into a copy of `hfbfield` by
`update(field, newfield)`.

Returns `(E, S, Ω)`: the total energy and entropy summed over the momentum
grid, and the grand potential `(E - T S)` per unit cell.

For a bosonic Hamiltonian the energy is given by the same expression
(`Γ` and `Δ` carrying the bosonic signs), and the entropy is
`Σ [(1+n) log(1+n) - n log n]` over the quasiparticle modes, with `n` their
Bose-Einstein occupations. For a quadratic Hamiltonian with quasiparticle
energies `E` this makes the grand potential the sum of `T log(1 - exp(-E/T))`
and the zero-point energy. No condensate is included; see
`hfbgrandpotential(solver, hfbfield, condensate)` for a state with one.

# Arguments
* `solver ::HFBSolver`
* `hfbfield ::HFBField`: fields which define the state
* `newhfbfield ::HFBField`: fields used for the interaction energy

# Optional Arguments
* `update ::Function=simpleupdate`: in-place update `update(field, newfield)`
"""
function hfbfreeenergy(solver::HFBSolver,
                       hfbfield::HFBField;
                       update::Function=simpleupdate)
    newhfbfield = let
        newhfbamplitude = next_hfbamplitude(solver, hfbfield)
        newhfbfield = deepcopy(hfbfield)
        update(newhfbfield, make_hfbfield(solver, newhfbamplitude))
        newhfbfield
    end
    return hfbfreeenergy(solver, hfbfield, newhfbfield)
end

function hfbfreeenergy(solver::HFBSolver,
                       tf::HFBField,
                       ntf::HFBField)
    fermi = solver.hfbcomputer.fermi
    statistics = solver.hfbcomputer.statistics
    norb = numorbitals(solver.hamiltonian.unitcell)

    # compute H with old solution, Γ and Δ with new solution
    computeH = make_hamiltonian(solver.hfbcomputer, tf)
    computeT = make_hoppingmatrix(solver.hfbcomputer)
    computeΓ = make_Gammamatrix(solver.hfbcomputer, ntf)
    computeΔ = make_Deltamatrix(solver.hfbcomputer, ntf)
    computeP = make_pairingmatrix(solver.hfbcomputer)

    E_T = zero(Float64)
    E_Γ = zero(Float64)
    E_Δ = zero(Float64)
    E_P = zero(Float64)
    S = zero(Float64)
    for k in solver.momentumgrid
        H = computeH(k)
        T = computeT(k)
        Γ = computeΓ(k)
        Δ = computeΔ(k)
        P = computeP(k)

        (eigenvalues, eigenvectors) = _modes(statistics, H, k)
        f = [fermi(e) for e in eigenvalues]
        ψ = reshape(eigenvectors, (2, norb, 2*norb))
        u = ψ[1, :, :]
        v = ψ[2, :, :]

        uf = u * Diagonal(f)
        ρmat = uf * (u')
        tmat = uf * (v')

        for i=1:norb, j=1:norb
            E_T += real( T[i,j] * ρmat[j,i] )
            E_Γ += real( Γ[i,j] * ρmat[j,i] )
            E_Δ += real( Δ[i,j] * conj(tmat[i,j]) )
            E_P += real( P[i,j] * conj(tmat[i,j]) )
        end
        # f already contains both positive and negative energy states
        S += _entropy(statistics, eigenvalues, f)
    end
    # the fixed pairing terms are part of the Hamiltonian: no factor 1/2
    E = E_T + E_P + 0.5 * E_Γ + 0.5 * E_Δ
    F = E - solver.hfbcomputer.temperature * S
    Ω = F / length(solver.momentumgrid)
    return (E,S,Ω)
end


"""
    hfbgrandpotential(solver, hfbfield)

Grand potential of the Gaussian state defined by the mean field `hfbfield`,
that is, of the thermal state of the Bogoliubov-de Gennes Hamiltonian built
from `hfbfield`. The energy is the expectation value of the full Hamiltonian
in that state (with the mean fields recomputed from the state's own
amplitudes), which makes the result variational: it is an upper bound that
is stationary at a self-consistent solution.

Returns `(E, S, Ω)`: the total energy and entropy summed over the momentum
grid, and the grand potential `(E - T S)` per unit cell. The chemical
potential is part of the Hamiltonian (as an on-site hopping), so `E` already
contains `-μN`.

This is `hfbfreeenergy` with the plain update.
"""
function hfbgrandpotential(solver::HFBSolver, hfbfield::HFBField)
    newhfbfield = make_hfbfield(solver, next_hfbamplitude(solver, hfbfield))
    return hfbfreeenergy(solver, hfbfield, newhfbfield)
end
