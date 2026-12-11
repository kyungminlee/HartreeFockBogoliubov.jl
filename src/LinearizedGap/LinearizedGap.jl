module LinearizedGap

using LinearAlgebra
using HartreeFockBogoliubov

using ..Lattice
import ..Spec
import ..HFB

export linearizedpairingkernel

"""
    linearizedpairingkernel(solver; tolerance=sqrt(eps(Float64)))

Compute the kernel `K` of the linearized gap equation in the pairing channel,
which is written as `Δ = K⋅Δ`.

`K` is the derivative, at zero mean field (`Γ = 0`, `Δ = 0`), of the
self-consistency map `Δ → t → Δ` of `solver`: an infinitesimal pairing field `Δ`
added to the hopping Hamiltonian induces the pairing amplitudes `t = χ⋅Δ`, with
`χ` the pair susceptibility of the non-interacting bands, and the interaction
turns them into the pairing field `V⋅t`, so that `K = V⋅χ`.
The normal state is unstable towards pairing when the largest eigenvalue of `K`
exceeds one.

Only a fermionic Hamiltonian is supported. An `ArgumentError` is thrown for a
bosonic one.

# Arguments
* `solver ::HFBSolver`: defines the Hamiltonian, the momentum grid and the temperature.

# Optional Arguments
* `tolerance ::Real=sqrt(eps(Float64))`: two band energies with `|E₁ + E₂|` (or a
  temperature) below this value are treated as zero when evaluating the pair
  susceptibility `(1 - f(E₁) - f(E₂)) / (E₁ + E₂)`.

# Returns
A complex matrix of size `(n, n)`, where `n` is the number of pairing fields
(`length(solver.hfbcomputer.Δ_registry)`), in the order of the `Δ` of an `HFBField`.
"""
function linearizedpairingkernel(
            solver ::HFB.HFBSolver;
            tolerance ::Real=sqrt(eps(Float64))
        )
    if isa(solver.hfbcomputer.statistics, HFB.Bosonic)
        throw(ArgumentError("the linearized gap equation is not supported for a bosonic Hamiltonian"))
    end

    unitcell = solver.hamiltonian.unitcell
    size = solver.size
    hfbcomputer = solver.hfbcomputer

    num_orbital = numorbitals(unitcell)
    num_eigen = num_orbital
    num_pairing = length(hfbcomputer.Δ_registry)

    momentumgrid = Lattice.momentumgrid(unitcell, size)
    num_momentum = length(momentumgrid)

    hoppinghamiltonian = HFB.make_hoppingmatrix(hfbcomputer)

    # 1. Compute eigenenergies
    # Eigenstates of non-interacting Hamiltonian H0
    eigenenergies_plusk = zeros(Float64, (num_orbital, num_momentum))
    eigenstates_plusk = zeros(ComplexF64, (num_orbital, num_orbital, num_momentum))
    eigenenergies_minusk = zeros(Float64, (num_orbital, num_momentum))
    eigenstates_minusk = zeros(ComplexF64, (num_orbital, num_orbital, num_momentum))

    for (idx_momentum, momentum) in enumerate(momentumgrid)
        hk = hoppinghamiltonian(momentum)
        (w, v) = (eigen(Hermitian(hk))...,)
        eigenenergies_plusk[:, idx_momentum] = w
        eigenstates_plusk[:, :, idx_momentum] = v

        hk = hoppinghamiltonian(-momentum)
        (w, v) = (eigen(Hermitian(hk))...,)
        eigenenergies_minusk[:, idx_momentum] = w
        eigenstates_minusk[:, :, idx_momentum] = v
    end
    fermis_plusk = hfbcomputer.fermi.(eigenenergies_plusk)
    fermis_minusk = hfbcomputer.fermi.(eigenenergies_minusk)

    lindhards = zeros(Float64, (num_eigen, num_eigen, num_momentum))
    for (ik, momentum) in enumerate(momentumgrid)
        for n in 1:num_eigen, m in 1:num_eigen
            E1 = eigenenergies_plusk[n, ik]
            E2 = eigenenergies_minusk[m, ik]
            f1 = fermis_plusk[n, ik]
            f2 = fermis_minusk[m, ik]
            if abs(E1 + E2) > tolerance
                lindhards[n, m, ik] = ( 1.0 - f1 - f2 ) / ( E1 + E2 )
            else
                T = hfbcomputer.temperature
                if abs(T) > tolerance
                    lindhards[n, m, ik] = 0.5 / (T * (1 + cosh(E1 / T)))
                else
                    @warn "Lindhard: Temperature and energy difference both zero"
                    lindhards[n, m, ik] = 0.5 / (tolerance * (1 + cosh(E1 / tolerance)))
                end
            end
        end
    end

    kernel_pp = zeros(ComplexF64, (num_pairing, num_pairing))
    for (ibond3, (_, i3, j3, rij3, _)) in enumerate(hfbcomputer.Δ_registry)
        for (ibond1, (_, i1, j1, rij1, srcs)) in enumerate(hfbcomputer.Δ_registry)
            for (srcidx, v, neg) in srcs
                (_, i2, j2, rij2) = hfbcomputer.t_registry[srcidx]

                kernel_element = zero(ComplexF64)
                for (ik, momentum) in enumerate(momentumgrid)
                    phase1 = cis(dot(momentum, -rij2 + rij3))
                    phase2 = cis(dot(momentum, -rij2 - rij3))
                    for n in 1:num_eigen, m in 1:num_eigen
                        lindhard = lindhards[n, m, ik]
                        ψ1i2 = eigenstates_plusk[i2, n, ik]
                        ψ1i3 = eigenstates_plusk[i3, n, ik]
                        ψ2i2 = eigenstates_minusk[i2, m, ik]
                        ψ2i3 = eigenstates_minusk[i3, m, ik]
                        ψ1j2 = eigenstates_plusk[j2, n, ik]
                        ψ1j3 = eigenstates_plusk[j3, n, ik]
                        ψ2j2 = eigenstates_minusk[j2, m, ik]
                        ψ2j3 = eigenstates_minusk[j3, m, ik]

                        # ∂t/∂Δ = - (Lindhard function) × (overlaps)
                        kernel_element -= lindhard * ψ1i2 * ψ2j2 * ( conj(ψ1i3 * ψ2j3) * phase1 - conj(ψ1j3 * ψ2i3) * phase2 )
                    end
                end
                kernel_element /= length(momentumgrid)
                kernel_pp[ibond1, ibond3] += v * (neg ? -1 : 1) * kernel_element
            end
        end
    end
    return kernel_pp
end


end # module LinearizedGap
