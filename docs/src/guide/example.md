# Example

## Attractive Hubbard Model on a Square Lattice

This example finds the superconducting solution of the Hubbard model with on-site attraction ``U<0`` on a square lattice at half filling.

First, define the unit cell with two orbitals (spin up and spin down on the same site), and the Hamiltonian with the chemical potential, the nearest-neighbor hopping, and the on-site interaction.
The chemical potential enters as an on-site hopping with amplitude ``-\mu``.
```julia
using HartreeFockBogoliubov
using HartreeFockBogoliubov.Spec
using HartreeFockBogoliubov.HFB

(t, U, T) = (1.0, -4.0, 0.0)
μ = U / 2

unitcell = make_unitcell([1.0 0.0; 0.0 1.0]; OrbitalType=Symbol)
addorbital!(unitcell, :UP, FractCoord([0, 0], [0.0, 0.0]))
addorbital!(unitcell, :DN, FractCoord([0, 0], [0.0, 0.0]))

hamiltonian = FullHamiltonian(unitcell)
for sp in [:UP, :DN]
    addhopping!(hamiltonian, hoppingbycarte(unitcell, -μ, sp, [0.0, 0.0]))
    addhopping!(hamiltonian, hoppingbycarte(unitcell, -t, sp, sp, [0.0, 0.0], [1.0, 0.0]))
    addhopping!(hamiltonian, hoppingbycarte(unitcell, -t, sp, sp, [0.0, 0.0], [0.0, 1.0]))
end
addinteraction!(hamiltonian, interactionbycarte(unitcell, U, :UP, :DN, [0.0, 0.0], [0.0, 0.0]))
```
Next, make a solver on an 8×8 grid of momenta, and an initial mean field from a guess of the amplitudes.
The pairing amplitude `t` of the guess needs to be nonzero, since the pairing field stays zero once it is zero.
```julia
solver = HFBSolver(hamiltonian, [8, 8], T)

amplitude = make_hfbamplitude(solver)
amplitude.ρ[:] = [0.6, 0.3, 0.0]
amplitude.t[:] = [0.2]
field = make_hfbfield(solver, amplitude)
```
The order of the elements is given by the registries shown below.
The iteration with the default update rule is not guaranteed to converge from every starting point: it may also end up alternating between two mean fields, which shows as a change that stays large.

Then iterate until the mean field changes by no more than `1E-10` in an iteration.
```julia
changes = Float64[]
(amplitude, field) = loop(solver, field, 1000;
                          tolerance=1E-10,
                          callback=(i, run, change) -> push!(changes, change))
```
Here the loop converges after 48 iterations (`length(changes)`).
The registries of the computer tell what the elements of the solution are:
```julia-repl
julia> solver.hfbcomputer.ρ_registry
3-element Vector{Tuple{Bool, Int64, Int64, Vector{Float64}}}:
 (1, 1, 1, [0.0, 0.0])
 (1, 2, 2, [0.0, 0.0])
 (0, 1, 2, [0.0, 0.0])

julia> abs.(field.Δ)
1-element Vector{Float64}:
 1.3839015403940254
```
The single pairing field is the on-site singlet pairing between orbitals 1 (`:UP`) and 2 (`:DN`), and the two densities `amplitude.ρ[1]` and `amplitude.ρ[2]` are both 0.5 (half filling).

The grand potential per unit cell of the solution is
```julia-repl
julia> (E, S, Ω) = hfbgrandpotential(solver, field);

julia> Ω
-0.7968419390718319
```
