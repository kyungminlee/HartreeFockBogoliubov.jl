# Util

The submodule `Util` converts a mean-field solution to a hopping Hamiltonian in the Nambu basis.

## Nambufy

The function `nambufy` takes a hopping element or a unitcell, and makes *nambufied* versions,
i.e. a "hopping" model with double the number of orbitals.

For a hopping from orbital `i` to orbital `j` with amplitude `t`, `nambufy` returns two hoppings: one from `2i-1` to `2j-1` with amplitude `t` (particle), and another from `2i` to `2j` with amplitude `-conj(t)` (hole).
For a unitcell, it returns a unitcell with the same sites and two orbitals, `(orbital..., "Particle")` and `(orbital..., "Hole")`, on the site of every orbital of the original, in place of it.

## Freeze

```julia
using HartreeFockBogoliubov.Util

(nambuunitcell, hoppings_diagonal, hoppings_offdiagonal) = freeze(solver.hfbcomputer, hfbfield)
```
returns the nambufied unitcell and the hoppings which reproduce the Hartree-Fock-Bogoliubov Hamiltonian of `make_hamiltonian(solver.hfbcomputer, hfbfield)`. They include the hoppings of the original Hamiltonian, the mean fields Γ and Δ, and the fixed pairing terms.
The result can be passed to the functions which take a hopping Hamiltonian, such as `Generator.hopping_inplace` and those of `Topology`.
