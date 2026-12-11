# Topology

The submodule `Topology` computes topological invariants of the band structure of a hopping Hamiltonian on a two-dimensional lattice.

## Chern Number

To compute the total Chern number of a set of bands
```julia
using HartreeFockBogoliubov.Topology

unitcell = make_unitcell(...)
hoppings = Spec.Hopping[...]
n1 = 256
n2 = 256
selectband = [1,2,3]
ch = chernnumber(unitcell, hoppings, n1, n2, selectband; tol=tol)
```
which breaks up the two-dimensional Brillouin zone into `n1 × n2` plaquettes, and sums the Berry flux of the selected bands through all of them, following the method of Fukui, Hatsugai, and Suzuki.
The selected bands need to be separated from the other bands by a gap everywhere on the grid.
The return value is a real number, which is close to an integer when the grid is fine enough; a warning is logged otherwise.

## Z2 Index

Z2 index of time-reversal invariant topological insulator/superconductor.

```julia
(z2, maxdiff) = z2index(unitcell, hoppings, timereversal, n1, n2, selectpairs)
```
Here `timereversal` is the unitary matrix ``U_T`` of the time reversal operation ``T = U_T K`` (with ``K`` the complex conjugation) in the basis of the orbitals of the unit cell, which needs to satisfy ``U_T U_T^{*} = -1``.
`selectpairs` lists the Kramers pairs of bands to include: pair `p` consists of the bands `2p-1` and `2p`.
The grid has `2 n1 × 2 n2` momentum points, so that it contains all four time-reversal-invariant momenta.

The first return value is the Z2 index (0 or 1, as a real number), and the second is the largest violation of time reversal symmetry by the Hamiltonian found at the time-reversal-invariant momenta.
If the Hamiltonian is not time reversal symmetric, the index is `NaN`.

## Topological Invariant of a Mean-Field Solution

The functions above take hoppings. To apply them to a Hartree-Fock-Bogoliubov solution, first turn the mean-field Hamiltonian into a hopping Hamiltonian in the Nambu basis with `freeze` of the submodule `Util`.
