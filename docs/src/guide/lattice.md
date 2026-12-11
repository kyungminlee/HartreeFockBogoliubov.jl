# Lattice

The lattice types and functions described here (`CarteCoord`, `FractCoord`, `UnitCell`, `makeunitcell`, `addsite!`, `addorbital!`, `whichunitcell`, `momentumgrid`, `linpath`, `momentumpath`, and the other accessors of a unit cell) are those of [LatticeTools.jl](https://github.com/kyungminlee/LatticeTools.jl), re-exported by `HartreeFockBogoliubov`; see its documentation for the full reference.
The only lattice function defined here is `whichorbitalunitcell`.

## CarteCoord and FractCoord

`CarteCoord` is simply an alias for `Vector{Float64}`, which represents the coordinates in the real-space.
`FractCoord` on the other hand, represents a location in the units of the lattice vectors.
For example, `fc` in the following code represents a location in two-dimensional space whose `CarteCoord` is
``2.1 \mathbf{a}_1 + 3.2 \mathbf{a}_2`` where ``\mathbf{a}_1`` and ``\mathbf{a}_2`` are lattice vectors.
```
fc = FractCoord([2, 3], [0.1, 0.2])
```
`FractCoord` can also be created in the following ways
```
fc2 = FractCoord([2.1, 3.2])
fc3 = FractCoord(2)
```
`fc2` is the same as `fc` up to rounding (`fc2 ≈ fc` is `true`), and `fc3` represents origin in two dimensions.
A `FractCoord` whose fraction is made of `Rational`s, such as `FractCoord([0, 0], [1//3, 1//2])`, is exact (`isexact` returns `true`).


`FractCoord` supports the following arithmetic operations
```julia
fc = FractCoord([2, 3], [0.1, 0.2])

fc + fc
fc - fc
fc + [1, 0]
fc - [1, 0]
```


Conversion between `CarteCoord` and `FractCoord`:
```julia
latticevectors = [2.0 0.0; 0.0 1.0]

fc = FractCoord([2, 3], [0.1, 0.2])
cc = fract2carte(latticevectors, fc)
fc2 = carte2fract(latticevectors, cc)
```

`cc` is `[4.2, 3.2]` and `fc ≈ fc2` is `true`.


## UnitCell

A `UnitCell` is defined by lattice vectors, sites, and orbitals (orbitals here contain all possible degrees of freedom, such as spin, physical "orbital", sublattice, etc.).
A site is a named location in the unit cell, and each orbital belongs to a site.
The type `UnitCell{S, O}` has the type `S` of the site names and the type `O` of the orbital names, given by the keywords `SiteType` and `OrbitalType` of `makeunitcell` (both `Any` by default).

`addorbital!(unitcell, name, fc)` with a `FractCoord` `fc` places the orbital on the site at `fc`, and creates a site named after the orbital if there is no site there yet.
```julia
unitcell = makeunitcell([1.0 0.0; 0.0 1.0]; OrbitalType=Tuple{Symbol, Symbol})
addorbital!(unitcell, (:A, :UP), FractCoord([0,0], [0.0, 0.0]))
addorbital!(unitcell, (:A, :DN), FractCoord([0,0], [0.0, 0.0]))
```
Here both orbitals are on one site, named `(:A, :UP)`, so that `numsites(unitcell)` is 1 and `numorbitals(unitcell)` is 2.
Sites can also be added first with `addsite!`, and orbitals put on them by the site index:
```julia
unitcell = makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=Symbol, OrbitalType=Tuple{Symbol, Symbol})
addsite!(unitcell, :A, FractCoord([0,0], [0.0, 0.0]))
addorbital!(unitcell, (:A, :UP), 1)
addorbital!(unitcell, (:A, :DN), 1)
```
The orbitals are numbered in the order they are added, and the terms of a Hamiltonian refer to them by these indices.
`getorbitalname`, `getorbitalindex`, `getorbitalcoord`, and `getorbitalsiteindex` give the name, the index, the coordinates, and the index of the site of an orbital; `getsitename`, `getsiteindex`, and `getsitecoord` do the same for a site.

`whichunitcell(unitcell, sitename, coord)` takes the name of a site, and `whichorbitalunitcell(unitcell, orbitalname, coord)` the name of an orbital.
Both return the integer coordinates of the unit cell which the site (or the site of the orbital) at `coord`, given as `CarteCoord` or `FractCoord`, is in:
```julia
whichorbitalunitcell(unitcell, (:A, :DN), [1.0, 2.0])  # [1, 2]
whichunitcell(unitcell, :A, [1.0, 2.0])                # [1, 2]
```


## Momentum Paths

`linpath(anchors...; nseg=100)` returns the points on the straight segments between consecutive anchor points, and `momentumpath(unitcell, anchors; nseg=100)` does the same for anchor points given in units of the reciprocal lattice vectors and returns the momenta.
Both return a matrix whose columns are the points:
```julia
linpath([0.0, 0.0], [1.0, 0.0], [1.0, 1.0]; nseg=4)  # 2×9 Matrix
momentumpath(unitcell, [[0.0, 0.0], [0.5, 0.0]]; nseg=2)  # 2×3 Matrix
```
