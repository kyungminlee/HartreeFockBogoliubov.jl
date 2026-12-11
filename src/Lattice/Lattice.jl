module Lattice

using LatticeTools: CarteCoord, FractCoord, isexact, dimension, fract2carte, carte2fract,
                    UnitCell, makeunitcell,
                    numsites, addsite!, hassite, getsite, getsiteindex, getsitecoord,
                    getsiteindexcoord, getsitename,
                    numorbitals, addorbital!, hasorbital, getorbital, getorbitalindex,
                    getorbitalsiteindex, getorbitalcoord, getorbitalindexcoord, getorbitalname,
                    whichunitcell, findsiteindex, momentumgrid,
                    linpath, momentumpath,
                    make_unitcell, numorbital

export CarteCoord, FractCoord, isexact, dimension, fract2carte, carte2fract
export UnitCell, makeunitcell
export numsites, addsite!, hassite, getsite, getsiteindex, getsitecoord,
       getsiteindexcoord, getsitename
export numorbitals, addorbital!, hasorbital, getorbital, getorbitalindex,
       getorbitalsiteindex, getorbitalcoord, getorbitalindexcoord, getorbitalname
export whichunitcell, findsiteindex, momentumgrid
export linpath, momentumpath
export make_unitcell, numorbital
export whichorbitalunitcell


"""
    whichorbitalunitcell(unitcell, orbitalname, coord; tol=√ϵ)

Integer coordinates of the unit cell that the orbital of the given name, located at
`coord`, belongs to. Throw an `ArgumentError` if `coord` is not a location of that orbital,
i.e. if it differs from the coordinates of the orbital's site by a non-lattice vector.

# Arguments
* `unitcell ::UnitCell{S, O}`
* `orbitalname ::O`
* `coord`: location of the orbital, as `CarteCoord` or `FractCoord`

# Optional Arguments
* `tol=√ϵ`: tolerance

# Return
* `R ::Vector{Int}`
"""
function whichorbitalunitcell(uc::UnitCell{S, O},
                              name::O,
                              coord::Union{CarteCoord, FractCoord};
                              tol::Real=Base.rtoldefault(Float64)) where {S, O}
    siteindex = getorbitalsiteindex(uc, getorbitalindex(uc, name))
    return whichunitcell(uc, getsitename(uc, siteindex), coord; tol=tol)
end

end
