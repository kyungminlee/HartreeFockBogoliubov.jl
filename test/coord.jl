import LatticeTools

@testset "Lattice re-export" begin
  # the lattice types and functions are those of LatticeTools
  for name in [:CarteCoord, :FractCoord, :isexact, :dimension, :fract2carte, :carte2fract,
               :UnitCell, :makeunitcell,
               :numsites, :addsite!, :hassite, :getsite, :getsiteindex, :getsitecoord,
               :getsiteindexcoord, :getsitename,
               :numorbitals, :addorbital!, :hasorbital, :getorbital, :getorbitalindex,
               :getorbitalsiteindex, :getorbitalcoord, :getorbitalindexcoord, :getorbitalname,
               :whichunitcell, :findsiteindex, :momentumgrid, :linpath, :momentumpath,
               :make_unitcell, :numorbital]
    @test Base.isexported(HartreeFockBogoliubov, name)
    @test getfield(HartreeFockBogoliubov, name) === getfield(LatticeTools, name)
  end
  @test Base.isexported(HartreeFockBogoliubov, :whichorbitalunitcell)
  @test !isdefined(LatticeTools, :whichorbitalunitcell)

  @testset "FractCoord" begin
    fc = FractCoord([-1.2, 1.5])
    @test fc.whole == [-2, 1]
    @test isapprox(fc.fraction, [0.8, 0.5])
    @test !isexact(fc)
    fc = FractCoord([0, 1], [1//3, 1//2])
    @test isexact(fc)
    @test dimension(fc) == 2
    latticevectors = [0.5 0.0; 0.0 1.0]
    @test isapprox(fract2carte(latticevectors, FractCoord([-2, 1], [0.8, 0.5])), [-0.6, 1.5])
    @test isapprox(carte2fract(latticevectors, [-0.6, 1.5]), FractCoord([-2, 1], [0.8, 0.5]))
  end
end
