using Test
using HartreeFockBogoliubov

@testset "deprecated" begin
    uc = @test_deprecated make_unitcell([1.0 0.0; 0.0 1.0]; OrbitalType=String)
    @test uc isa UnitCell{<:Any, String}
    addorbital!(uc, "A", FractCoord([0, 0], [0.0, 0.0]))
    @test (@test_deprecated numorbital(uc)) == 1
end
