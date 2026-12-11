@testset "UnitCell" begin
  latticevectors = [0.5 0.0; 0.0 1.0]

  @testset "orbitals by coordinates" begin
    uc = makeunitcell(latticevectors; OrbitalType=String)
    @test uc isa UnitCell{<:Any, String}
    fc1 = FractCoord([0, 0], [0.5, 0.0])
    fc2 = FractCoord([0, 0], [0.0, 0.5])
    @test addorbital!(uc, "Ox", fc1) == 1
    @test addorbital!(uc, "Oy", fc2) == 2
    # a second orbital at the same coordinates goes on the same site
    @test addorbital!(uc, "Ox2", FractCoord([0, 0], [0.5, 0.0])) == 3

    @test dimension(uc) == 2
    @test numsites(uc) == 2
    @test numorbitals(uc) == 3
    @test hassite(uc, "Ox") && hassite(uc, "Oy") && !hassite(uc, "Ox2")
    @test hasorbital(uc, "Ox2") && !hasorbital(uc, "Oz")
    @test getorbitalsiteindex(uc, 3) == getorbitalsiteindex(uc, 1) == 1
    @test getorbital(uc, "Ox2") == ("Ox2", 1)
    @test getorbitalname(uc, 2) == "Oy"
    @test getorbitalcoord(uc, "Ox") == fc1
    @test getorbitalcoord(uc, "Ox2") == fc1
    @test getorbitalcoord(uc, 2) == fc2
    @test getorbitalindexcoord(uc, "Oy") == (2, fc2)
    @test getorbitalindexcoord(uc, "Ox2") == (3, fc1)
    @test_throws ArgumentError addorbital!(uc, "Ox", fc2)
    @test_throws ArgumentError addorbital!(uc, "Oz", FractCoord([0], [0.5]))
  end

  @testset "whichunitcell/whichorbitalunitcell" begin
    uc = makeunitcell(latticevectors; OrbitalType=String)
    addorbital!(uc, "Ox", FractCoord([0, 0], [0.5, 0.0]))
    addorbital!(uc, "Oy", FractCoord([0, 0], [0.0, 0.5]))
    addorbital!(uc, "Ox2", FractCoord([0, 0], [0.5, 0.0]))

    @test whichorbitalunitcell(uc, "Ox", [0.25, 0.0]) == [0, 0]
    @test whichorbitalunitcell(uc, "Ox", [-0.25, 2.0]) == [-1, 2]
    @test whichorbitalunitcell(uc, "Ox", FractCoord([3, -1], [0.5, 0.0])) == [3, -1]
    @test whichorbitalunitcell(uc, "Oy", [1.0, 1.5]) == [2, 1]
    @test whichorbitalunitcell(uc, "Oy", FractCoord([2, 1], [0.0, 0.5])) == [2, 1]
    # an orbital on a site named after another orbital
    @test whichorbitalunitcell(uc, "Ox2", [0.75, 1.0]) == [1, 1]
    @test whichorbitalunitcell(uc, "Ox2", FractCoord([1, 1], [0.5, 0.0])) == [1, 1]
    @test_throws ArgumentError whichorbitalunitcell(uc, "Ox", [0.0, 0.5])
    @test_throws ArgumentError whichorbitalunitcell(uc, "Ox2", FractCoord([0, 0], [0.0, 0.5]))
    # whichunitcell takes the name of a site
    @test whichunitcell(uc, "Ox", [0.75, 1.0]) == [1, 1]
  end

  @testset "momentumgrid" begin
    uc = makeunitcell([1.0 0.0; 0.0 1.0]; OrbitalType=String)
    kg = momentumgrid(uc, [2,3])
    for i in 1:2
        for j in 1:3
            @test isapprox(kg[i,j], [2 * pi * (i-1) / 2, 2 * pi * (j-1) / 3])
        end
    end
  end

  @testset "linpath/momentumpath" begin
    path = linpath([0.0, 0.0], [1.0, 0.0], [1.0, 2.0]; nseg=4)
    @test size(path) == (2, 9)
    @test path[:, 1] == [0.0, 0.0]
    @test isapprox(path[:, 5], [1.0, 0.0])
    @test path[:, end] == [1.0, 2.0]
    @test isapprox(path[:, 2] - path[:, 1], [0.25, 0.0])
    @test isapprox(path[:, 6] - path[:, 5], [0.0, 0.5])

    uc = makeunitcell(latticevectors; OrbitalType=String)
    kpath = momentumpath(uc, [[0.0, 0.0], [0.5, 0.0], [0.5, 0.5]]; nseg=4)
    @test size(kpath) == (2, 9)
    @test isapprox(kpath[:, 5], [2*pi, 0.0])
    @test isapprox(kpath[:, end], [2*pi, pi])
    @test size(momentumpath(uc, [[0.0, 0.0], [0.5, 0.0]])) == (2, 101)
  end
end
