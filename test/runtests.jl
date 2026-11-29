using CStarSurfaces, CSV, Test, StaticArrays, DataFrames

include("parse_csv.jl")

filepath = joinpath(dirname(@__FILE__), "examples.tsv")

df = CSV.read(filepath, DataFrame, delim='\t', types=TSV_COLUMN_TYPES)

function to_CStarSurface(row :: DataFrameRow)
    V, ns, c = row.V, row.ns, row.case
    return CStarSurface{Int64,c}(SMatrix{size(V,1),size(V,2)}(V), SVector{length(ns)}(ns))
end

Xs = map(to_CStarSurface, eachrow(df))

@testset "Class group" begin
    for i = 1 : length(Xs)
        G = class_group(Xs[i])
        @test rank(G) == df[i, "class_group_rank"]
        @test elementary_divisors(G) == df[i, "class_group_torsion"]
    end
end

@testset "Picard index" begin
    for i = 1 : length(Xs)
        @test picard_index(Xs[i]) == df[i, "picard_index"]
    end
end

@testset "Gorenstein index" begin
    for i = 1 : length(Xs)
        @test gorenstein_index(Xs[i]) == df[i, "gorenstein_index"]
    end
end

@testset "Log canonicity" begin
    for i = 1 : length(Xs)
        @test log_canonicity(Xs[i]) == df[i, "maximal_log_canonicity"]
    end
end

@testset "Degree" begin
    for i = 1 : length(Xs)
        @test degree(Xs[i]) == df[i, "anticanonical_self_intersection"]
    end
end



@testset "Intersection matrix" begin
    for X in Xs
        r = number_of_blocks(X) - 1
        K = [[(r-1) * ray(X, 0, j)[1] - 1 for j = 1 : block_sizes(X, 0)] ;
             [-1 for i = 1 : r for j = 1 : block_sizes(X, i)] ;
             fill(-1, has_parabolic_fixed_point_curve_plus(X) + has_parabolic_fixed_point_curve_minus(X))]
        @test transpose(K) * intersection_matrix(X) * K == degree(X)
    end
end

@testset "Singularity types" begin
    # Example 8.15 of [HaHaSp25], as x⁺ of affine C*-surfaces: (l, d, kind, curves, Gorenstein index)
    examples = [([[2],[2],[2]], [[1],[1],[1]], :D, 4, 3),
                ([[3],[2],[2]], [[-1],[1],[1]], :D, 4, 4),
                ([[3],[3],[2]], [[-2],[1],[1]], :E6, 6, 1),
                ([[4],[3],[2]], [[-3],[1],[1]], :E7, 7, 1),
                ([[5],[3],[2]], [[-4],[1],[1]], :E8, 8, 1)]
    for (l, d, kind, n, ι) in examples
        X, x = cstar_surface(EE, l, d), EllipticFixedPointPlus()
        @test singularity_kind(X, x) == kind
        @test number_of_exceptional_divisors(X, x) == n
        @test gorenstein_index(X, x) == ι
    end
    # A non-Gorenstein point of kind E8 with a resolution graph of four curves.
    X = cstar_surface(EE, [[2,2],[5],[3]], [[3,-3],[4],[2]])
    @test [(singularity_kind(X, x), number_of_exceptional_divisors(X, x)) for x in fixed_points(X)] ==
          [(:E8, 4), (:E8, 8), (:A, 3)]
end

@testset "Intrinsic quadrics" begin
    @test is_intrinsic_quadric(cstar_surface(PE, [[2],[2],[2]], [[-3],[1],[1]]))
    @test !is_intrinsic_quadric(cstar_surface(EE, [[1,1],[2],[3]], [[0,-1],[1],[1]]))
end

@testset "Combinatorial minimality" begin
    @test is_combinatorially_minimal(cstar_surface(EE, [[1,1],[2],[3]], [[0,-1],[1],[1]]))
    # A curve of self intersection zero is not contractible, see Remark 10.19 of [HaHaSp25].
    @test is_combinatorially_minimal(cstar_surface(EE, [[2,1],[2,1],[2]], [[-1,-1],[1,0],[1]]))
    @test !is_combinatorially_minimal(cstar_surface(EE, [[1,1],[1,1],[2]], [[0,-1],[0,-1],[1]]))
end

@testset "Classification by Gorenstein index" begin
    # Numbers of quasismooth surfaces in the classification of [HaHaHaSp25].
    numbers = [4, 6, 17, 13, 47, 21, 63, 36, 64, 45, 127, 37, 116, 77, 107]
    for ι = 1 : 15
        Xs = classify_by_gorenstein_index(ι, Val(eAeA))
        @test length(Xs) == numbers[ι]
        @test all(X -> gorenstein_index(X) == ι && rank(class_group(X)) == 1 && is_quasismooth(X) && is_log_terminal(X), Xs)
    end
    # Numbers of all surfaces in the classification of [HaHaHaSp25].
    numbers = [13, 10, 36, 25, 80, 37, 100, 56, 109, 71, 176, 85, 158, 105, 200]
    for ι = 1 : 15
        Xs = classify_by_gorenstein_index(ι)
        @test length(Xs) == numbers[ι]
        @test allunique(Xs)
        @test all(X -> gorenstein_index(X) == ι && rank(class_group(X)) == 1 && is_log_terminal(X), Xs)
    end
end

@testset "Del Pezzo surfaces and the anticanonical complex" begin
    @test all(is_del_pezzo, Xs)
    @test !is_del_pezzo(cstar_surface(PE, [[1], [2], [2]], [[3], [1], [1]]))
    # The surfaces of Example 12.11 of [HaHaSp25].
    for k = 1 : 3
        X = cstar_surface(EE, [[1, 1] for _ in 1 : 4k], [[2k, 2k - 1], [[0, -1] for _ in 2 : 4k]...])
        @test d_plus(X) == k && d_minus(X) == -k
        @test is_del_pezzo(X) && log_canonicity(X) == 1 // k && rank(class_group(X)) == 4k
    end
end

@testset "Combinatorially minimal 1/k-log canonical surfaces" begin
    # Theorem 11.3 of [HaHaSp25].
    for (k, n) in [(1, 15), (2, 67)]
        Xs = classify_combinatorially_minimal(k)
        @test length(Xs) == n
        @test all(X -> is_del_pezzo(X) && log_canonicity(X) ≥ 1 // k && is_combinatorially_minimal(X), Xs)
    end
end

@testset "1/k-log canonical surfaces" begin
    # Theorem 12.9 of [HaHaSp25].
    for (k, n) in [(1, 34), (2, 1237)]
        Xs = classify_log_canonical(k)
        @test length(Xs) == n
        @test allunique(Xs)
        @test all(X -> is_del_pezzo(X) && log_canonicity(X) ≥ 1 // k, Xs)
    end
end
