using Test
using SuperLU

using Aqua
using LinearAlgebra
using Random
using SparseArrays

const ELEMENT_TYPES = [Float32, Float64, ComplexF32, ComplexF64]

# a sparse matrix which is well conditioned, but not diagonally dominant
function random_matrix(rng, ::Type{T}, n::Integer, density::Real) where {T}
    A = sprandn(rng, T, n, n, density)
    return A + sparse(shuffle(rng, 1:n), 1:n, fill(T(4), n), n, n)
end

@testset "SuperLU" begin
    @testset "Aqua" begin
        Aqua.test_all(SuperLU)
    end

    @testset "ambiguities" begin
        ambiguities = Test.detect_ambiguities(SuperLU; recursive=true)
        @test isempty(filter(x -> any(m -> parentmodule(m) === SuperLU, x), ambiguities))
    end

    @testset "solve $T" for T in ELEMENT_TYPES
        A = SparseMatrixCSC(
            5, 5,
            [1, 4, 7, 9, 11, 13],
            [1, 2, 5, 2, 3, 5, 1, 3, 1, 4, 4, 5],
            T[19.00, 12.00, 12.00, 21.00, 12.00, 12.00, 21.00, 16.00, 21.00, 5.00, 21.00, 18.00],
        )
        if T <: Complex
            A = A + im * sparse([1, 3, 5], [2, 1, 4], T[1, 2, 3], 5, 5)
        end

        b1() = T[
            1 0 0;
            0 1 0;
            0 0 0;
            0 0 1;
            0 0 0
        ]
        b2() = T[0, 0, 1, 0, 0]
        b3() = let bx = T[
                1 0 0 1;
                0 1 0 1;
                0 0 0 1;
                0 0 1 1;
                0 0 0 1
                1 1 1 1
            ]
            view(bx, 1:5, 1:3)
        end

        for trans in [identity, transpose, adjoint], b in [b1, b2, b3]
            b0 = b()
            y0 = trans(lu(A)) \ b()
            @test !iszero(y0)

            s1 = splu(trans(A))
            s2 = trans(splu(A))
            @test size(s1) == (5, 5)
            @test size(s2) == (5, 5)

            y1 = s1 \ b()
            y2 = s2 \ b()
            @test isapprox(y1, y0)
            @test isapprox(y2, y0)

            w1 = zero(b())
            w2 = zero(b())
            ldiv!(w1, s1, b())
            ldiv!(w2, s2, b())
            @test isapprox(w1, y0)
            @test isapprox(w2, y0)

            z1 = b()
            z2 = b()
            @test ldiv!(s1, z1) === z1
            @test ldiv!(s2, z2) === z2
            @test isapprox(z1, y0)
            @test isapprox(z2, y0)

            @test isapprox(trans(A) * y1, b0)
            @test isapprox(trans(A) * y2, b0)
        end
    end

    @testset "right hand side of another element type" begin
        A = sparse(Float64[4 1 0; 1 4 1; 0 1 4])
        F = splu(A)
        for b in ([1, 2, 3], Float32[1, 2, 3], ComplexF64[1, 2im, 3], [1 2; 3 4; 5 6])
            for trans in [identity, transpose, adjoint]
                x = trans(F) \ b
                @test trans(A) * x ≈ b
            end
        end
        for trans in [identity, transpose, adjoint]
            b = ComplexF64[1 2im; 3 4; 5im 6]
            x = copy(b)
            @test ldiv!(trans(F), x) === x
            @test trans(A) * x ≈ b
        end
    end

    @testset "factors $T" for T in ELEMENT_TYPES
        rng = MersenneTwister(1)
        for (n, density) in [(3, 1.0), (10, 0.3), (60, 0.05), (200, 0.02)]
            A = random_matrix(rng, T, n, density)
            for colperm in [:natural, :mmd_ata, :mmd_at_plus_a, :colamd]
                F = splu(A; colperm=colperm)
                L, U, perm_r, perm_c = F.L, F.U, F.perm_r, F.perm_c
                @test L isa SparseMatrixCSC{T, Int}
                @test U isa SparseMatrixCSC{T, Int}
                @test size(L) == size(U) == size(A) == size(F)
                @test isperm(perm_r)
                @test isperm(perm_c)
                @test istril(L)
                @test istriu(U)
                @test all(isone, diag(L))
                @test (L * U)[perm_r, perm_c] ≈ A
                b = randn(rng, T, n)
                @test A * (F \ b) ≈ b
                @test transpose(A) * (transpose(F) \ b) ≈ b
                @test A' * (F' \ b) ≈ b
            end
        end
    end

    @testset "properties" begin
        A = sparse(Float64[1 2 3; 4 5 6; 7 8 10])
        F = splu(A)
        @test F isa SuperLU.LUDecomposition{Float64}
        @test F isa Factorization{Float64}
        @test propertynames(F) == (:L, :U, :perm_r, :perm_c, :stat)
        @test :_L in propertynames(F, true)
        @test size(F) == (3, 3)
        @test size(F, 1) == 3
        @test size(F, 2) == 3
        @test size(F, 3) == 1
        @test_throws (VERSION >= v"1.12" ? FieldError : ErrorException) F.nonexistent

        stat = F.stat
        @test stat isa SuperLU.LUStatistics
        @test length(stat.utime) == Int(SuperLU.NPHASES)
        @test length(stat.ops) == Int(SuperLU.NPHASES)
        @test all(>=(0), stat.utime)
        @test all(>=(0), stat.ops)
        @test sum(stat.panel_histo) >= 1
        @test stat.TinyPivots == 0
        @test stat.RefineSteps == 0

        # solving does not change the statistics of the factorization
        F \ [1.0, 2.0, 3.0]
        @test F.stat.ops == stat.ops
    end

    @testset "show" begin
        F = splu(sparse(Float64[2 1; 1 3]))
        @test sprint(show, F) == "2×2 $(SuperLU.LUDecomposition{Float64})"
        text = sprint(show, MIME("text/plain"), F)
        @test startswith(text, "2×2 $(SuperLU.LUDecomposition{Float64})\nL factor:\n")
        @test occursin("U factor:", text)
        @test occursin("Row permutation:", text)
        @test occursin("Column permutation:", text)
    end

    @testset "exceptions" begin
        A = sparse(Float64[4 1 0; 1 4 1; 0 1 4])
        F = splu(A)
        @test_throws DimensionMismatch splu(sparse(Float64[1 2 3; 4 5 6]))
        @test_throws ArgumentError splu(spzeros(Float64, 0, 0))
        @test_throws ArgumentError splu(A; colperm=:unknown)
        @test_throws SingularException splu(sparse(Float64[1 2; 2 4]))
        @test_throws SingularException splu(sparse(ComplexF32[1 0; 0 0]))
        @test_throws MethodError splu(sparse([1 2; 3 4]))

        @test_throws DimensionMismatch ldiv!(F, zeros(4))
        @test_throws DimensionMismatch ldiv!(F, zeros(2, 3))
        @test_throws DimensionMismatch ldiv!(transpose(F), zeros(4))
        @test_throws DimensionMismatch ldiv!(F', zeros(4))
        @test_throws ArgumentError ldiv!(F, view(zeros(6), 1:2:5))
        @test_throws ArgumentError ldiv!(F, view(zeros(6, 2), 1:2:5, :))

        # a view with a unit stride and a leading dimension larger than the size
        B = zeros(5, 2)
        B[2:4, :] = [1 2; 3 4; 5 6]
        X = view(B, 2:4, :)
        ldiv!(F, X)
        @test A * X ≈ [1 2; 3 4; 5 6]
        @test iszero(B[1, :]) && iszero(B[5, :])

        @test size(F \ zeros(3, 0)) == (3, 0)
    end

    @testset "garbage collection" begin
        rng = MersenneTwister(2)
        for _ in 1:50
            A = random_matrix(rng, Float64, 30, 0.1)
            b = randn(rng, 30)
            @test A * (splu(A) \ b) ≈ b
        end
        GC.gc()
        @test true
    end
end
