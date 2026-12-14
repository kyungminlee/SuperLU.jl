# SuperLU.jl

SuperLU.jl is a Julia interface to [SuperLU](https://portal.nersc.gov/project/sparse/superlu/),
a library for the direct solution of large, sparse, nonsymmetric systems of linear equations.
The library itself is provided by
[SuperLU_jll](https://github.com/JuliaBinaryWrappers/SuperLU_jll.jl).

## Installation

```julia-repl
pkg> add SuperLU
```

## Usage

[`splu`](@ref) computes the sparse LU factorization of a square `SparseMatrixCSC` whose
element type is `Float32`, `Float64`, `ComplexF32` or `ComplexF64`.

```jldoctest usage
julia> using SuperLU, SparseArrays, LinearAlgebra

julia> A = sparse([4.0 1.0 0.0; 1.0 4.0 1.0; 0.0 1.0 4.0]);

julia> F = splu(A);

julia> size(F)
(3, 3)
```

The factorization solves linear systems with the matrix, its transpose and its adjoint.

```jldoctest usage
julia> b = [5.0, 6.0, 5.0];

julia> F \ b ≈ [1.0, 1.0, 1.0]
true

julia> transpose(F) \ b ≈ transpose(A) \ b
true

julia> x = copy(b); ldiv!(F, x); x ≈ [1.0, 1.0, 1.0]
true
```

The factors and the permutations are properties of the factorization
(see [`SuperLU.LUDecomposition`](@ref)).

```jldoctest usage
julia> (F.L * F.U)[F.perm_r, F.perm_c] ≈ A
true

julia> istril(F.L) && istriu(F.U)
true
```

The ordering of the columns, which determines the fill-in of the factors, is selected with
the keyword `colperm`.

```jldoctest usage
julia> F = splu(A; colperm=:mmd_at_plus_a);

julia> F \ b ≈ [1.0, 1.0, 1.0]
true
```
