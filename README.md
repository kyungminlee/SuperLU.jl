# SuperLU

| **Documentation** | **Build Status** | **Code Coverage** |
|:-----------------:|:----------------:|:-----------------:|
| [![**STABLE**][docs-stable-img]][docs-stable-url] [![**DEV**][docs-dev-img]][docs-dev-url] | [![Build][githubaction-img]][githubaction-url] | [![Code Coverage][codecov-img]][codecov-url] |

SuperLU.jl is a Julia interface to [SuperLU](https://portal.nersc.gov/project/sparse/superlu/),
a library for the direct solution of large, sparse, nonsymmetric systems of linear equations.

## Installation

```julia-repl
pkg> add SuperLU
```

## Usage

`splu` computes the sparse LU factorization of a square `SparseMatrixCSC` whose element type
is `Float32`, `Float64`, `ComplexF32` or `ComplexF64`.

```julia-repl
julia> using SuperLU, SparseArrays, LinearAlgebra

julia> A = sparse([4.0 1.0 0.0; 1.0 4.0 1.0; 0.0 1.0 4.0]);

julia> F = splu(A);

julia> b = [5.0, 6.0, 5.0];

julia> F \ b ≈ [1.0, 1.0, 1.0]
true
```

The factorization is a `LinearAlgebra.Factorization`: it solves systems with the matrix, its
transpose and its adjoint, out of place with `\` and in place with `ldiv!`.

```julia-repl
julia> transpose(F) \ b ≈ transpose(A) \ b
true

julia> x = copy(b); ldiv!(F, x); x ≈ [1.0, 1.0, 1.0]
true
```

The factors and the permutations are properties of the factorization.

| Property | Description |
|:---------|:------------|
| `F.L` | unit lower triangular factor |
| `F.U` | upper triangular factor |
| `F.perm_r` | row permutation |
| `F.perm_c` | column permutation |
| `F.stat` | statistics of the factorization |

```julia-repl
julia> (F.L * F.U)[F.perm_r, F.perm_c] ≈ A
true
```

The ordering of the columns, which determines the fill-in of the factors, is selected with
the keyword `colperm`: `:natural`, `:mmd_ata`, `:mmd_at_plus_a` or `:colamd` (the default).

```julia-repl
julia> F = splu(A; colperm=:mmd_at_plus_a);
```

See the [documentation][docs-stable-url] for details.

## Upgrading from 0.1

Version 0.2 is a breaking release.

- Julia 1.10 or later is required.
- `splu` returns a `SuperLU.LUDecomposition`, with the properties listed above.
- The column ordering is selected with the keyword `colperm`.
- The generated low-level bindings of SuperLU are no longer part of the package.

## License

SuperLU.jl is released under the [MIT License](LICENSE).
SuperLU itself is distributed under its own (BSD) license.

[docs-stable-img]: https://img.shields.io/badge/docs-stable-blue.svg
[docs-stable-url]: http://kyungminlee.org/SuperLU.jl/stable
[docs-dev-img]: https://img.shields.io/badge/docs-dev-blue.svg
[docs-dev-url]: http://kyungminlee.org/SuperLU.jl/dev

[githubaction-img]: https://github.com/kyungminlee/SuperLU.jl/actions/workflows/CI.yml/badge.svg?branch=main
[githubaction-url]: https://github.com/kyungminlee/SuperLU.jl/actions/workflows/CI.yml

[codecov-img]: https://codecov.io/gh/kyungminlee/SuperLU.jl/branch/main/graph/badge.svg
[codecov-url]: https://codecov.io/gh/kyungminlee/SuperLU.jl
