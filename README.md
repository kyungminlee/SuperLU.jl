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

```julia-repl
julia> using SuperLU, SparseArrays

julia> A = sparse([4.0 1.0 0.0; 1.0 4.0 1.0; 0.0 1.0 4.0]);

julia> F = splu(A);

julia> F \ [5.0, 6.0, 5.0] ≈ [1.0, 1.0, 1.0]
true

julia> (F.L * F.U)[F.perm_r, F.perm_c] ≈ A
true
```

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
