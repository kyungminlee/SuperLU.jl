"""
    SuperLU

Julia interface to [SuperLU](https://portal.nersc.gov/project/sparse/superlu/), a library
for the direct solution of large, sparse, nonsymmetric systems of linear equations.

The sparse LU factorization of a matrix is computed with [`splu`](@ref).
"""
module SuperLU

using LinearAlgebra
using SparseArrays

export splu

include("libsuperlu.jl")
include("types.jl")
include("splu.jl")
include("linalg.jl")

end
