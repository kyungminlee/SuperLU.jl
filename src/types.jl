"""
    SuperLUValueTypes

Union of the element types which SuperLU supports: `Float32`, `Float64`, `ComplexF32` and
`ComplexF64`.
"""
const SuperLUValueTypes = Union{Float32, Float64, ComplexF32, ComplexF64}

_get_dtype(::Type{Float32}) = SLU_S
_get_dtype(::Type{Float64}) = SLU_D
_get_dtype(::Type{ComplexF32}) = SLU_C
_get_dtype(::Type{ComplexF64}) = SLU_Z


"""
    LUDecomposition{Tv} <: LinearAlgebra.Factorization{Tv}

Sparse LU factorization of a square matrix with elements of type `Tv`, computed by SuperLU.
It is the return type of [`splu`](@ref).

The factorization `F` of the matrix `A` has the following properties.

| Property   | Description                                                          |
|:-----------|:---------------------------------------------------------------------|
| `F.L`      | lower triangular factor with unit diagonal, as a `SparseMatrixCSC`   |
| `F.U`      | upper triangular factor, as a `SparseMatrixCSC`                      |
| `F.perm_r` | row permutation, as a vector of indices                              |
| `F.perm_c` | column permutation, as a vector of indices                           |
| `F.stat`   | statistics of the factorization, as a [`SuperLU.LUStatistics`](@ref) |

The factors and the permutations satisfy `(F.L * F.U)[F.perm_r, F.perm_c] == A` up to
rounding errors. Each access of a property makes a new copy of it.

A linear system is solved with `F \\ b`, `transpose(F) \\ b` and `adjoint(F) \\ b`, or in
place with `LinearAlgebra.ldiv!`.
"""
mutable struct LUDecomposition{Tv<:SuperLUValueTypes} <: LinearAlgebra.Factorization{Tv}
    _perm_r::Vector{SuperLUInt}
    _perm_c::Vector{SuperLUInt}
    _L::SuperMatrix{Tv, SCformat{Tv}}
    _U::SuperMatrix{Tv, NCformat{Tv}}
    _stat::SuperLUStat_t
end


"""
    LUStatistics

Statistics which SuperLU collects during a factorization. The names of the fields are those
of the structure `SuperLUStat_t` of SuperLU.

# Fields
- `panel_histo::Vector{Int}`: histogram of the sizes of the panels
- `utime::Vector{Float64}`: running time of each phase, in seconds
- `ops::Vector{Float64}`: number of floating point operations of each phase
- `TinyPivots::Int`: number of tiny pivots which were replaced
- `RefineSteps::Int`: number of steps of iterative refinement
- `expansions::Int`: number of memory expansions

The phases of `utime` and `ops` are indexed by the enumeration `PhaseType` of SuperLU; for
example, `utime[Int(SuperLU.FACT) + 1]` is the time spent in the numerical factorization.
"""
struct LUStatistics
    panel_histo::Vector{Int}
    utime::Vector{Float64}
    ops::Vector{Float64}
    TinyPivots::Int
    RefineSteps::Int
    expansions::Int
end


Base.size(F::LUDecomposition) = (Int(F._L.nrow), Int(F._U.ncol))
Base.size(F::LUDecomposition, i::Integer) = i <= 2 ? size(F)[i] : 1

function Base.propertynames(F::LUDecomposition, private::Bool=false)
    names = (:L, :U, :perm_r, :perm_c, :stat)
    return private ? (names..., fieldnames(typeof(F))...) : names
end

function Base.getproperty(F::LUDecomposition, name::Symbol)
    if name === :L
        return _extract_factors(F)[1]
    elseif name === :U
        return _extract_factors(F)[2]
    elseif name === :perm_r
        return [Int(i) + 1 for i in getfield(F, :_perm_r)]
    elseif name === :perm_c
        return [Int(i) + 1 for i in getfield(F, :_perm_c)]
    elseif name === :stat
        return _extract_stat(F)
    else
        return getfield(F, name)
    end
end


# SuperLU stores L and the diagonal blocks of U together, supernode by supernode: the
# columns of a supernode share their row indices, and the dense block of a column holds the
# part of U within the supernode (down to the diagonal) followed by the part of L below the
# diagonal. The part of U above the supernode is stored separately in compressed columns.
function _extract_factors(F::LUDecomposition{Tv}) where {Tv}
    n = size(F, 1)
    Li, Lj, Lv = Int[], Int[], Tv[]
    Ui, Uj, Uv = Int[], Int[], Tv[]
    GC.@preserve F begin
        Lstore = unsafe_load(F._L.Store)
        Ustore = unsafe_load(F._U.Store)
        sup_to_col = unsafe_wrap(Array, Lstore.sup_to_col, Lstore.nsuper + 2)
        rowind_colptr = unsafe_wrap(Array, Lstore.rowind_colptr, n + 1)
        nzval_colptr = unsafe_wrap(Array, Lstore.nzval_colptr, n + 1)
        rowind = unsafe_wrap(Array, Lstore.rowind, rowind_colptr[n + 1])
        nzval = unsafe_wrap(Array, Lstore.nzval, nzval_colptr[n + 1])
        ucolptr = unsafe_wrap(Array, Ustore.colptr, n + 1)
        urowind = unsafe_wrap(Array, Ustore.rowind, ucolptr[n + 1])
        unzval = unsafe_wrap(Array, Ustore.nzval, ucolptr[n + 1])
        for k in 1:(Lstore.nsuper + 1)
            first_column = sup_to_col[k] + 1
            last_column = Int(sup_to_col[k + 1])
            row_offset = rowind_colptr[first_column]
            row_count = rowind_colptr[first_column + 1] - row_offset
            for j in first_column:last_column
                diagonal = j - first_column + 1
                for p in (ucolptr[j] + 1):ucolptr[j + 1]
                    v = unzval[p]
                    if !iszero(v)
                        push!(Ui, urowind[p] + 1); push!(Uj, j); push!(Uv, v)
                    end
                end
                value_offset = nzval_colptr[j]
                for p in 1:row_count
                    i = rowind[row_offset + p] + 1
                    v = nzval[value_offset + p]
                    if p <= diagonal
                        if !iszero(v)
                            push!(Ui, i); push!(Uj, j); push!(Uv, v)
                        end
                        if p == diagonal
                            push!(Li, i); push!(Lj, j); push!(Lv, one(Tv))
                        end
                    elseif !iszero(v)
                        push!(Li, i); push!(Lj, j); push!(Lv, v)
                    end
                end
            end
        end
    end
    return (sparse(Li, Lj, Lv, n, n), sparse(Ui, Uj, Uv, n, n))
end


function _extract_stat(F::LUDecomposition)
    width = max(sp_ienv(1), sp_ienv(2)) + 1
    phases = Int(NPHASES)
    GC.@preserve F begin
        stat = F._stat
        panel_histo = Vector{Int}(unsafe_wrap(Array, stat.panel_histo, width))
        utime = Vector{Float64}(unsafe_wrap(Array, stat.utime, phases))
        ops = Vector{Float64}(unsafe_wrap(Array, stat.ops, phases))
        return LUStatistics(panel_histo, utime, ops, stat.TinyPivots, stat.RefineSteps, stat.expansions)
    end
end


function Base.show(io::IO, F::LUDecomposition)
    (m, n) = size(F)
    print(io, m, "×", n, " ", typeof(F))
end

function Base.show(io::IO, mime::MIME"text/plain", F::LUDecomposition)
    (L, U) = _extract_factors(F)
    show(io, F)
    println(io, "\nL factor:")
    show(io, mime, L)
    println(io, "\nU factor:")
    show(io, mime, U)
    println(io, "\nRow permutation:")
    show(io, mime, F.perm_r)
    println(io, "\nColumn permutation:")
    show(io, mime, F.perm_c)
end
