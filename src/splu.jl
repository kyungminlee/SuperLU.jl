const _COLUMN_PERMUTATIONS = (
    natural = NATURAL,
    mmd_ata = MMD_ATA,
    mmd_at_plus_a = MMD_AT_PLUS_A,
    colamd = COLAMD,
)

function _column_permutation(colperm::Symbol)
    if !haskey(_COLUMN_PERMUTATIONS, colperm)
        choices = join(repr.(keys(_COLUMN_PERMUTATIONS)), ", ")
        throw(ArgumentError("colperm should be one of $choices (got $(repr(colperm)))"))
    end
    return _COLUMN_PERMUTATIONS[colperm]
end


"""
    splu(A; colperm=:colamd)

Compute the sparse LU factorization of the square sparse matrix `A` with SuperLU, and return
it as a [`LUDecomposition`](@ref).

`A` is a `SparseMatrixCSC` whose element type is `Float32`, `Float64`, `ComplexF32` or
`ComplexF64`, or the `transpose` or the `adjoint` of one, in which case the transpose or the
adjoint of the factorization of the parent is returned.

`colperm` selects the ordering of the columns, which determines the fill-in of the factors:

- `:natural`: the natural ordering, i.e. no permutation
- `:mmd_ata`: minimum degree ordering on the structure of `A' * A`
- `:mmd_at_plus_a`: minimum degree ordering on the structure of `A' + A`
- `:colamd`: approximate minimum degree column ordering

Whichever is selected, SuperLU then reorders the columns by a postorder of the elimination
tree, so the column permutation of the factorization is not the identity even with
`:natural`.

A `LinearAlgebra.SingularException` is thrown if `A` is singular.

# Examples
```jldoctest
julia> using SuperLU, SparseArrays

julia> A = sparse([4.0 1.0 0.0; 1.0 4.0 1.0; 0.0 1.0 4.0]);

julia> F = splu(A);

julia> F \\ [5.0, 6.0, 5.0] ≈ [1.0, 1.0, 1.0]
true

julia> (F.L * F.U)[F.perm_r, F.perm_c] ≈ A
true
```
"""
function splu(A::SparseMatrixCSC{Tv}; colperm::Symbol=:colamd) where {Tv<:SuperLUValueTypes}
    options = superlu_options_t()
    set_default_options(options)
    options.ColPerm = _column_permutation(colperm)
    return _splu(A, options)
end

function splu(A::Transpose{Tv, <:SparseMatrixCSC{Tv}}; kwargs...) where {Tv<:SuperLUValueTypes}
    return transpose(splu(parent(A); kwargs...))
end

function splu(A::Adjoint{Tv, <:SparseMatrixCSC{Tv}}; kwargs...) where {Tv<:SuperLUValueTypes}
    return adjoint(splu(parent(A); kwargs...))
end


function _splu(A::SparseMatrixCSC{Tv}, options::superlu_options_t) where {Tv<:SuperLUValueTypes}
    n = LinearAlgebra.checksquare(A)
    if n == 0
        throw(ArgumentError("matrix should not be empty"))
    elseif n > typemax(SuperLUInt) || nnz(A) > typemax(SuperLUInt)
        throw(ArgumentError("matrix is too large for SuperLU, which uses 32-bit indices"))
    end
    dtype = _get_dtype(Tv)

    nzval = nonzeros(A)
    rowind = SuperLUInt[i - 1 for i in rowvals(A)]
    colptr = SuperLUInt[i - 1 for i in SparseArrays.getcolptr(A)]

    etree = zeros(SuperLUInt, n)
    perm_r = collect(SuperLUInt, 0:n-1)
    perm_c = collect(SuperLUInt, 0:n-1)

    stat = Ref{SuperLUStat_t}()
    L = Ref{SuperMatrix{Tv, SCformat{Tv}}}()
    U = Ref{SuperMatrix{Tv, NCformat{Tv}}}()
    Glu = Ref{GlobalLU_t}()
    info = Ref{SuperLUInt}(0)

    store = Ref(NCformat{Tv}(nnz(A), pointer(nzval), pointer(rowind), pointer(colptr)))
    StatInit(stat)
    GC.@preserve nzval rowind colptr store begin
        store_pointer = Base.unsafe_convert(Ptr{NCformat{Tv}}, store)
        matrix = Ref(SuperMatrix{Tv, NCformat{Tv}}(SLU_NC, dtype, SLU_GE, n, n, store_pointer))
        permuted = Ref{SuperMatrix{Tv, NCPformat{Tv}}}()
        get_perm_c(options.ColPerm, matrix, perm_c)
        sp_preorder(options, matrix, perm_c, etree, permuted)
        gstrf(options, permuted, sp_ienv(2), sp_ienv(1), etree, perm_c, perm_r, L, U, Glu, stat, info)
        Destroy_CompCol_Permuted(permuted)
    end

    if info[] != 0
        # the factors exist if the factorization ran to the end and found a zero pivot
        if 0 < info[] <= n
            Destroy_SuperNode_Matrix(L)
            Destroy_CompCol_Matrix(U)
        end
        StatFree(stat)
        if info[] < 0
            throw(ArgumentError("invalid argument $(-info[]) of gstrf"))
        elseif info[] <= n
            throw(LinearAlgebra.SingularException(info[]))
        else
            throw(OutOfMemoryError())
        end
    end

    F = LUDecomposition{Tv}(perm_r, perm_c, L[], U[], stat[])
    finalizer(_free, F)
    return F
end

function _free(F::LUDecomposition)
    Destroy_SuperNode_Matrix(Ref(F._L))
    Destroy_CompCol_Matrix(Ref(F._U))
    StatFree(Ref(F._stat))
    return nothing
end


function _solve!(F::LUDecomposition{Tv}, B::StridedVecOrMat{Tv}, trans::trans_t) where {Tv}
    n = size(F, 1)
    if size(B, 1) != n
        throw(DimensionMismatch("factorization has size $(size(F)), but the right hand side has $(size(B, 1)) rows"))
    elseif stride(B, 1) != 1
        throw(ArgumentError("right hand side should have unit stride in the first dimension"))
    end
    lda = B isa AbstractVector ? max(1, n) : max(1, stride(B, 2))
    # the statistics of a solve are discarded, so that the solves do not share any state
    stat = Ref{SuperLUStat_t}()
    info = Ref{SuperLUInt}(0)
    StatInit(stat)
    GC.@preserve F B begin
        store = Ref(DNformat{Tv}(lda, pointer(B)))
        GC.@preserve store begin
            store_pointer = Base.unsafe_convert(Ptr{DNformat{Tv}}, store)
            rhs = Ref(SuperMatrix{Tv, DNformat{Tv}}(SLU_DN, _get_dtype(Tv), SLU_GE, n, size(B, 2), store_pointer))
            gstrs(trans, Ref(F._L), Ref(F._U), F._perm_c, F._perm_r, rhs, stat, info)
        end
    end
    StatFree(stat)
    if info[] != 0
        throw(ArgumentError("invalid argument $(-info[]) of gstrs"))
    end
    return B
end
