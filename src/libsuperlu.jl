# Low-level bindings of the sequential SuperLU library (versions 5 and 7).
#
# Only the part of the library which the package uses is bound. The bindings assume that
# `int_t` of SuperLU is a 32-bit integer, which is how SuperLU_jll is built, and they
# restrict themselves to the declarations which versions 5 and 7 share.

using CEnum: @cenum
using SuperLU_jll: libsuperlu

const SuperLUInt = Cint
const flops_t = Cfloat

@cenum fact_t::UInt32 begin
    DOFACT = 0
    SamePattern = 1
    SamePattern_SameRowPerm = 2
    FACTORED = 3
end

@cenum yes_no_t::UInt32 begin
    NO = 0
    YES = 1
end

# Versions 5 and 7 of SuperLU agree on the orderings below. The values which follow
# (ZOLTAN, MY_PERMC) differ between the two, so they are left out.
@cenum colperm_t::UInt32 begin
    NATURAL = 0
    MMD_ATA = 1
    MMD_AT_PLUS_A = 2
    COLAMD = 3
    METIS_AT_PLUS_A = 4
    PARMETIS = 5
end

@cenum trans_t::UInt32 begin
    NOTRANS = 0
    TRANS = 1
    CONJ = 2
end

@cenum IterRefine_t::UInt32 begin
    NOREFINE = 0
    SLU_SINGLE = 1
    SLU_DOUBLE = 2
    SLU_EXTRA = 3
end

@cenum rowperm_t::UInt32 begin
    NOROWPERM = 0
    LargeDiag_MC64 = 1
    LargeDiag_HWPM = 2
    MY_PERMR = 3
end

@cenum norm_t::UInt32 begin
    ONE_NORM = 0
    TWO_NORM = 1
    INF_NORM = 2
end

@cenum milu_t::UInt32 begin
    SILU = 0
    SMILU_1 = 1
    SMILU_2 = 2
    SMILU_3 = 3
end

@cenum LU_space_t::UInt32 begin
    SYSTEM = 0
    USER = 1
end

@cenum PhaseType::UInt32 begin
    COLPERM = 0
    ROWPERM = 1
    RELAX = 2
    ETREE = 3
    EQUIL = 4
    SYMBFAC = 5
    DIST = 6
    FACT = 7
    COMM = 8
    COMM_DIAG = 9
    COMM_RIGHT = 10
    COMM_DOWN = 11
    SOL_COMM = 12
    SOL_GEMM = 13
    SOL_TRSM = 14
    SOL_TOT = 15
    RCOND = 16
    SOLVE = 17
    REFINE = 18
    TRSV = 19
    GEMV = 20
    FERR = 21
    NPHASES = 22
end

@cenum Stype_t::UInt32 begin
    SLU_NC = 0
    SLU_NCP = 1
    SLU_NR = 2
    SLU_SC = 3
    SLU_SCP = 4
    SLU_SR = 5
    SLU_DN = 6
    SLU_NR_loc = 7
end

@cenum Dtype_t::UInt32 begin
    SLU_S = 0
    SLU_D = 1
    SLU_C = 2
    SLU_Z = 3
end

@cenum Mtype_t::UInt32 begin
    SLU_GE = 0
    SLU_TRLU = 1
    SLU_TRUU = 2
    SLU_TRL = 3
    SLU_TRU = 4
    SLU_SYL = 5
    SLU_SYU = 6
    SLU_HEL = 7
    SLU_HEU = 8
end

mutable struct superlu_options_t
    Fact::fact_t
    Equil::yes_no_t
    ColPerm::colperm_t
    Trans::trans_t
    IterRefine::IterRefine_t
    DiagPivotThresh::Cdouble
    SymmetricMode::yes_no_t
    PivotGrowth::yes_no_t
    ConditionNumber::yes_no_t
    RowPerm::rowperm_t
    ILU_DropRule::Cint
    ILU_DropTol::Cdouble
    ILU_FillFactor::Cdouble
    ILU_Norm::norm_t
    ILU_FillTol::Cdouble
    ILU_MILU::milu_t
    ILU_MILU_Dim::Cdouble
    ParSymbFact::yes_no_t
    ReplaceTinyPivot::yes_no_t
    SolveInitialized::yes_no_t
    RefineInitialized::yes_no_t
    PrintStat::yes_no_t
    nnzL::Cint
    nnzU::Cint
    num_lookaheads::Cint
    lookahead_etree::yes_no_t
    SymPattern::yes_no_t
    superlu_options_t() = new()
end

struct ExpHeader
    size::SuperLUInt
    mem::Ptr{Cvoid}
end

struct LU_stack_t
    size::SuperLUInt
    used::SuperLUInt
    top1::SuperLUInt
    top2::SuperLUInt
    array::Ptr{Cvoid}
end

struct SuperLUStat_t
    panel_histo::Ptr{Cint}
    utime::Ptr{Cdouble}
    ops::Ptr{flops_t}
    TinyPivots::Cint
    RefineSteps::Cint
    expansions::Cint
end

struct GlobalLU_t
    xsup::Ptr{Cint}
    supno::Ptr{Cint}
    lsub::Ptr{SuperLUInt}
    xlsub::Ptr{SuperLUInt}
    lusup::Ptr{Cvoid}
    xlusup::Ptr{SuperLUInt}
    ucol::Ptr{Cvoid}
    usub::Ptr{SuperLUInt}
    xusub::Ptr{SuperLUInt}
    nzlmax::SuperLUInt
    nzumax::SuperLUInt
    nzlumax::SuperLUInt
    n::Cint
    MemModel::LU_space_t
    num_expansions::Cint
    expanders::Ptr{ExpHeader}
    stack::LU_stack_t
end

abstract type SuperLUStorageFormat{Tv<:Number} end

struct SuperMatrix{Tv, StorageFormat<:SuperLUStorageFormat{Tv}}
    Stype::Stype_t
    Dtype::Dtype_t
    Mtype::Mtype_t
    nrow::SuperLUInt
    ncol::SuperLUInt
    Store::Ptr{StorageFormat}
end

# compressed column
struct NCformat{Tv} <: SuperLUStorageFormat{Tv}
    nnz::SuperLUInt
    nzval::Ptr{Tv}
    rowind::Ptr{SuperLUInt}
    colptr::Ptr{SuperLUInt}
end

# compressed column with supernodes
struct SCformat{Tv} <: SuperLUStorageFormat{Tv}
    nnz::SuperLUInt
    nsuper::SuperLUInt
    nzval::Ptr{Tv}
    nzval_colptr::Ptr{SuperLUInt}
    rowind::Ptr{SuperLUInt}
    rowind_colptr::Ptr{SuperLUInt}
    col_to_sup::Ptr{Cint}
    sup_to_col::Ptr{Cint}
end

# compressed column with permuted columns
struct NCPformat{Tv} <: SuperLUStorageFormat{Tv}
    nnz::SuperLUInt
    nzval::Ptr{Tv}
    rowind::Ptr{SuperLUInt}
    colbeg::Ptr{SuperLUInt}
    colend::Ptr{SuperLUInt}
end

# dense, column major
struct DNformat{Tv} <: SuperLUStorageFormat{Tv}
    lda::SuperLUInt
    nzval::Ptr{Tv}
end

for (prefix, elty) in [(:s, Float32), (:d, Float64), (:c, ComplexF32), (:z, ComplexF64)]
    gstrf_name = QuoteNode(Symbol(prefix, :gstrf))
    gstrs_name = QuoteNode(Symbol(prefix, :gstrs))
    @eval begin
        function gstrf(
            options::superlu_options_t,
            A::Ref{SuperMatrix{$elty, NCPformat{$elty}}},
            relax::Integer,
            panel_size::Integer,
            etree::Vector{Cint},
            perm_c::Vector{Cint},
            perm_r::Vector{Cint},
            L::Ref{SuperMatrix{$elty, SCformat{$elty}}},
            U::Ref{SuperMatrix{$elty, NCformat{$elty}}},
            Glu::Ref{GlobalLU_t},
            stat::Ref{SuperLUStat_t},
            info::Ref{SuperLUInt}
        )
            ccall(
                ($gstrf_name, libsuperlu), Cvoid,
                (
                    Ref{superlu_options_t},
                    Ref{SuperMatrix{$elty, NCPformat{$elty}}},
                    Cint, Cint, Ptr{Cint},
                    Ptr{Cvoid}, SuperLUInt,
                    Ptr{Cint}, Ptr{Cint},
                    Ref{SuperMatrix{$elty, SCformat{$elty}}},
                    Ref{SuperMatrix{$elty, NCformat{$elty}}},
                    Ref{GlobalLU_t}, Ref{SuperLUStat_t}, Ref{SuperLUInt}
                ),
                options, A, relax, panel_size, etree, C_NULL, 0, perm_c, perm_r, L, U, Glu, stat, info
            )
        end

        function gstrs(
            trans::trans_t,
            L::Ref{SuperMatrix{$elty, SCformat{$elty}}},
            U::Ref{SuperMatrix{$elty, NCformat{$elty}}},
            perm_c::Vector{Cint},
            perm_r::Vector{Cint},
            B::Ref{SuperMatrix{$elty, DNformat{$elty}}},
            stat::Ref{SuperLUStat_t},
            info::Ref{Cint}
        )
            ccall(
                ($gstrs_name, libsuperlu), Cvoid,
                (
                    trans_t,
                    Ref{SuperMatrix{$elty, SCformat{$elty}}},
                    Ref{SuperMatrix{$elty, NCformat{$elty}}},
                    Ptr{Cint}, Ptr{Cint},
                    Ref{SuperMatrix{$elty, DNformat{$elty}}},
                    Ref{SuperLUStat_t}, Ref{Cint}
                ),
                trans, L, U, perm_c, perm_r, B, stat, info
            )
        end
    end
end

function set_default_options(options::superlu_options_t)
    ccall((:set_default_options, libsuperlu), Cvoid, (Ref{superlu_options_t},), options)
end

sp_ienv(i::Integer) = ccall((:sp_ienv, libsuperlu), Cint, (Cint,), i)

function StatInit(stat::Ref{SuperLUStat_t})
    ccall((:StatInit, libsuperlu), Cvoid, (Ref{SuperLUStat_t},), stat)
end

function StatFree(stat::Ref{SuperLUStat_t})
    ccall((:StatFree, libsuperlu), Cvoid, (Ref{SuperLUStat_t},), stat)
end

function get_perm_c(
    ispec::colperm_t,
    A::Ref{SuperMatrix{Tv, NCformat{Tv}}},
    perm_c::Vector{Cint}
) where {Tv}
    ccall(
        (:get_perm_c, libsuperlu), Cvoid,
        (Cint, Ref{SuperMatrix{Tv, NCformat{Tv}}}, Ptr{Cint}),
        ispec, A, perm_c
    )
end

function sp_preorder(
    options::superlu_options_t,
    A::Ref{SuperMatrix{Tv, NCformat{Tv}}},
    perm_c::Vector{Cint},
    etree::Vector{Cint},
    AC::Ref{SuperMatrix{Tv, NCPformat{Tv}}}
) where {Tv}
    ccall(
        (:sp_preorder, libsuperlu), Cvoid,
        (
            Ref{superlu_options_t},
            Ref{SuperMatrix{Tv, NCformat{Tv}}},
            Ptr{Cint}, Ptr{Cint},
            Ref{SuperMatrix{Tv, NCPformat{Tv}}}
        ),
        options, A, perm_c, etree, AC
    )
end

function Destroy_CompCol_Matrix(A::Ref{SuperMatrix{Tv, NCformat{Tv}}}) where {Tv}
    ccall((:Destroy_CompCol_Matrix, libsuperlu), Cvoid, (Ref{SuperMatrix{Tv, NCformat{Tv}}},), A)
end

function Destroy_SuperNode_Matrix(A::Ref{SuperMatrix{Tv, SCformat{Tv}}}) where {Tv}
    ccall((:Destroy_SuperNode_Matrix, libsuperlu), Cvoid, (Ref{SuperMatrix{Tv, SCformat{Tv}}},), A)
end

function Destroy_CompCol_Permuted(A::Ref{SuperMatrix{Tv, NCPformat{Tv}}}) where {Tv}
    ccall((:Destroy_CompCol_Permuted, libsuperlu), Cvoid, (Ref{SuperMatrix{Tv, NCPformat{Tv}}},), A)
end
