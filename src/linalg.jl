using LinearAlgebra: AdjointFactorization, TransposeFactorization

function LinearAlgebra.ldiv!(F::LUDecomposition{Tv}, B::StridedVecOrMat{Tv}) where {Tv}
    return _solve!(F, B, NOTRANS)
end

function LinearAlgebra.ldiv!(
    F::TransposeFactorization{Tv, LUDecomposition{Tv}},
    B::StridedVecOrMat{Tv}
) where {Tv}
    return _solve!(parent(F), B, TRANS)
end

function LinearAlgebra.ldiv!(
    F::AdjointFactorization{Tv, LUDecomposition{Tv}},
    B::StridedVecOrMat{Tv}
) where {Tv}
    return _solve!(parent(F), B, CONJ)
end

# A real factorization with a complex right hand side: the real and the imaginary parts are
# solved separately.
function LinearAlgebra.ldiv!(
    F::Union{
        LUDecomposition{Tv},
        TransposeFactorization{Tv, LUDecomposition{Tv}},
        AdjointFactorization{Tv, LUDecomposition{Tv}}
    },
    B::StridedVecOrMat{Complex{Tv}}
) where {Tv<:Union{Float32, Float64}}
    real_part = ldiv!(F, real(B))
    imaginary_part = ldiv!(F, imag(B))
    B .= complex.(real_part, imaginary_part)
    return B
end
