function solve_svm_block(system::BoundarySystemM; row_weighted::Bool = true,
                         regularization::Real = 0.0)
    A = system.A
    B = system.B
    if row_weighted
        scale = row_weight(system)
        A = A .* scale
        B = B .* scale
    end

    if regularization == 0
        X = -(A \ B)
    else
        lhs = A' * A + CT(regularization) * Matrix{CT}(I, size(A, 2), size(A, 2))
        rhs = A' * B
        X = -(lhs \ rhs)
    end

    nn2 = size(B, 2)
    return blocked_order(X[1:nn2, :])
end

function solve_pmm_block(system::BoundarySystemM; regularization::Real = 0.0)
    A, B = weighted_blocks(system)
    lhs = A' * A
    rhs = A' * B
    if regularization != 0
        lhs += CT(regularization) * Matrix{CT}(I, size(lhs, 1), size(lhs, 2))
    end
    X = -(lhs \ rhs)

    nn2 = size(B, 2)
    return blocked_order(X[1:nn2, :])
end

function _tmatrix_from_boundary_blocks(shape, lambda::Real, nmax::Integer,
                                       ngauss::Integer, block_solver; kwargs...)
    blocks = Matrix{CT}[]
    for m in 0:nmax
        system = boundary_system_m(shape, lambda, nmax, m, ngauss)
        push!(blocks, block_solver(system; kwargs...))
    end
    return axisymmetric_tmatrix_from_blocks(blocks, nmax)
end

function svm_tmatrix(shape, lambda::Real, nmax::Integer, ngauss::Integer;
                     row_weighted::Bool = true,
                     regularization::Real = 0.0)
    return _tmatrix_from_boundary_blocks(shape, lambda, nmax, ngauss,
                                         solve_svm_block;
                                         row_weighted = row_weighted,
                                         regularization = regularization)
end

function pmm_tmatrix(shape, lambda::Real, nmax::Integer, ngauss::Integer;
                     regularization::Real = 0.0)
    return _tmatrix_from_boundary_blocks(shape, lambda, nmax, ngauss,
                                         solve_pmm_block;
                                         regularization = regularization)
end

# ── TransitionMatrices.jl AbstractFixedSolver integration ────────────────────

"""
    SVM(nₘₐₓ, Ng; row_weighted = true, regularization = 0.0)

Surface-matching / separation-of-variables method solver implementing
`TransitionMatrices.AbstractFixedSolver` for axisymmetric shapes.
"""
struct SVM <: TransitionMatrices.AbstractFixedSolver
    nₘₐₓ::Int
    Ng::Int
    row_weighted::Bool
    regularization::Float64
    function SVM(nₘₐₓ::Integer, Ng::Integer;
                 row_weighted::Bool = true, regularization::Real = 0.0)
        n = Int(nₘₐₓ)
        ng = Int(Ng)
        reg = Float64(regularization)
        n >= 1 || throw(ArgumentError("nₘₐₓ must be >= 1"))
        ng >= 1 || throw(ArgumentError("Ng must be >= 1"))
        reg >= 0 || throw(ArgumentError("regularization must be >= 0"))
        return new(n, ng, Bool(row_weighted), reg)
    end
end

"""
    PMM(nₘₐₓ, Ng; regularization = 0.0)

Point-matching method solver implementing
`TransitionMatrices.AbstractFixedSolver` for axisymmetric shapes.
"""
struct PMM <: TransitionMatrices.AbstractFixedSolver
    nₘₐₓ::Int
    Ng::Int
    regularization::Float64
    function PMM(nₘₐₓ::Integer, Ng::Integer; regularization::Real = 0.0)
        n = Int(nₘₐₓ)
        ng = Int(Ng)
        reg = Float64(regularization)
        n >= 1 || throw(ArgumentError("nₘₐₓ must be >= 1"))
        ng >= 1 || throw(ArgumentError("Ng must be >= 1"))
        reg >= 0 || throw(ArgumentError("regularization must be >= 0"))
        return new(n, ng, reg)
    end
end

"""
    PMMGuidedIITM(nₘₐₓ; Nr = 6, Ntheta = 40, ngauss = 120,
                  max_rows_per_column = 8, regularization = 1e-4,
                  step_tol = 0.75, gate_kwargs...)

PMM-residual-gated IITM solver implementing
`TransitionMatrices.AbstractFixedSolver` for axisymmetric shapes.
"""
struct PMMGuidedIITM{K<:NamedTuple} <: TransitionMatrices.AbstractFixedSolver
    nₘₐₓ::Int
    Nr::Int
    Ntheta::Int
    ngauss::Int
    max_rows_per_column::Int
    regularization::Float64
    step_tol::Float64
    gate_kwargs::K
    function PMMGuidedIITM(nₘₐₓ::Integer; Nr::Integer = 6, Ntheta::Integer = 40,
                           ngauss::Integer = 120, max_rows_per_column::Integer = 8,
                           regularization::Real = 1e-4, step_tol::Real = 0.75,
                           gate_kwargs...)
        n = Int(nₘₐₓ)
        n >= 1 || throw(ArgumentError("nₘₐₓ must be >= 1"))
        gk = NamedTuple(gate_kwargs)
        return new{typeof(gk)}(n, Int(Nr), Int(Ntheta), Int(ngauss),
                               Int(max_rows_per_column), Float64(regularization),
                               Float64(step_tol), gk)
    end
end

function TransitionMatrices.transition_matrix(shape::TransitionMatrices.AbstractShape,
                                              lambda::Real, slv::SVM)
    return svm_tmatrix(shape, lambda, slv.nₘₐₓ, slv.Ng;
                       row_weighted = slv.row_weighted,
                       regularization = slv.regularization)
end

function TransitionMatrices.transition_matrix(shape::TransitionMatrices.AbstractShape,
                                              lambda::Real, slv::PMM)
    return pmm_tmatrix(shape, lambda, slv.nₘₐₓ, slv.Ng;
                       regularization = slv.regularization)
end

function TransitionMatrices.transition_matrix(shape::TransitionMatrices.AbstractShape,
                                              lambda::Real, slv::PMMGuidedIITM)
    res = pmm_guided_iitm(shape, lambda, slv.nₘₐₓ;
                          Nr = slv.Nr, Ntheta = slv.Ntheta, ngauss = slv.ngauss,
                          max_rows_per_column = slv.max_rows_per_column,
                          regularization = slv.regularization,
                          step_tol = slv.step_tol,
                          slv.gate_kwargs...)
    return res.T
end
