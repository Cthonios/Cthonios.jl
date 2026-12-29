abstract type AbstractPreconditioner end

"""
$(TYPEDSIGNATURES)
Update `P` at `u`. Preconditioners made from the Hessian ``H`` have a method
`update_preconditioner!(P, H)` for when it is already assembled.
"""
function update_preconditioner!(P::AbstractPreconditioner, objective, u, p; verbose = false)
  H = @timeit timer(P) "Preconditioner - hessian" hessian(objective, u, p)
  return update_preconditioner!(P, H; verbose = verbose)
end

# fall back methods
LinearAlgebra.ldiv!(y, P::AbstractPreconditioner, x) = ldiv!(y, P.preconditioner, x)
timer(P::T) where T <: AbstractPreconditioner = P.timer

"""
$(TYPEDEF)
Smoothed aggregation multigrid with the rigid body modes as near null space.
$(TYPEDFIELDS)
"""
mutable struct AMGPreconditioner{P, M, B, S} <: AbstractPreconditioner
  preconditioner::P
  matrix::M
  near_null_space::B
  settings::S
  timer::TimerOutput
end

"""
$(TYPEDSIGNATURES)
`settings` go to `AlgebraicMultigrid.smoothed_aggregation`.
"""
function AMGPreconditioner(obj::AbstractObjective, u, p, timer = TimerOutput(); settings...)
  @timeit timer "AMGPreconditioner - setup" begin
    H = hessian(obj, u, p)
    B = _near_null_space(assembler(obj), p)
    M, ml = _multigrid(H, B, settings)
  end
  return AMGPreconditioner(AMG.aspreconditioner(ml), M, B, settings, timer)
end

LinearAlgebra.mul!(y, P::AMGPreconditioner, v) = mul!(y, P.matrix, v)

function update_preconditioner!(P::AMGPreconditioner, objective, u, p; verbose = false)
  H = @timeit timer(P) "Preconditioner - hessian" hessian(objective, u, p)
  P.near_null_space = _near_null_space(assembler(objective), p)
  return update_preconditioner!(P, H; verbose = verbose)
end

"""
$(TYPEDSIGNATURES)
Build the multigrid levels of ``H``, shifted like in [`CholeskyPreconditioner`](@ref)
when a level shows that it is not positive definite.
"""
function update_preconditioner!(P::AMGPreconditioner, H::AbstractMatrix; verbose = false)
  @timeit timer(P) "AMGPreconditioner - update_preconditioner!" begin
    P.matrix, ml = _multigrid(H, P.near_null_space, P.settings; verbose = verbose)
    P.preconditioner = AMG.aspreconditioner(ml)
  end
  return nothing
end

"""
$(TYPEDSIGNATURES)
Near null space of the stiffness of `asm`, one row per unknown and one column per mode.
The tangent of an unstressed body vanishes for rigid motions about its current
configuration, so the rotations are those of the deformed mesh. Fields other than the
displacement, and problems without one, contribute constants.
"""
function _near_null_space(asm, p)
  dof = asm.dof
  X = p.coords
  ND, NN = size(X)
  NF = size(p.field, 1)
  if NF >= ND
    U = NF == ND ? p.field : H1Field(p.field[1:ND, :])
    modes = FEC.rigid_body_modes(FEC.function_space(dof), U)
    n_displ, n_modes = ND, size(modes, 1)
  else
    n_displ, n_modes = 0, 0
  end

  B = zeros(eltype(X), NF, NN, n_modes + NF - n_displ)
  if n_displ > 0
    B[1:ND, :, 1:n_modes] .= reshape(transpose(modes), ND, NN, n_modes)
  end
  for f in n_displ + 1:NF
    B[f, :, n_modes + f - n_displ] .= one(eltype(B))
  end
  B = reshape(B, NF * NN, :)

  if FEC._is_condensed(dof)
    B[dof.dirichlet_dofs, :] .= zero(eltype(B))
    return B
  end
  return B[dof.unknown_dofs, :]
end

function _multigrid(H, B, settings; verbose = false)
  # H may be assembler storage, which the levels would share
  H = copy(H)
  D = Diagonal(abs.(diag(H)))
  for attempt in 0:9
    if verbose
      @info "Updating preconditioner, attempt = $attempt"
    end
    M = attempt == 0 ? H : H + 10.0^(attempt - 5) * D
    # aggregates with fewer dofs than modes leave empty rows on the coarse levels
    ml = AMG.smoothed_aggregation(M; B = B, coarse_solver = AMG.Pinv, settings...)
    _is_positive_semidefinite(ml) && return M, ml
    @info "Preconditioner is not positive definite. Attempting again"
  end
  error("Could not make a positive definite multigrid preconditioner")
end

# necessary conditions, since every level is a Galerkin projection of the first
function _is_positive_semidefinite(ml)
  all(level -> all(>=(0), diag(level.A)), ml.levels) || return false
  λ = eigvals!(Symmetric(Matrix(ml.final_A)))
  return first(λ) >= -sqrt(eps(eltype(λ))) * last(λ)
end

"""
$(TYPEDEF)
$(TYPEDFIELDS)
"""
mutable struct CholeskyPreconditioner{P, M} <: AbstractPreconditioner
  preconditioner::P
  matrix::M
  timer::TimerOutput
end

"""
$(TYPEDSIGNATURES)
"""
function CholeskyPreconditioner(obj::AbstractObjective, u, p, timer = TimerOutput())
  @timeit timer "CholeskyPreconditioner - setup" begin
    H = hessian(obj, u, p) |> Symmetric
    F = cholesky(H; check = false)
    M = copy(parent(H))
    P = CholeskyPreconditioner{typeof(F), typeof(M)}(F, M, timer)
    issuccess(F) || update_preconditioner!(P, obj, u, p)
  end
  return P
end

"""
$(TYPEDSIGNATURES)
"""
function LinearAlgebra.ldiv!(y, P::CholeskyPreconditioner, v)
  ldiv!(y, P.preconditioner, v)
  return nothing
end

"""
$(TYPEDSIGNATURES)
``y = M v``, the operator whose inverse `ldiv!` applies.
"""
function LinearAlgebra.mul!(y, P::CholeskyPreconditioner, v)
  mul!(y, P.matrix, v)
  return nothing
end

"""
$(TYPEDSIGNATURES)
Factor the Hessian ``H``, or ``H + s |\\mathrm{diag}(H)|`` with the first
``s = 10^{-4}, 10^{-3}, \\dots`` that makes it positive definite, as OptimiSM does.
"""
function update_preconditioner!(P::CholeskyPreconditioner, H::AbstractMatrix; verbose = false)
  @timeit timer(P) "CholeskyPreconditioner - update_preconditioner!" begin
    # H may be assembler storage
    H = copy(H)
    D = Diagonal(abs.(diag(H)))
    # the symbolic factorization only holds for one sparsity, contact changes it
    if !_same_sparsity(H, P.matrix)
      P.preconditioner = cholesky(Symmetric(H); check = false)
    end
    for attempt in 0:9
      if verbose
        @info "Updating preconditioner, attempt = $attempt"
      end
      P.matrix = attempt == 0 ? H : H + 10.0^(attempt - 5) * D
      cholesky!(P.preconditioner, Symmetric(P.matrix); check = false)
      issuccess(P.preconditioner) && return nothing
      @info "Failed to factor preconditioner. Attempting again"
    end
  end
  return nothing
end

_same_sparsity(A, B) =
  size(A) == size(B) && A.colptr == B.colptr && A.rowval == B.rowval

"""
$(TYPEDEF)
Inverse of the absolute value of the Hessian diagonal.
$(TYPEDFIELDS)
"""
struct JacobiPreconditioner{P} <: AbstractPreconditioner
  inv_diag::P
  timer::TimerOutput
end

"""
$(TYPEDSIGNATURES)
"""
function JacobiPreconditioner(objective, u, p, timer = TimerOutput())
  P = JacobiPreconditioner(similar(u), timer)
  update_preconditioner!(P, objective, u, p)
  return P
end

function LinearAlgebra.ldiv!(y, P::JacobiPreconditioner, x)
  @. y = P.inv_diag * x
  return nothing
end

function LinearAlgebra.mul!(y, P::JacobiPreconditioner, x)
  @. y = x / P.inv_diag
  return nothing
end

function update_preconditioner!(P::JacobiPreconditioner, H::AbstractMatrix; verbose = false)
  @timeit timer(P) "JacobiPreconditioner - update_preconditioner!" begin
    P.inv_diag .= _safe_inv_abs.(diag(H))
  end
  return nothing
end

_safe_inv_abs(d) = ifelse(iszero(d), one(d), inv(abs(d)))

"""
$(TYPEDEF)
Incomplete factorization ``L |D| L^T``. The absolute value keeps it positive definite
for an indefinite Hessian.
$(TYPEDFIELDS)
"""
mutable struct LLDLPreconditioner{P, V} <: AbstractPreconditioner
  preconditioner::P
  scratch::V
  timer::TimerOutput
end

"""
$(TYPEDSIGNATURES)
"""
function LLDLPreconditioner(objective, u, p, timer = TimerOutput())
  @timeit timer "LLDLPreconditioner - setup" begin
    F = _lldl(hessian(objective, u, p))
  end
  return LLDLPreconditioner(F, similar(u), timer)
end

function _lldl(H)
  F = lldl(tril(H))
  factorized(F) || error("Incomplete LDL factorization failed")
  F.D .= abs.(F.D)
  return F
end

function LinearAlgebra.mul!(y, P::LLDLPreconditioner, v)
  F, w = P.preconditioner, P.scratch
  # F.L is strictly lower triangular
  L = F.L
  w .= view(v, F.P)
  mul!(w, L', view(v, F.P), true, true)
  w .*= F.D
  y[F.P] = w + L * w
  return nothing
end

function update_preconditioner!(P::LLDLPreconditioner, H::AbstractMatrix; verbose = false)
  @timeit timer(P) "LLDLPreconditioner - update_preconditioner!" begin
    # contact changes the sparsity, which the factorization can not follow
    P.preconditioner = _lldl(H)
  end
  return nothing
end

"""
$(TYPEDEF)
$(TYPEDFIELDS)
"""
mutable struct LUPreconditioner{P, M} <: AbstractPreconditioner
  preconditioner::P
  matrix::M
  timer::TimerOutput
end

"""
$(TYPEDSIGNATURES)
"""
function LUPreconditioner(obj::AbstractObjective, u, p, timer = TimerOutput())
  @timeit timer "LUPreconditioner - setup" begin
    H = hessian(obj, u, p)
    P = lu(H)
    M = copy(H)
  end
  return LUPreconditioner{typeof(P), typeof(M)}(P, M, timer)
end

"""
$(TYPEDSIGNATURES)
"""
function LinearAlgebra.ldiv!(y, P::LUPreconditioner, v)
  ldiv!(y, P.preconditioner, v)
  return nothing
end

LinearAlgebra.mul!(y, P::LUPreconditioner, v) = mul!(y, P.matrix, v)

function update_preconditioner!(P::LUPreconditioner, H::AbstractMatrix; verbose = false)
  @timeit timer(P) "LUPreconditioner - update_preconditioner!" begin
    P.matrix = copy(H)
    lu!(P.preconditioner, H)
  end
  return nothing
end

struct NoPreconditioner <: AbstractPreconditioner
  timer::TimerOutput
end

function NoPreconditioner(obj, u, p, timer = TimerOutput())
  return NoPreconditioner(timer)
end

function LinearAlgebra.ldiv!(y, P::NoPreconditioner, v)
  ldiv!(y, I, v)
  return nothing
end

function LinearAlgebra.mul!(y, P::NoPreconditioner, v)
  copyto!(y, v)
  return nothing
end

function update_preconditioner!(P::NoPreconditioner, obj, u, p; verbose=false)
  return nothing
end

update_preconditioner!(P::NoPreconditioner, H::AbstractMatrix; verbose = false) = nothing
