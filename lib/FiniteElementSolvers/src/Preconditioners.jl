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

# mutable struct AMGPreconditioner{P} <: AbstractPreconditioner
#   preconditioner::P
#   timer::TimerOutput
# end

# function AMGPreconditioner(obj::AbstractObjective, u, p, timer = TimerOutput())
#   H = hessian(obj, u, p)
#   ml = ruge_stuben(H)
#   return AMGPreconditioner(aspreconditioner(ml), timer)
# end

# function LinearAlgebra.ldiv!(y, P::AMGPreconditioner, x)
#   ldiv!(y, P.preconditioner, x)
#   return nothing
# end

# function update_preconditioner!(P::AMGPreconditioner, obj, u, p; verbose = false)
#   H = hessian(obj, u, p)
#   ml = ruge_stuben(H)
#   P.preconditioner = aspreconditioner(ml)
#   return nothing
# end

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

struct JacobiPreconditioner{P} <: AbstractPreconditioner
  inv_diag::P
  timer::TimerOutput
end

# need inplace diagonal method
function JacobiPreconditioner(objective, u, p, timer = TimerOutput())
  FEC.assemble_diagonal!(assembler(objective), mass!, u, p)
  d_mass = FEC.diagonal(asm)
  inv_diag = 1. ./ d_mass
  return JacobiPreconditioner(inv_diag, timer)
end

function LinearAlgebra.ldiv!(y, P::JacobiPreconditioner, x)
  @. y = P.inv_diag * x
  return nothing
end

function LinearAlgebra.mul!(y, P::JacobiPreconditioner, x)
  @. y = x / P.inv_diag
  return nothing
end

function update_preconditioner!(P::JacobiPreconditioner, objective, u, p; verbose = false)
  FEC.assemble_diagonal!(assembler(objective), mass, u, p)
  d = FEC.diagonal(asm)
  P.inv_diag .= 1. ./ d
  return nothing
end

struct LLDLPreconditioner{P} <: AbstractPreconditioner
  preconditioner::P
  timer::TimerOutput
end

function LLDLPreconditioner(objective, u, p, timer = TimerOutput())
  H = hessian_symmetric(objective, u, p)
  P = LimitedLDLFactorizations.lldl(H)
  return LLDLPreconditioner(P, timer)
end

function update_preconditioner!(P::LLDLPreconditioner, H::AbstractMatrix; verbose = false)
  @timeit timer(P) "LLDLPreconditioner - update_preconditioner!" begin
    H = Symmetric(H)
    attempt = 1
    while attempt < 10
      if verbose
        @info "Updating preconditioner, attempt = $attempt"
      end
      try
        if attempt == 1
          lldl_factorize!(P.preconditioner, H)
        else
          shift = 10.0^(-5 + attempt)
          update_shift!(P.preconditioner, shift)
          lldl_factorize!(P.preconditioner, H)
        end
        return nothing
      catch e
        @info e
        @info "Failed to factor preconditioner. Attempting again"
        attempt += 1 
      end
    end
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
