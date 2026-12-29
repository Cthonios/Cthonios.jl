abstract type AbstractPredictor end

"""
$(TYPEDEF)
Start from the solution of the last step.
"""
struct NoPredictor <: AbstractPredictor
end

function NoPredictor(o, u, p, P = I)
    return NoPredictor()
end

function solve!(::NoPredictor, objective, u, p, P)
    return nothing
end

"""
$(TYPEDEF)
Start from the linearized response to the increment of the boundary conditions.
$(TYPEDFIELDS)
"""
struct TangentPredictor{A, F, V, P, S} <: AbstractPredictor
    assembler::A
    U::F
    ΔU::F
    ΔUf::V
    R::F
    Rf::V
    dp::P
    linear_solver::S
    timer::TimerOutput
end

function TangentPredictor(o, u, p, solver_type = Val{:cg}(), timer = TimerOutput())
    @timeit timer "TangentPredictor - setup" begin
        dof = DofManager{true}(o.assembler.dof.var)
        asm = SparseMatrixAssembler(
            dof;
            matrix_free = true,
            use_inplace_methods = FiniteElementContainers._use_inplace_methods(o.assembler)
        )
        U = create_field(asm)
        ΔU = create_field(asm)
        ΔUf = create_unknowns(o)
        R = create_field(asm)
        Rf = create_unknowns(o)
        dp = deepcopy(p)

        # setup krylov solver workspace
        Kff = stiffness(o.assembler)
        linear_solver = KrylovSolver(solver_type, Kff, Rf; timer = timer)

        return TangentPredictor(asm, U, ΔU, ΔUf, R, Rf, dp, linear_solver, timer)
    end
end

function solve!(predictor::TangentPredictor, objective, Uf, p, P)
    @timeit predictor.timer "TangentPredictor - solve!" begin
        asm = objective.assembler

        # p is already at t_{n+1}; the predictor linearizes about the
        # converged state at t_n, so dp holds t_n and the old internal state
        predictor.dp.times.Δt = p.times.Δt
        predictor.dp.times.time_current = p.times.time_current - p.times.Δt
        copyto!(predictor.dp.state_old, p.state_old)
        copyto!(predictor.dp.state_new, p.state_old)

        @timeit predictor.timer "update bc values" begin
            FiniteElementContainers.update_bc_values!(
                predictor.dp.dirichlet_bcs, p.coords, predictor.dp.times.time_current
            )
            FiniteElementContainers.update_bc_values!(
                predictor.dp.neumann_bcs, predictor.assembler, p.coords, predictor.dp.times.time_current
            )
        end

        @timeit predictor.timer "update field" begin
            fill!(predictor.U, 0.0)
            update_field_unknowns!(predictor.U, asm.dof, Uf)
            update_field_dirichlet_bcs!(predictor.U, predictor.dp.dirichlet_bcs)
        end

        # get stiffness Kff at the converged state of t_n
        @timeit predictor.timer "assembly" begin
            assemble_stiffness!(asm, stiffness!, Uf, predictor.dp)
            Kff = stiffness(asm)
        end

        # bc increments, stored as t_n - t_{n+1}
        @timeit predictor.timer "update bc values" begin
            predictor.dp.dirichlet_bcs.bc_cache.vals .= predictor.dp.dirichlet_bcs.bc_cache.vals .- p.dirichlet_bcs.bc_cache.vals
            for (bc, dbc) in zip(values(p.neumann_bcs.bc_caches), values(predictor.dp.neumann_bcs.bc_caches))
                dbc.vals .= dbc.vals .- bc.vals
            end
        end

        # form right hand side for predictor solve
        @timeit predictor.timer "update field" begin
            update_field_dirichlet_bcs!(predictor.ΔU, predictor.dp.dirichlet_bcs)
        end

        @timeit predictor.timer "assembly" begin
            assemble_matrix_action!(
                predictor.R, predictor.assembler.vector_pattern, predictor.assembler.dof, 
                stiffness_action!, predictor.U, predictor.ΔU, predictor.dp;
                use_inplace_methods = FiniteElementContainers._use_inplace_methods(predictor.assembler)
            )

            # tack on Neumann bc increment
            FiniteElementContainers.assemble_vector_weakly_enforced_bc!(
                predictor.R, predictor.assembler.dof, predictor.ΔU,
                predictor.dp.coords, predictor.dp.neumann_bcs
            )
            # TODO need to add body forces / point loads
            FiniteElementContainers.extract_field_unknowns!(predictor.Rf, asm.dof, predictor.R)
        end

        # solve and update current solution
        ΔUf = solve!(predictor.linear_solver, Kff, predictor.Rf, P)
        Uf .+= ΔUf
    end
    return nothing
end
