function test_contact_gpu(ArrayType)
    Random.seed!(3)
    form = CM.PenaltyContact(1.e2)
    X1, c1, _ = two_surface_problem(:quad4, :quad4, 0.02; dim = 3, n_a = 3, n_b = 2)
    # tri3 is padded to the quad4 capacity; device compile time grows quickly with capacity
    X2, c2, _ = two_surface_problem(:tri3, :quad4, 0.02; dim = 3, n_a = 2, n_b = 2, q_degree = 3)
    n1 = size(X1, 2)
    shift(s) = CM.ContactSurface(s.basis, s.quadrature_points, s.quadrature_weights, s.facets .+ n1)
    surfs = CM.pad_surfaces([c1.side_a, c1.side_b, shift(c2.side_a), shift(c2.side_b)])
    caches = [CM.ContactPairCache(surfs[1], surfs[2]), CM.ContactPairCache(surfs[3], surfs[4])]
    X = H1Field(hcat(X1, X2))
    U = H1Field(hcat(2.e-3 * randn(size(X1)), 2.e-3 * randn(size(X2))))
    V = H1Field(randn(size(X)))
    zero_field() = H1Field(zeros(size(X)))

    gcaches = adapt(ArrayType, caches)
    @test gcaches isa Vector
    @test isconcretetype(eltype(gcaches))
    @test gcaches[1].interactions isa ArrayType
    gX, gU, gV = adapt(ArrayType, X), adapt(ArrayType, U), adapt(ArrayType, V)

    @test CM.update_interactions!(gcaches, gX, gU) == CM.update_interactions!(caches, X, U)
    for (c, g) in zip(caches, gcaches)
        @test Array(g.num_interactions) == c.num_interactions
        # binning order on the device is not deterministic
        @test sort.(eachcol(Array(g.interactions))) == sort.(eachcol(c.interactions))
        @test Array(CM.contact_gaps(g, gX, gU)) ≈ CM.contact_gaps(c, X, U)
    end
    @test CM.contact_energy(form, gcaches, gX, gU) ≈ CM.contact_energy(form, caches, X, U)

    R = CM.assemble_contact_vector!(zero_field(), form, caches, X, U)
    gR = CM.assemble_contact_vector!(adapt(ArrayType, zero_field()), form, gcaches, gX, gU)
    @test Array(gR.data) ≈ R.data

    Hv = CM.assemble_contact_matrix_action!(zero_field(), form, caches, X, U, V)
    gHv = CM.assemble_contact_matrix_action!(adapt(ArrayType, zero_field()), form, gcaches, gX, gU, gV)
    @test Array(gHv.data) ≈ Hv.data

    @test CM.contact_stiffness(form, gcaches, gX, gU) ≈ CM.contact_stiffness(form, caches, X, U)

    frictions = [CM.FrictionCache(CM.CoulombFriction(0.3, 1.e-3), c) for c in caches]
    gfrictions = adapt(ArrayType, frictions)
    @test gfrictions[1].points isa ArrayType
    for (f, c, x, u) in ((frictions, caches, X, U), (gfrictions, gcaches, gX, gU))
        CM.update_friction_points!(f, c, x, u)
        CM.update_normal_forces!(f, form, c, x, u)
    end
    U = H1Field(U + 1.e-2 * randn(size(X)))
    gU = adapt(ArrayType, U)
    @test CM.contact_energy(gfrictions, gcaches, gX, gU) ≈ CM.contact_energy(frictions, caches, X, U)
    R = CM.assemble_contact_vector!(zero_field(), frictions, caches, X, U)
    gR = CM.assemble_contact_vector!(adapt(ArrayType, zero_field()), gfrictions, gcaches, gX, gU)
    @test Array(gR.data) ≈ R.data
    Hv = CM.assemble_contact_matrix_action!(zero_field(), frictions, caches, X, U, V)
    gHv = CM.assemble_contact_matrix_action!(adapt(ArrayType, zero_field()), gfrictions, gcaches, gX, gU, gV)
    @test Array(gHv.data) ≈ Hv.data
    @test CM.contact_stiffness(gfrictions, gcaches, gX, gU) ≈ CM.contact_stiffness(frictions, caches, X, U)

    test_gaps_gpu(ArrayType, caches, gcaches, X, U, V)

    # smoothed gaps and the search for the nearest facets, in 2D
    X, c, _ = two_surface_problem(:edge2, :edge2, 0.02; n_a = 5, n_b = 4)
    c = nearest_smoothed_cache(c)
    U, V = H1Field(2.e-2 * randn(size(X))), H1Field(randn(size(X)))
    gc, gX, gU = adapt(ArrayType, c), adapt(ArrayType, X), adapt(ArrayType, U)
    CM.update_interactions!(c, X, U)
    CM.update_interactions!(gc, gX, gU)
    @test Array(gc.interactions) == c.interactions
    test_gaps_gpu(ArrayType, [c], [gc], X, U, V)

    # gaps blended over several facets in 3D. the order of the facets is that
    # of the search, which is done on the host since it varies on the device.
    # two triangles keep the device compile time down
    X, c, _ = two_surface_problem(:tri3, :tri3, 0.02; dim = 3, n_a = 1, n_b = 2)
    c = CM.ContactPairCache(c.side_a, c.side_b; gap_smoothing = 0.1)
    U, V = H1Field(1.e-2 * randn(size(X))), H1Field(randn(size(X)))
    CM.update_interactions!(c, X, U)
    test_gaps_gpu(ArrayType, [c], [adapt(ArrayType, c)], X, U, V)
    @test any(>(0), c.smoothing_facets[2:2:end, :])

    # points that blend different numbers of facets go through different kernels
    num_used = sum(>(0), reshape(c.smoothing_facets, size(c.smoothing_facets, 1) ÷ size(c.contact_points, 1), :), dims = 1)
    @test length(unique(num_used)) > 1

    test_mortar_gpu(ArrayType, :edge2, 2; gap_smoothing = 0.05)
    test_mortar_gpu(ArrayType, :quad4, 3)
end

# averaged gaps, penalty energy and friction agree with those on the host
function test_mortar_gpu(ArrayType, type, dim; kwargs...)
    form = CM.PenaltyContact(1.e2)
    X, c, _ = two_surface_problem(
        type, type, 0.02; dim = dim, n_a = 3, n_b = 2, q_degree = 2, discretization = CM.Mortar(), kwargs...
    )
    f = CM.FrictionCache(CM.CoulombFriction(0.3, 1.e-3), c)
    U, V = H1Field(2.e-3 * randn(size(X))), H1Field(randn(size(X)))
    CM.update_interactions!(c, X, U)
    # candidates from the host since their order varies on the device
    gc, gf = adapt(ArrayType, c), adapt(ArrayType, f)
    gX, gU, gV = adapt(ArrayType, X), adapt(ArrayType, U), adapt(ArrayType, V)
    @test gc.multiplier_areas isa ArrayType
    test_gaps_gpu(ArrayType, [c], [gc], X, U, V)

    for (friction, cache, x, u) in ((f, c, X, U), (gf, gc, gX, gU))
        CM.update_friction_points!(friction, cache, x, u)
        CM.update_normal_forces!(friction, form, cache, x, u)
    end
    @test Array(gf.normal_forces) ≈ f.normal_forces
    U = H1Field(U + 1.e-2 * randn(size(X)))
    gU = adapt(ArrayType, U)
    zero_field() = H1Field(zeros(size(X)))
    for (term, gterm) in ((form, form), (f, gf))
        @test CM.contact_energy(gterm, gc, gX, gU) ≈ CM.contact_energy(term, c, X, U)
        R = CM.assemble_contact_vector!(zero_field(), term, c, X, U)
        gR = CM.assemble_contact_vector!(adapt(ArrayType, zero_field()), gterm, gc, gX, gU)
        @test Array(gR.data) ≈ R.data
        Hv = CM.assemble_contact_matrix_action!(zero_field(), term, c, X, U, V)
        gHv = CM.assemble_contact_matrix_action!(adapt(ArrayType, zero_field()), gterm, gc, gX, gU, gV)
        @test Array(gHv.data) ≈ Hv.data
        @test CM.contact_stiffness(gterm, gc, gX, gU) ≈ CM.contact_stiffness(term, c, X, U)
    end
end

# gap constraints and their derivatives agree with those on the host
function test_gaps_gpu(ArrayType, caches, gcaches, X, U, V)
    zero_field() = H1Field(zeros(size(X)))
    gX, gU, gV = adapt(ArrayType, X), adapt(ArrayType, U), adapt(ArrayType, V)
    for (c, gc) in zip(caches, gcaches)
        dims = CM.gap_dims(c)
        g, gg = zeros(dims), ArrayType(zeros(dims))
        @test Array(CM.signed_gaps!(gg, gc, gX, gU, 1.)) ≈ CM.signed_gaps!(g, c, X, U, 1.)
        @test Array(CM.gap_jvp!(gg, gc, gX, gU, gV)) ≈ CM.gap_jvp!(g, c, X, U, V)
        w = randn(dims)
        gw = ArrayType(w)
        F = CM.gap_vjp!(zero_field(), c, X, U, w)
        gF = CM.gap_vjp!(adapt(ArrayType, zero_field()), gc, gX, gU, gw)
        @test Array(gF.data) ≈ F.data
        F = CM.gap_hvp!(zero_field(), c, X, U, w, V)
        gF = CM.gap_hvp!(adapt(ArrayType, zero_field()), gc, gX, gU, gw, gV)
        @test Array(gF.data) ≈ F.data
        for (coo, gcoo) in (
            (CM.gap_jacobian_coo(c, X, U), CM.gap_jacobian_coo(gc, gX, gU)),
            (CM.gap_hessian_coo(c, X, U, w), CM.gap_hessian_coo(gc, gX, gU, gw))
        )
            @test all(Array(b) ≈ a for (a, b) in zip(coo, gcoo))
        end
    end
end
