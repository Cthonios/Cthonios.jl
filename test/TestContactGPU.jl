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
end
