module AdaptExt

import Adapt
using ContactMechanics

Adapt.@adapt_structure ContactPairCache

# the caches hold device arrays, so the vector of them stays on the host
function Adapt.adapt_structure(to, caches::Vector{<:Union{ContactPairCache, FrictionCache}})
    return map(c -> Adapt.adapt(to, c), caches)
end

Adapt.@adapt_structure ContactSurface

# the copy has its own contact points, which are not tracked yet
function Adapt.adapt_structure(to, state::ContactMechanics.ProjectionState)
    return ContactMechanics.ProjectionState(Adapt.adapt(to, state.X[1:0]), Adapt.adapt(to, state.U[1:0]))
end

Adapt.@adapt_structure FrictionCache

end # module
