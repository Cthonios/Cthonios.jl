module AdaptExt

import Adapt
using ContactMechanics

Adapt.@adapt_structure ContactPairCache

# the caches hold device arrays, so the vector of them stays on the host
function Adapt.adapt_structure(to, caches::Vector{<:Union{ContactPairCache, FrictionCache}})
    return map(c -> Adapt.adapt(to, c), caches)
end

Adapt.@adapt_structure ContactSurface

Adapt.@adapt_structure FrictionCache

end # module
