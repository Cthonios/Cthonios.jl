julia \
    --project=@. \
    scripts/CthoniosBuild.jl \
    --build-sysimage
julia --project=apps/analyze make.jl
