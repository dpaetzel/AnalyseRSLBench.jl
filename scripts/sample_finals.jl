# Copyright (C) 2025 David Pätzel <david.paetzel@posteo.de>
# SPDX-License-Identifier: GPL-3.0-only
using Comonicon

include("_sample_finals.jl")

@cast function mae(
    seedtrain::String;
    nsample::Int=2000,
    nchains::Int=4,
    randeffs::String="none",
    altprior::Bool=false,
)
    _sample_mae(
        seedtrain,
        nsample,
        nchains;
        randeffs=Symbol(randeffs),
        altprior,
    )

    return nothing
end

@cast function nrules(
    seedtrain::String;
    nsample::Int=2000,
    nchains::Int=4,
    randeffs::String="none",
    lognormalmean::Float64=2.0,
    altprior::Bool=false,
)
    _sample_nrules(
        seedtrain,
        nsample,
        nchains;
        randeffs=Symbol(randeffs),
        lognormalmean,
        altprior,
    )

    return nothing
end

@cast function d0(
    seedtrain::String;
    nsample::Int=2000,
    nchains::Int=4,
    randeffs::String="none",
    altprior::Bool=false,
)
    _sample_d0(
        seedtrain,
        nsample,
        nchains;
        randeffs=Symbol(randeffs),
        altprior,
    )

    return nothing
end

@cast function sum_min_model2dgp(
    seedtrain::String;
    nsample::Int=2000,
    nchains::Int=4,
    randeffs::String="none",
    altprior::Bool=false,
)
    _sample_sum_min_model2dgp(
        seedtrain,
        nsample,
        nchains;
        randeffs=Symbol(randeffs),
        altprior,
    )

    return nothing
end

@cast function sum_min_dgp2model(
    seedtrain::String;
    nsample::Int=2000,
    nchains::Int=4,
    randeffs::String="none",
    altprior::Bool=false,
)
    _sample_sum_min_dgp2model(
        seedtrain,
        nsample,
        nchains;
        randeffs=Symbol(randeffs),
        altprior,
    )

    return nothing
end

Comonicon.@main
