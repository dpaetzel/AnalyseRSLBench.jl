# Copyright (C) 2025 David Pätzel <david.paetzel@posteo.de>
# SPDX-License-Identifier: GPL-3.0-only
using Comonicon

include("_sample_finals.jl")

@cast function mae(
    seedtrain::String;
    nsample::Int=1000,
    nchains::Int=4,
    obsmodel::String="gamma",
    randeffs::String="full",
)
    _sample_mae(
        seedtrain,
        nsample,
        nchains,
        Symbol(obsmodel),
        Symbol(randeffs),
    )

    return nothing
end

@cast function nrules(
    seedtrain::String;
    nsample::Int=1000,
    nchains::Int=4,
    randeffs::String="none",
    lognormalmean::Int=2,
)
    _sample_nrules(
        seedtrain,
        nsample,
        nchains;
        randeffs=Symbol(randeffs),
        lognormalmean,
    )

    return nothing
end

Comonicon.@main
