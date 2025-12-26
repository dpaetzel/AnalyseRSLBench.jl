function config_sharedβK2(metric)
    return Dict(
        "mae" => (;
            fname_chain="chains_mae_" *
                        "gitcommit=75a4875d2c5d42e4503d3ecbe124308c860e7301-dirty_" *
                        "nchains=4_" *
                        "nsample=2000_" *
                        "randeffs=none_" *
                        "seed=4012497519168110872.jld2",
            longname="metrics.test.abserr.y_pred_dgp.mean.mean",
            kwargs=(; randeffs=:none, prior=prior_mae),
            modelfun=genmodel,
        ),
        "nrules" => (;
            fname_chain="chains_nrules_" *
                        "gitcommit=020f30379a4151ce0c19a298676500ab3b0b6e9f-dirty_" *
                        "lognormalmean=2_" *
                        "nchains=4_" *
                        "nsample=2000_" *
                        "randeffs=none_" *
                        "seed=5070998078605649144.jld2",
            longname="metrics.nrules_incldefault",
            kwargs=(; randeffs=:none, prior=prior_nrules),
            modelfun=nrules_model,
        ),
        "d0" => (;
            fname_chain="chains_d0_" *
                        "gitcommit=75a4875d2c5d42e4503d3ecbe124308c860e7301-dirty_" *
                        "nchains=4_" *
                        "nsample=2000_" *
                        "randeffs=none_" *
                        "seed=860965128475033195.jld2",
            longname="metrics.dissim",
            kwargs=(; randeffs=:none, prior=prior_d0),
            modelfun=genmodel,
        ),
        "sum_min_dgp2model" => (;
            fname_chain="chains_sum_min_dgp2model_" *
                        "gitcommit=75a4875d2c5d42e4503d3ecbe124308c860e7301-dirty_" *
                        "nchains=4_" *
                        "nsample=2000_" *
                        "randeffs=none_" *
                        "seed=2156050004313247595.jld2",
            longname="metrics.dissim.sum_min_dgp2model",
            kwargs=(; randeffs=:none, prior=prior_sum_min_dgp2model),
            modelfun=genmodel,
        ),
        "sum_min_model2dgp" => (;
            fname_chain="chains_sum_min_model2dgp_" *
                        "gitcommit=75a4875d2c5d42e4503d3ecbe124308c860e7301-dirty_" *
                        "nchains=4_" *
                        "nsample=2000_" *
                        "randeffs=none_" *
                        "seed=7982649321409081343.jld2",
            longname="metrics.dissim.sum_min_model2dgp",
            kwargs=(; randeffs=:none, prior=prior_sum_min_dgp2model),
            modelfun=genmodel,
        ),
    )[metric]
end

function config_peralgβK2_altprior(metric)
    # gitcommit = "b6c3eb4c585a59fa1efddc5ff5e02395380a3b0e"
    return error("not yet implemented")
end

function config_peralgβK2(metric)
    # Old incomplete filenames.
    # gitcommit = "2d00292c7c4505b27af7392032fe2397513699c2-dirty"
    # fname_chain="chains_mae_" *
    #             "gitcommit=$(gitcommit)_" *
    #             "nchains=4_" *
    #             "nsample=2000_" *
    #             "randeffs=none_" *
    #             "seed=4012497519168110872.jld2",
    # Proper filenames.
    gitcommit = "b6c3eb4c585a59fa1efddc5ff5e02395380a3b0e-dirty"
    return Dict(
        "mae" => (;
            fname_chain="chains_" *
                        "mae_" *
                        "altprior=false_" *
                        "ensureminimum=0.0_" *
                        "gitcommit=$(gitcommit)_" *
                        "nchains=4_" *
                        "nsample=2000_" *
                        "prior.μ-α=-1.0_" *
                        "prior.μ-ν=4.0_" *
                        "prior.σ-α=1.5_" *
                        "prior.σ-ν=1.0_" *
                        "randeffs=none_" *
                        "seed=4012497519168110872_" *
                        "seedtrain=100.jld2",
            longname="metrics.test.abserr.y_pred_dgp.mean.mean",
            kwargs=(; randeffs=:none, prior=prior_mae),
            modelfun=genmodel,
        ),
        "nrules" => (;
            fname_chain="chains_" *
                        "nrules_" *
                        "altprior=false_" *
                        "ensureminimum=0.0_" *
                        "gitcommit=$(gitcommit)_" *
                        "nchains=4_" *
                        "nsample=2000_" *
                        "prior.μ-r=2_" *
                        "prior.μ-α=3.0_" *
                        "prior.σ-r=1.0_" *
                        "prior.σ-α=1.5_" *
                        "randeffs=none_" *
                        "seed=5070998078605649144_" *
                        "seedtrain=100.jld2",
            longname="metrics.nrules_incldefault",
            kwargs=(; randeffs=:none, prior=prior_nrules),
            modelfun=nrules_model,
        ),
        "d0" => (;
            fname_chain="chains_" *
                        "d0_" *
                        "altprior=false_" *
                        "ensureminimum=1e-6_" *
                        "gitcommit=$(gitcommit)_" *
                        "nchains=4_" *
                        "nsample=2000_" *
                        "prior.μ-α=1_" *
                        "prior.μ-ν=3_" *
                        "prior.σ-α=1.5_" *
                        "prior.σ-ν=1_" *
                        "randeffs=none_" *
                        "seed=860965128475033195_" *
                        "seedtrain=100.jld2",
            longname="metrics.dissim",
            kwargs=(; randeffs=:none, prior=prior_d0),
            modelfun=genmodel,
        ),
    )[metric]
end

config = config_peralgβK2
