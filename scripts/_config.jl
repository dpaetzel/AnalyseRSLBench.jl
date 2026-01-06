function _config(metric)
    return Dict(
        "mae" => (;
            longname="metrics.test.abserr.y_pred_dgp.mean.mean",
            modelfun=genmodel,
            location=:μ_safe,
            scale=:ν_safe,
            transform_location=identity,
        ),
        "nrules" => (;
            longname="metrics.nrules_incldefault",
            modelfun=nrules_model,
            location=:log_μ,
            scale=:σ,
            transform_location=exp,
        ),
        "d0" => (;
            longname="metrics.dissim",
            modelfun=genmodel,
            location=:μ_safe,
            scale=:ν_safe,
            transform_location=identity,
        ),
    )[metric]
end
