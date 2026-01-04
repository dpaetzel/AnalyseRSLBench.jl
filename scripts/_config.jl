function _config(metric)
    return Dict(
        "mae" => (;
            longname="metrics.test.abserr.y_pred_dgp.mean.mean",
            modelfun=genmodel,
        ),
        "nrules" =>
            (; longname="metrics.nrules_incldefault", modelfun=nrules_model),
        "d0" => (; longname="metrics.dissim", modelfun=genmodel),
    )[metric]
end
