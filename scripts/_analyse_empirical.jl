using Printf

function _stat(xs)
    @show std(xs) mean(xs)

    σ = round(std(xs); sigdigits=2)
    digits = std(xs) == 0 ? 0 : max(0, 2 - 1 - floor(Int, log10(abs(σ))))
    μ = round(mean(xs); digits=digits)

    fmt = Printf.Format("%.$(digits)f +- %.$(digits)f")
    out = Printf.format(fmt, μ, σ)

    @show out
    return out
end

function _analyse_empirical(; df=loadfinals())
    set_mytheme!()

    tab = LaTeXTable(
        @chain df begin
            @rtransform $"Algorithm" = LaTeXString(
                $"params.algorithm" .* " " .* $"params.variant" .* raw"$$",
            )
            @by "Algorithm" begin
                $"\\text{MAE}^{(\\text{O})}" =
                    _stat($"metrics.test.abserr.y_pred_dgp.mean.mean")
                $"K^{(\\text{obs})}" =
                    _stat($"metrics.nrules_incldefault")
                $"d^{(\\text{O})}" = _stat($"metrics.dissim")
            end
            sort
        end
    )

    safesave(plotsdir("emp.tex"), tab)

    return nothing
end
