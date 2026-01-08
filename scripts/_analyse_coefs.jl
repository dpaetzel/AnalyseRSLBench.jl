"""
Ugly, but works: If you pass a `Symbol` (`:nrules`, `:d0`, or `:mae`), the
default sample file is used, as configured in `_config`.
"""
function analyse_coefs(metric::Symbol; df=loadfinals())
    return analyse_coefs(_config(String(metric)).fpath; df)
end

function analyse_coefs(fpath; df=loadfinals())
    set_mytheme!()

    # Obtained by a single call of
    # ```
    # while (seed = rand(Int)) < 0; end; println(seed)
    # ```
    # on 2025-12-25 18:35.
    rng = Random.Xoshiro(7758215693143114149)

    fname = basename(fpath)
    dirname_out = splitext(fname)[1]

    cfg = _parse_chain_fname(fname)
    metric = cfg.metric

    kwargs = cfg
    kwargs = @delete kwargs.gitcommit
    kwargs = @delete kwargs.dirty
    kwargs = @delete kwargs.nchains
    kwargs = @delete kwargs.nsample
    kwargs = @delete kwargs.seed
    kwargs = @delete kwargs.seedtrain
    kwargs = @delete kwargs.metric
    kwargs = @delete kwargs.ensureminimum
    kwargs = @delete kwargs.altprior
    if hasproperty(kwargs, :randeffs)
        kwargs = @delete kwargs.randeffs
    end

    @info "Loading chain from path $fpath …"
    chn = load_object(fpath)
    @info "Loaded chain."

    # Prepare a map from `idx_algvar` to `algvar` (the parameter numbering uses
    # `idx_algvar`).
    algvarmap = @chain unique(df, "params.idx_algvar") begin
        @rselect @astable begin
            $"params.idx_algvar" = $"params.idx_algvar"
            $"algvar" = ($"params.algorithm", $"params.variant")
            $"out" = $"params.idx_algvar" => $"algvar"
        end
        Dict((_.out)...)
    end

    # Preps for plotting are easier using DFs.
    dfchn = DataFrame(chn)

    dfchnstats = summarize_cols(
        dfchn,
        [
            "q025" => v -> quantile(v, 0.025),
            "q25" => v -> quantile(v, 0.25),
            "med" => v -> median(v),
            "q75" => v -> quantile(v, 0.75),
            "q975" => v -> quantile(v, 0.975),
        ],
    )

    quantile95_ranges =
        AOG.mapping("Algorithm", "q025", "q975") *
        AOG.visual(Rangebars; direction=:x)
    quantile50_ranges =
        AOG.mapping("Algorithm", "q25", "q75") *
        AOG.visual(Rangebars; direction=:x, linewidth=3)
    # Do not plot 50% ranges for nrules because of calibration issues for narrow
    # intervals.
    quantile_ranges = if metric != "nrules"
        quantile95_ranges + quantile50_ranges
    else
        quantile95_ranges
    end

    # [1] = Parameter group name (e.g. β_K).
    # [2] = Algorithm index (e.g. 1).
    rx = Regex("^([^[]+)\\[(\\d+)\\]\$")
    dfchnstats = @chain dfchnstats begin
        # Only keep parameter columns, throw away the bookkeeping stuff.
        @rsubset occursin(rx, $"column")
        # Map β_DX[1] to β_DX.
        @rtransform $"param" = match(rx, $"column")[1]
        # Map β_DX[1] to "XCSF N100" etc.
        @rtransform $"idx_algvar" = parse(Int, match(rx, $"column")[2])
        @rtransform $"Algorithm" =
            LaTeXString(join(algvarmap[$"idx_algvar"], " ") * raw"$$")

        # Family for coloring.
        @rtransform $"alg" = algvarmap[$"idx_algvar"][1]
    end

    layers =
        AOG.data(@chain dfchnstats begin
            @rsubset $"param" ∈ ["β_DX", "β_K", "β_rcm", "β_K2"]
            @rtransform $"param" = LaTeXString(pretty($"param"))
            @orderby $"param"
        end) *
        AOG.mapping(;
            # Ugly af but works with LaTeXString, while => AOG.presorted does not.
            layout="param" => AOG.sorter([
                LaTeXString(pretty("β_DX")),
                LaTeXString(pretty("β_rcm")),
                LaTeXString(pretty("β_K")),
                LaTeXString(pretty("β_K2")),
            ]),
        ) *
        AOG.mapping(; color="alg") *
        (
            quantile_ranges +
            # Does not work, sadly (weird b/c for layout it seems to work).
            # sortalgs = sort(unique(dfchnstats.Algorithm))
            # AOG.mapping("med", "Algorithm" => AOG.sorter(sortalgs)) *
            AOG.mapping("med", "Algorithm") *
            AOG.visual(Scatter; markersize=10, marker=:vline)
        ) + AOG.mapping(0) * AOG.visual(VLines; linestyle=:dash)
    fig = AOG.draw(
        layers;
        facet=(; linkxaxes=:none),
        legend=(; show=false),
        axis=(; height=200, width=200),
    )
    resize_to_layout!(fig)
    display(fig)
    println()
    fpath = plotsdir(
        "analyse_finals",
        "analyse_coefs",
        dirname_out,
        savename("RangebarsCoefPosteriors", (;), "pdf"),
    )
    safesave(fpath, fig)
    println("Wrote $metric coef posterior rangebars to $fpath .")

    return nothing
end
