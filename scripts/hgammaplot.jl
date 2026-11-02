@inline softplus(x) = log(1 + exp(x))
@inline h(r; r0=7, p=2.0) = (softplus(r - r0) / r0)^p

K = 1:30

set_mytheme!()

gamma = 7
layers =
    AOG.mapping(K => L"n", h.(K; r0=gamma) => L"h_7(n)") *
    AOG.visual(ScatterLines; marker=:vline) +
    AOG.mapping(gamma) * AOG.visual(VLines; linestyle=:dash, color=:grey)
AOG.draw(
    layers;
    figure=(; size=(250, 200)),
    axis=(; xticks=[1, gamma, 10, 20, 30]),
)

CairoMakie.save("plots/hgammaplot.pdf", current_figure())
