# Pine wilt disease and felling
Simon Frost

- [Overview](#overview)
- [The model](#the-model)
- [A stand-in forest](#a-stand-in-forest)
- [Felling rate](#felling-rate)
- [Neighbourhood size](#neighbourhood-size)
- [Deviations from the source](#deviations-from-the-source)

## Overview

Pine wilt disease is caused by the pine wood nematode, carried from tree
to tree by *Monochamus* beetles. It has killed pine forests across East
Asia since it arrived from North America. Huang et al.
([2012](#ref-Huang2012)) built PWD-CASim, a cellular automaton on a 10 m
raster of a forest in Zhejiang. They used it to ask how far the disease
reaches in a year and how much felling of symptomatic trees it takes to
contain it. This model is an **adaptation**. The source’s forest map is
not published, so a neutral landscape stands in for it. The source also
gives no rule for the death of unfelled trees.

``` julia
ENV["GKSwstype"] = "100"
using EcologicalCellularAutomata
using CellularAutomataCore
using Plots
using Random
using Statistics
```

## The model

Each cell is a 10 m pixel: non-forest, other forest, a healthy pine, an
infected pine (latent or symptomatic), or a dead pine. Each year a
healthy pine is infected with probability `Σₙ wₙ Cₙ / (8n)`, where `Cₙ`
counts the infected pines in the square ring at distance `n` and `wₙ`
are ring weights, capped at 1. Symptomatic pines are felled with
probability `α` a year and otherwise die after four years. The source’s
experiments infect pines directly, without a latent period.

``` julia
model = build(:pine_wilt_casim)
```

    CAModel pine_wilt_casim
      Huang et al. (2012) PWD-CASim, Moore 1, incubation false
      states:
        cover::Int8 = 2 ∈ 0:5  # 0 non-forest, 1 other forest, 2 healthy, 3 latent, 4 symptomatic, 5 dead pine
        years::Int8 = 0  # years latent or symptomatic
      parameters:
        α = 0.6  # felling rate of symptomatic pines per year
        p_latent = 0.8  # share of new infections that are latent (incubation)
        p_stay = 0.1  # probability a latent pine stays latent a year
        max_latent = 2  # longest latent period (years)
        max_symptomatic = 4  # years from symptoms to natural death
      rule: LocalRule(<anonymous function>, Offsets((-1, -1), (0, -1), (1, -1), (-1, 0), (1, 0), (-1, 1), (0, 1), (1, 1)))

The ring weights of the source’s Moore 1 to 5 neighbourhoods:

``` julia
[(moore=k, weights=pine_wilt_weights(k)) for k in 1:5]
```

    5-element Vector{@NamedTuple{moore::Int64, weights::Vector{Float64}}}:
     (moore = 1, weights = [1.0])
     (moore = 2, weights = [1.0, 0.8])
     (moore = 3, weights = [1.0, 0.8, 0.6])
     (moore = 4, weights = [1.0, 0.8, 0.6, 0.4])
     (moore = 5, weights = [1.0, 0.8, 0.5, 0.3, 0.1])

## A stand-in forest

The source used a forest map of Sizhoutou town, resampled to 10 m and
classified into pine, other forest and non-forest; it is not published.
A neutral landscape of 300 × 300 cells, 60% pine, stands in, with 1400
symptomatic and 200 latent pines placed at random:

``` julia
prob = problem(:pine_wilt_casim; seed=1)
sol = solve(prob; saveat=2)
pw_colours = cgrad(["#E0E0E0", "#56B4E9", "#0072B2", "#E69F00", "#D55E00", "#000000"],
                   6; categorical=true)
pw_labels = ["non-forest", "other forest", "healthy pine", "latent pine", "symptomatic", "dead pine"]
forestmap(u, title; colorbar=false) = heatmap(u.cover[1:100, 1:100]'; aspect_ratio=:equal,
                                              framestyle=:none, colorbar,
                                              colorbar_ticks=(0:5, pw_labels), title,
                                              clims=(-0.5, 5.5), c=pw_colours)
plot([forestmap(u, "year $t"; colorbar=t == sol.t[6])
      for (t, u) in zip(sol.t[[1, 2, 4, 6]], sol.u[[1, 2, 4, 6]])]...;
     layout=grid(1, 4; widths=[0.21, 0.21, 0.21, 0.37]), size=(1060, 270))
```

```@raw html
<div id="fig-pine-wilt-forest">
```

![Four side-by-side 100 by 100 forest maps with a labelled six-category colour bar distinguishing non-forest, other forest, healthy pine, latent pine, symptomatic pine, and dead pine over ten years.](10_pine_wilt_casim_files/figure-commonmark/fig-pine-wilt-forest-output-1.svg)

Figure 1: Spread of pine wilt across a 100 × 100 cell corner of the
forest at years 0, 2, 6, and 10 using a colour-blind-safe six-class key.

```@raw html
</div>
```

A corner of 100 × 100 cells (1 km square). Grey is non-forest, sky blue
other forest, deep blue healthy pine, amber latent pine, vermillion
symptomatic pine and black dead pine. Felled pines become other forest.

## Felling rate

The source’s Figure 4 varies the felling rate from 0 to 90% with the
Moore 1 neighbourhood. Five runs each here:

``` julia
rates = 0.0:0.1:0.9
curves = Dict(α => mean([pine_wilt_infected.(solve(problem(:pine_wilt_casim; seed=s,
                                                           pmap=(; α))).u)
                         for s in 1:5]) for α in rates)
oi_cols = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7"]
oi_ls = (:solid, :dash)
oi_mk = (:circle, :square, :diamond, :utriangle, :star5)
p = plot(; xlabel="year", ylabel="infected pines", legend=:outerright, size=(880, 400),
         yscale=:log10, ylims=(10, 3e4), left_margin=5Plots.mm, bottom_margin=5Plots.mm)
for (idx, α) in enumerate(rates)
    plot!(p, 0:10, curves[α]; lw=2, color=oi_cols[mod1(idx, 5)],
          ls=oi_ls[idx <= 5 ? 1 : 2], marker=oi_mk[mod1(idx, 5)], ms=3.5,
          label="α = $(round(Int, 100α))%")
end
p
```

```@raw html
<div id="fig-pine-wilt-felling">
```

![Ten-curve log-scale line plot over 10 years distinguished by Okabe-Ito colours, line styles, and markers, showing infected pine counts declining monotonically as the felling rate rises from 0% to 90%.](10_pine_wilt_casim_files/figure-commonmark/fig-pine-wilt-felling-output-1.svg)

Figure 2: Mean infected pines over 10 years (log scale, 5 runs each)
across felling rates α from 0% to 90% under the Moore 1 neighbourhood.

```@raw html
</div>
```

The source describes three regimes. Below 40% felling, infection grows
quickly. Between 50% and 70% it rises for a few years and then falls. At
80% and 90% it declines from the start. Here:

``` julia
[(felling=round(Int, 100α), peak=round(Int, maximum(curves[α])),
  peak_year=argmax(curves[α]) - 1, year_10=round(Int, curves[α][end])) for α in rates]
```

    10-element Vector{@NamedTuple{felling::Int64, peak::Int64, peak_year::Int64, year_10::Int64}}:
     (felling = 0, peak = 15943, peak_year = 8, year_10 = 14558)
     (felling = 10, peak = 11575, peak_year = 7, year_10 = 10621)
     (felling = 20, peak = 8267, peak_year = 7, year_10 = 7345)
     (felling = 30, peak = 5780, peak_year = 6, year_10 = 4842)
     (felling = 40, peak = 4103, peak_year = 4, year_10 = 2890)
     (felling = 50, peak = 3083, peak_year = 4, year_10 = 1619)
     (felling = 60, peak = 2437, peak_year = 3, year_10 = 829)
     (felling = 70, peak = 2018, peak_year = 2, year_10 = 384)
     (felling = 80, peak = 1842, peak_year = 1, year_10 = 159)
     (felling = 90, peak = 1707, peak_year = 1, year_10 = 61)

The regimes come out as in the source, with one difference. At 80% and
90% infection still rises for the first year before it falls, where the
source’s runs fall from the start. The magnitudes differ more: without
felling, the source’s infection peaks near 51 000 pines and this one
near 16 000. The source’s forest is larger and its pines more
continuous. The unfelled curve falls after year 8 only because infected
pines die after four years, which the source does not state.

## Neighbourhood size

The source’s Figure 3 compares the Moore 1 to 5 neighbourhoods at 60%
felling. It found little difference between Moore 1 and 3 and a jump at
Moore 4 (radius 40 m, a 9 × 9 window), which it read as the range of the
disease:

``` julia
moore = Dict(k => mean([pine_wilt_infected.(solve(problem(:pine_wilt_casim; seed=s,
                                                         moore=k)).u)
                        for s in 1:5]) for k in 1:5)
p = plot(; xlabel="year", ylabel="infected pines", size=(680, 360), legend=:topleft)
for (k, col, ls, mk) in zip(1:5, ("#0072B2", "#56B4E9", "#009E73", "#E69F00", "#D55E00"),
                            (:solid, :dash, :dashdot, :dot, :solid),
                            (:circle, :square, :diamond, :utriangle, :star5))
    plot!(p, 0:10, moore[k]; lw=2, color=col, ls=ls, marker=mk, ms=4, label="Moore $k")
end
p
```

```@raw html
<div id="fig-pine-wilt-moore">
```

![Five-curve line plot using Okabe-Ito colours, distinct line styles, and markers comparing infected pines under Moore radii 1 through 5.](10_pine_wilt_casim_files/figure-commonmark/fig-pine-wilt-moore-output-1.svg)

Figure 3: Mean infected pines over 10 years (5 runs each) across Moore
neighbourhood radii 1 to 5.

```@raw html
</div>
```

``` julia
[(moore=k, peak=round(Int, maximum(moore[k]))) for k in 1:5]
```

    5-element Vector{@NamedTuple{moore::Int64, peak::Int64}}:
     (moore = 1, peak = 2437)
     (moore = 2, peak = 9706)
     (moore = 3, peak = 16413)
     (moore = 4, peak = 20049)
     (moore = 5, peak = 19641)

Here the peak rises steadily from Moore 1 to Moore 4, and Moore 5 is
like Moore 4. There is no jump at Moore 4. Wider neighbourhoods add more
rings, whose weights sum to more than one, so the infection probability
saturates sooner wherever pines are infected around a tree. How far that
matters depends on how the pines are arranged, and the source’s map,
which may hold the explanation, is not available.

## Deviations from the source

``` julia
foreach(d -> println("- ", d), model_info(:pine_wilt_casim).deviations)
```

    - The source's forest map of Sizhoutou town is not published; a neutral landscape of 300 x 300 cells (60% pine) stands in, and any land cover matrix can be given.
    - The source gives no rule for natural death, although its unfelled runs decline; a symptomatic pine not felled dies after four years and becomes a non-infectious dead pine (a sixth state).
    - The 'no incubation' option used in all the source's experiments is not defined; with incubation = false new infections are symptomatic at once.
    - An infection probability above 1 (possible for Moore 2 and larger) is capped at 1.
    - Density-priority felling is not implemented: its threshold is not defined in the source and no experiment used it.
    - The source ran single runs; replicate runs and their spread are shown here.

## References

```@raw html
<div id="refs" class="references csl-bib-body hanging-indent" style="margin-top: 0.75em;">
```

```@raw html
<div id="ref-Huang2012" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Huang, Mingxiang, Chaohui Yu, Dali Zhou, and Fang Bei. 2012. “A Cellular Automata Model of Pine Wilt Disease Spread and Its Simulation Tool for Application.” *Proceedings of the 2012 National Conference on Information Technology and Computer Science*, Advances in intelligent systems research, 974–78. <https://doi.org/10.2991/citcs.2012.248>.

```@raw html
</div>
```

```@raw html
</div>
```
