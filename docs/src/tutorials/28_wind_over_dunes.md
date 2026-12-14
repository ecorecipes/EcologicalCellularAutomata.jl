# Wind over dunes
Simon Frost

- [Overview](#overview)
- [The wind over a breached
  foredune](#the-wind-over-a-breached-foredune)
- [How the slab model uses it](#how-the-slab-model-uses-it)
- [Fifty years on the source’s
  beaches](#fifty-years-on-the-sources-beaches)
- [The breach still fills](#the-breach-still-fills)
- [Summary](#summary)

## Overview

In the coastal dune model of Teixeira et al. ([2023](#ref-Teixeira2023))
(vignette 20) the wind is the same everywhere: it blows straight onshore
and picks sand up equally on a crest and at the foot of a slope. Only
the shadow behind high ground, where no sand is picked up and every slab
lands, feels the topography. Real wind speeds up over a dune and slows
at its foot, and turns where it crosses a ridge at an angle. Vignette 27
found that a breach through the foredune fills from its flanks rather
than growing into a blowout, and noted that the wind is not steered.

This vignette adds the steering, beyond the source, and asks what it
changes. The shear stress of the wind over low hills has a classical
linear theory (Jackson and Hunt, refined by Weng and colleagues); Kroy
et al. ([2002](#ref-Kroy2002)) put its component along the wind into the
form used by dune models, and Schwämmle and Herrmann
([2005](#ref-Schwammle2005)) add the component across it. With `ĥ` the
Fourier transform of the height of the surface and `kx`, `ky` the wave
numbers along and across the wind, the shear stress relative to that
over a flat bed is

    along  = 1 + F⁻¹{A kx (kx + i B |kx|) / |k| ĥ}
    across =     F⁻¹{A kx ky / |k| ĥ}

`A` sets the strength of the response (Kroy et al.
([2002](#ref-Kroy2002)) use 4) and `B` (0.25) moves the strongest wind a
little upwind of a crest. `dune_wind` computes both over the height
above the sea’s reference surface. In the lee it uses the envelope of
the surface and the shadow lines, as Kroy et al. ([2002](#ref-Kroy2002))
do, since the theory does not describe separated flow.

``` julia
ENV["GKSwstype"] = "100"
using EcologicalCellularAutomata
using CellularAutomataCore
using Plots
using Random
using Statistics
```

## The wind over a breached foredune

The blowout scenario of vignette 27 breaches the foredune of the narrow
beach in the middle fifth of the rows, down to 5 m. With `speedup = 4`:

``` julia
prob = problem(:dune_formation; scenario=:blowout, alongshore=50, years=1, seed=1)
p = merge(prob.p, (; speedup=4.0))
wind = dune_wind(prob.u0, p)
cols = 120:280
plot(heatmap(cols, 1:50, prob.u0.topo[:, cols] .* p.h; c=:terrain, clims=(-1, 20),
             title="elevation (m)", ylabel="alongshore (m)"),
     heatmap(cols, 1:50, wind.along[:, cols]; c=:viridis, title="shear along the wind"),
     heatmap(cols, 1:50, wind.across[:, cols]; c=:balance, clims=(-1.5, 1.5),
             title="shear across the wind", xlabel="cross-shore (m)",
             ylabel="alongshore (m)"),
     plot(cols, [wind.along[5, cols] wind.along[25, cols]]; lw=2,
          label=["intact dune" "breach"], ylabel="shear along the wind",
          xlabel="cross-shore (m)", title="two rows"); layout=(2, 2), size=(850, 600),
     titlefontsize=10, left_margin=4Plots.mm, bottom_margin=3Plots.mm)
```

```@raw html
<div id="fig-wind-blowout-field">
```

![Two-by-two composite figure showing topographic elevation, accelerating viridis along-wind shear over crests and through the breach, diverging red-blue lateral deflection around the breach flanks, and two 1D shear transect curves.](28_wind_over_dunes_files/figure-commonmark/fig-wind-blowout-field-output-1.svg)

Figure 1: Wind flow over a breached foredune (speedup = 4): initial
elevation (top left), along-wind shear stress (top right), across-wind
deflected shear (bottom left), and cross-shore shear profiles along an
intact dune versus the breach (bottom right).

```@raw html
</div>
```

The wind’s shear more than doubles up the seaward face of the dune, is
strongest just before the crest, and drops to a fraction of its free
value at the foot of the dune, where the rising ground slows it. Across
the wind it turns towards the breach upwind of the crest and away from
it in the lee: it is funnelled through the gap. But the shear is lower
in the breach than on the intact crest on either side. In linear theory
a gap is a dent in the ridge, and the wind over a dent speeds up less
than over the ridge.

## How the slab model uses it

With `speedup > 0`, `dune_step!` computes the wind from the state at the
start of each iteration. A bare dry cell gives up a slab with
probability `(1 - ρ) pe0 × along` (at most 1), so sand leaves fast-wind
cells more often. At each cell it crosses, a flying slab moves one row
alongshore, to the side `across` points to, with probability
`|across| / along` (at most 1). The default, `speedup = 0`, is the
source’s wind.

## Fifty years on the source’s beaches

One run of 50 years on each of the source’s narrow and wide beaches,
with hops of 5 cells on 20 rows, with and without steering; then the
breach of vignette 27 (10 m wide, 50 rows) and a wider breach left bare
of plants (20 m wide, 100 rows, 30 years).

``` julia
function wind_run(scenario, speedup; rows=20, years=50, seed=1, bare=false)
    prob = problem(:dune_formation; scenario, alongshore=rows, years, seed,
                   pmap=(; speedup))
    p, u, h = prob.p, deepcopy(prob.u0), prob.p.h
    if bare
        gap = (rows * 2 ÷ 5 + 1):(rows * 3 ÷ 5)
        u.pioneer[gap, :] .= 0
        u.stabilizer[gap, :] .= 0
    end
    snaps = [u.topo .* h]
    for t in 1:(50years)
        dune_step!(u, p, t, Random.Xoshiro(hash((prob.seed, t, :dune))))
        t % 250 == 0 && push!(snaps, u.topo .* h)
    end
    return (; snaps, first=dune_measures((; topo=prob.u0.topo); h),
            last=dune_measures(u; h))
end
cases = [(:narrow, 0.0, 20, 50, false), (:narrow, 4.0, 20, 50, false),
         (:wide, 0.0, 20, 50, false), (:wide, 4.0, 20, 50, false),
         (:blowout, 0.0, 50, 50, false), (:blowout, 4.0, 50, 50, false),
         (:blowout, 0.0, 100, 30, true), (:blowout, 4.0, 100, 30, true)]
runs = Dict(zip(cases,
                fetch.([Threads.@spawn wind_run(c[1], c[2]; rows=c[3], years=c[4], bare=c[5])
                        for c in cases])))
nothing
```

``` julia
[(beach=c[1], speedup=c[2], width=round(Int, runs[c].last.width),
  volume_gain=round(Int, runs[c].last.volume - runs[c].first.volume))
 for c in cases[1:4]]
```

    4-element Vector{@NamedTuple{beach::Symbol, speedup::Float64, width::Int64, volume_gain::Int64}}:
     (beach = :narrow, speedup = 0.0, width = 159, volume_gain = 597)
     (beach = :narrow, speedup = 4.0, width = 141, volume_gain = 409)
     (beach = :wide, speedup = 0.0, width = 256, volume_gain = 1063)
     (beach = :wide, speedup = 4.0, width = 217, volume_gain = 855)

Steering narrows the dune on both beaches and cuts its gain in volume,
most on the narrow beach. The source’s medians are 150 m and +461 m³/m
on the narrow beach, 230 m and +1084 m³/m on the wide one (vignette 20).
A straight wind leaves both too wide (159 and 242 m). Steering takes
both a little past the source’s widths (139 and 218 m), and the gains
fall below the source’s (427 and 860 m³/m). The source’s wind is not
steered, so this is another way to narrow the dune, not the source’s.

``` julia
plot([begin
          plot(vec(mean(runs[(s, 0.0, 20, 50, false)].snaps[1]; dims=1)); color=:black,
               lw=1.5, label="start", title="$s beach", titlefontsize=10,
               xlabel="cross-shore (m)", ylabel="elevation (m)", legend=:topleft,
               xlims=s === :wide ? (400, 680) : (60, 280), ylims=(-1, 22))
          plot!(vec(mean(runs[(s, 0.0, 20, 50, false)].snaps[end]; dims=1)); color=1,
                lw=2, label="50 years, straight wind")
          plot!(vec(mean(runs[(s, 4.0, 20, 50, false)].snaps[end]; dims=1)); color=2,
                lw=2, label="50 years, steered wind")
      end
      for s in (:narrow, :wide)]...; layout=(1, 2), size=(850, 330),
     left_margin=4Plots.mm, bottom_margin=4Plots.mm)
```

```@raw html
<div id="fig-wind-steered-profiles">
```

![Two side-by-side profile plots showing steeper, slightly narrower foredunes forming after 50 years under steered wind compared with straight wind on both narrow and wide beaches.](28_wind_over_dunes_files/figure-commonmark/fig-wind-steered-profiles-output-1.svg)

Figure 2: Fifty-year mean cross-shore dune profiles on the narrow (left)
and wide (right) beaches comparing the initial surface (black) against
straight wind and steered wind.

```@raw html
</div>
```

Why narrower: the steered wind is fastest on the seaward faces, so it
strips sand from young, thinly vegetated dune fronts and passes it
landward. New dunes on the beach stay lower, and the dune toe (the first
cell above 3 m) moves seaward more slowly.

## The breach still fills

The crest of the breach (its lowest row) every five years:

``` julia
crest(z, rows) = minimum(vec(maximum(z[rows, 150:end]; dims=2)))
gap10, gap20 = 21:30, 41:60
[(case=c[5] ? "bare breach, 20 m" : "breach, 10 m", speedup=c[2],
  crest_m=[round(crest(z, c[5] ? gap20 : gap10); digits=1) for z in runs[c].snaps])
 for c in cases[5:8]]
```

    4-element Vector{@NamedTuple{case::String, speedup::Float64, crest_m::Vector{Float64}}}:
     (case = "breach, 10 m", speedup = 0.0, crest_m = [5.0, 10.1, 12.0, 13.4, 14.7, 15.9, 16.8, 17.4, 17.6, 16.8, 17.5])
     (case = "breach, 10 m", speedup = 4.0, crest_m = [5.0, 10.0, 12.6, 14.7, 14.8, 14.8, 17.5, 17.7, 16.0, 16.2, 15.2])
     (case = "bare breach, 20 m", speedup = 0.0, crest_m = [5.0, 5.4, 8.2, 11.9, 13.1, 13.2, 12.4])
     (case = "bare breach, 20 m", speedup = 4.0, crest_m = [5.0, 7.5, 8.7, 11.4, 11.6, 11.6, 12.9])

``` julia
plot([heatmap(140:280, 1:100, runs[(:blowout, a, 100, 30, true)].snaps[k][:, 140:280];
              c=:terrain, clims=(-1, 20), title="bare breach, A = $a, year $(5(k - 1))",
              titlefontsize=10, xlabel="cross-shore (m)", ylabel="alongshore (m)")
      for a in (0.0, 4.0) for k in (1, 3)]...; layout=(2, 2), size=(850, 600),
     left_margin=4Plots.mm, bottom_margin=3Plots.mm)
```

```@raw html
<div id="fig-wind-bare-breach">
```

![Two-by-two grid of terrain elevation heatmaps with colour bars showing enhanced sand scouring and flank evolution around the breach under steered wind (A = 4) relative to straight wind (A = 0).](28_wind_over_dunes_files/figure-commonmark/fig-wind-bare-breach-output-1.svg)

Figure 3: Plan-view elevation around a bare foredune breach at years 0
and 10 comparing straight wind (A = 0, top row) and steered wind (A = 4,
bottom row).

```@raw html
</div>
```

Steering does not open the breach. For the first ten years it fills
about as fast as in a straight wind, faster at first where its floor is
bare; later the steered crest falls behind and ends 1 to 2 m lower, 14.9
against 17.2 m in the 10 m breach and 11.6 against 12.8 m in the bare
one, still far above the floor at 5 m. Two things fill it. The walls
stand 10 m above the floor of a breach 10 or 20 m wide, so avalanches
pour sand into it; and the funnelled wind brings the beach’s sand into
it from both sides. The faster shear on the breach floor would scour it,
but in linear theory the floor’s shear is below the crests’. Behind the
bare breach, in a straight wind, the wind that comes through scours the
plateau, by up to 3 m and on average 2.6 m, down to the groundwater
surface: a deflation hollow like the one behind a blowout. Steered, the
plateau there is scoured only in places, by up to 2.8 m, and on average
is not lowered at all (it gains 0.07 m).

Real blowouts deepen because the flow through a gap accelerates into a
jet: separation at the gap’s edges and steering by its walls are beyond
the linear theory, which holds for low, gentle hills. Where the slopes
are those of a real foredune, the computed shear is only indicative;
`speedup` is better read as a sensitivity than as a calibrated strength.

## Summary

| Question | Result |
|----|----|
| Does the computed wind follow the theory? | Yes: over a sinusoidal ridge it matches the closed form to rounding (in the package’s tests) |
| Where is the wind fastest? | On the seaward face, just before the crest; slowest at the dune’s foot |
| Does it turn into a gap? | Yes, upwind of the crest; it turns out again in the lee |
| What does it do to the source’s dunes? | Narrows them (a little past the source’s width on both beaches) and cuts their gains in volume |
| Does a breach become a blowout? | No: it fills about as fast at first, from its walls and from the funnelled sand, and ends 1 to 2 m lower; in a straight wind the land behind a bare breach is scoured, much less when steered |

## References

```@raw html
<div id="refs" class="references csl-bib-body hanging-indent" style="margin-top: 0.75em;">
```

```@raw html
<div id="ref-Kroy2002" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Kroy, Klaus, Gerd Sauermann, and Hans J. Herrmann. 2002. “Minimal Model for Aeolian Sand Dunes.” *Physical Review E* 66 (3): 031302. <https://doi.org/10.1103/PhysRevE.66.031302>.

```@raw html
</div>
```

```@raw html
<div id="ref-Schwammle2005" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Schwämmle, Veit, and Hans J. Herrmann. 2005. “A Model of Barchan Dunes Including Lateral Shear Stress.” *The European Physical Journal E* 16: 57–65. <https://doi.org/10.1140/epje/e2005-00007-0>.

```@raw html
</div>
```

```@raw html
<div id="ref-Teixeira2023" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Teixeira, Manuel, Erik M. Horstman, and Kathelijne M. Wijnberg. 2023. “Conceptualizing Aeolian Sediment Transport in a Cellular Automata Model to Simulate the Bio-Geomorphological Evolution of Beach–Dune Systems.” *Journal of Marine Science and Engineering* 11 (7): 1278. <https://doi.org/10.3390/jmse11071278>.

```@raw html
</div>
```

```@raw html
</div>
```
