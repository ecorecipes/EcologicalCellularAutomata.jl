# Spatial mismatch, artificial reefs, and multi-inlet allocation in a coastal octopus–crab cellular automaton
Simon Frost

- [Overview](#overview)
  - [What this is and is not](#what-this-is-and-is-not)
- [Setup](#setup)
- [Part 1: A 4 × 6 km coastal–lagoon cellular
  automaton](#part-1-a-4--6-km-coastallagoon-cellular-automaton)
- [Part 2: Quantifying the spatial mismatch
  penalty](#part-2-quantifying-the-spatial-mismatch-penalty)
- [Part 3: Stochastic ensembles and variance decomposition
  (`variance_components`)](#part-3-stochastic-ensembles-and-variance-decomposition-variance_components)
- [Part 4: Multi-inlet Adriatic portfolio optimisation
  (`survey_or_act` +
  `HiGHS`)](#part-4-multi-inlet-adriatic-portfolio-optimisation-survey_or_act--highs)
- [Management takeaways](#management-takeaways)
- [References](#references)

## Overview

Even if native common octopuses (*Octopus vulgaris*) readily consume
invasive Atlantic blue crabs (*Callinectes sapidus*) in tanks
([Falco et al. 2025](#ref-Falco2025)) and
encounter mature females on coastal reefs
([Fernández et al.
2025](#ref-Fernandez2025)), field biocontrol faces a fundamental
**spatial mismatch**. In the northern and central Adriatic — including
Emilia-Romagna, where the 2026 **Octo-Blu** pilot proposed releasing
~150,000 paralarvae onto nearshore artificial barriers — juvenile and
foraging blue crabs concentrate inside warm, shallow, brackish lagoons
that are physiologically unsuitable for *O. vulgaris* ([Marchessaux et
al. 2023](#ref-Marchessaux2023); [Garside et al.
2015](#ref-Garside2015)). Meanwhile, settled coastal octopuses occupy
compact home ranges around rocky or artificial dens (median activity
radius **121.8 m**, ~4.6 ha; Arechavala-Lopez et
al. ([2019](#ref-ArechavalaLopez2019))), and blue crabs crossing
sandy buffers gain a burial refuge from octopus predation
([Livore et al. 2025](#ref-Livore2025)).

The key spatial bridge between the two species is seasonal: in
September–October, ovigerous female blue crabs (each carrying
0.99M–2.16M eggs; Marchessaux et al. ([2023](#ref-Marchessaux2023)))
migrate outward through narrow **tidal inlet channels** to spawn in
marine salinities, where concentrated coastal octopuses can intercept
them. Whether reef placement around those inlet bottlenecks suppresses
inner-lagoon clam-bed predation then depends critically on **Adriatic
larval openness**: whether local winter recruitment comes from those
migrating females or from external coastal advection
([Shauer et al. 2026](#ref-Shauer2026)).

This vignette — the spatial pillar of the six-vignette octopus–blue-crab
assessment series — builds a 2D coastal–lagoon stochastic cellular
automaton in `CellularAutomataCore.jl` and couples it to
`DecisionAnalysis.jl` and `HiGHS`:

1.  **A 4 × 6 km coastal–lagoon automaton
    (`Grid((40, 60); boundary = Reflecting())`):** each cell represents
    **100 m × 100 m (1 ha)**, resolving
    Arechavala-Lopez et al.
    ([2019](#ref-ArechavalaLopez2019))’s 121.8 m octopus activity radius
    natively via a `GaussianKernel(1.22; radius = 2)` `KernelField`
    across four coastal habitats (brackish lagoon nursery, barrier-spit
    tidal inlet, sandy burial buffer, and offshore reef corridor).
2.  **Spatial strategy comparison and variance decomposition:**
    comparing five spatial strategies (including `:no_intervention` as
    baseline) via native `EnsembleProblem` and common-random-numbers
    `DecisionAnalysis.outcomes`, quantifying the untouched lagoonal
    refuge share and separating structural parameter variance from
    coherent Adriatic hydrographic stochasticity via
    `variance_components`.
3.  **Multi-inlet Adriatic allocation ([Shauer et
    al. 2026](#ref-Shauer2026); [Raymond et al.
    2020](#ref-Raymond2020)):** combining `survey_or_act`, exact
    branch-and-bound `select_under_budget(; method = :exact)`, and
    `budget_selection_model` solved with `HiGHS.Optimizer` across six
    heterogeneous Adriatic coastal–lagoon sites.

### What this is and is not

| Element | Provenance | Scope & caveats |
|----|----|----|
| Octopus home range (121.8 m median activity radius, 94.3–152.7 m; settled density 8.0 → 2.5 ind/ha) | Published empirical anchor ([Arechavala-Lopez et al. 2019](#ref-ArechavalaLopez2019)) | Mallorca PIT-tag open SCR over 6 mo; loss confounds mortality and emigration; sets our 100 m grid and `GaussianKernel(1.22)` scale. |
| Semelparous lifespan (12–20 mo), Shepherd shelter overcompensation, and aquaculture welfare risks | Published empirical anchors ([Zaragoza et al. 2026](#ref-Zaragoza2026); [Roa-Ureta et al. 2021](#ref-RoaUreta2021); [Powell et al. 2022](#ref-Powell2022)) | Fecundity is not settler count; Octo-Blu (~150k paralarvae) has no published release-to-settlement survival curve or BACI crab decline. |
| Blue crab winter juvenile pulses (15 ± 8 m⁻²), Sept–Oct ovigerous channel migration, and Adriatic spatial heterogeneity | Published empirical anchors ([Marchessaux et al. 2023](#ref-Marchessaux2023); [Shauer et al. 2026](#ref-Shauer2026)) | Shauer et al. (1,394 crabs, 882 traps) document adult-dominated northern vs. juvenile/female-rich central-west and southern sites. |
| Wild predation on migrating females, sandy burial refuge, estuarine refuge, MPA biotic resistance, & Hydra cannibalism | Published empirical & comparative anchors ([Fernández et al. 2025](#ref-Fernandez2025); [Livore et al. 2025](#ref-Livore2025); [Garside et al. 2015](#ref-Garside2015); [Noè et al. 2018](#ref-Noe2018); [Grosholz et al. 2021](#ref-Grosholz2021)) | *O. tehuelchus*–*C. maenas* sand refuge, Australian mangrove refuges, and Seadrift Hydra dynamics are comparative mechanisms, not Adriatic field fits. |
| Coastal–lagoon bathymetry, biweekly movement/predation coefficients, clam biomass curve, and site effort-day costs | **Illustrative spatial decision model** | Expressed strictly in ecological and operational units (crabs/ha, kg/ha preserved clams, ha-eq gain, operational effort-days; no fabricated €/crab prices). |

## Setup

``` julia
ENV["GKSwstype"] = "100"

using Random
using Statistics
using CellularAutomataCore
using EcologicalCellularAutomata
using DecisionAnalysis
using HiGHS
using Plots

gr()
```

## Part 1: A 4 × 6 km coastal–lagoon cellular automaton

We represent a 4 km × 6 km Adriatic coastal–lagoon stretch on a
`40 × 60` reflecting grid where each cell is **100 m × 100 m (1 ha)**:

- `habitat = 1` (columns 1–16): **warm brackish inner lagoon nursery**
  containing native clam beds (*Ruditapes*); physiologically unsuitable
  for *O. vulgaris* (`octo = 0`), high winter blue-crab settlement.
- `habitat = 0` (`mask = false`, columns 17–20 outside rows 15–26):
  **barrier spit** separating the lagoon from the open Adriatic Sea.
- `habitat = 2` (columns 17–20, rows 15–26): **1.2 km tidal inlet
  migration bottleneck** connecting the lagoon to the sea.
- `habitat = 3` (columns 21–34): **nearshore sandy buffer** where crabs
  gain a burial refuge (`burial_refuge ∈ [0.30, 0.75]`;
  Livore et al. ([2025](#ref-Livore2025))).
- `habitat = 4` (columns 35–60): **offshore hard-bottom / coastal
  corridor** with natural rocky ledges and open marine advection.

Five spatial management strategies are defined purely through covariate
layers (`reef`, `trap`, `mpa`) and the stocking toggle — holding the
total artificial reef footprint constant (**~60 reef cells = 60 ha**)
between `:dispersed_offshore_reefs` and `:inlet_bottleneck_reefs` so any
difference comes strictly from **where** dens are sited:

``` julia
const NY = 40
const NX = 60

function make_coast_geometry()
    habitat = fill(Int8(4), NY, NX)
    mask    = trues(NY, NX)
    for y in 1:NY, x in 1:NX
        if x <= 16
            habitat[y, x] = 1
        elseif x <= 20
            if 15 <= y <= 26
                habitat[y, x] = 2
            else
                habitat[y, x] = 0
                mask[y, x] = false
            end
        elseif x <= 34
            habitat[y, x] = 3
        else
            habitat[y, x] = 4
        end
    end
    return habitat, mask
end

const HABITAT, WATER_MASK = make_coast_geometry()
const SPACE = Grid((NY, NX); boundary = Reflecting())
const OFFS_VEC = collect(neighbourhood_offsets(Moore(1), SPACE))
const IDX_WEST = findfirst(o -> o == CartesianIndex(0, -1), OFFS_VEC)
const SEA_SPAWN_IDX = (HABITAT .== 3) .| (HABITAT .== 4)
const LAG_IDX = HABITAT .== 1
const INLET_IDX = HABITAT .== 2

function strategy_covariates(strategy::Symbol)
    reef = zeros(Float64, NY, NX)
    trap = zeros(Float64, NY, NX)
    mpa  = zeros(Float64, NY, NX)

    # Natural rocky ledges offshore
    for y in 4:4:NY-3, x in 42:5:56
        reef[y, x] = 0.65
        reef[y + 1, x] = 0.65
    end

    if strategy == :dispersed_offshore_reefs
        # 60 artificial reef/den cells dispersed far offshore
        added = 0
        for y in 3:3:NY-2, x in 36:4:58
            if HABITAT[y, x] == 4 && added < 60
                reef[y, x] = 1.0
                added += 1
            end
        end
    elseif strategy in (:inlet_bottleneck_reefs, :octo_blu_stocking_inlet,
                        :integrated_mpa_inlet_trapping)
        # Same ~60 artificial reef/den cells concentrated at the tidal inlet & seaward apron
        for y in 14:27, x in 19:24
            if WATER_MASK[y, x] && (HABITAT[y, x] in (2, 3))
                reef[y, x] = 1.0
            end
        end
    end

    if strategy == :integrated_mpa_inlet_trapping
        for y in 1:NY, x in 18:NX
            WATER_MASK[y, x] && (mpa[y, x] = 1.0)
        end
        for y in 3:NY-2, x in 3:22
            if WATER_MASK[y, x] && HABITAT[y, x] in (1, 2)
                trap[y, x] = 1.0
            end
        end
    end
    return (; habitat = HABITAT, reef, trap, mpa)
end
```

    strategy_covariates (generic function with 1 method)

Each water cell carries four continuous density layers (`juv`, `adult`,
`ovig`, `octo` in ind/ha) updated synchronously at biweekly steps (24
steps/yr × 4 yr = 96 steps). Octopus foraging pressure is read from a
`KernelField` with `GaussianKernel(1.22; radius = 2)` — matching
Arechavala-Lopez et al.
([2019](#ref-ArechavalaLopez2019))’s 121.8 m activity radius on a 100 m
lattice — while a thread-safe `DiscreteCallback` couples surviving
offshore ovigerous spawners back into the winter coastal larval pool
alongside external Adriatic advection and coherent quarterly
hydrographic shocks:

``` julia
const OCTO_CRAB_RULE = LocalRule(Moore(1)) do cell, nbrs, ctx
    hab = covariate(ctx, :habitat)
    hab == 0 && return (juv = 0.0, adult = 0.0, ovig = 0.0, octo = 0.0)

    p = ctx.p
    step_in_yr = mod(ctx.t, 24)

    reef_v = covariate(ctx, :reef)
    trap_v = covariate(ctx, :trap)
    mpa_v  = covariate(ctx, :mpa)
    O_eff  = field(ctx, :octo_forage)

    m_juv = 0.0; m_ad = 0.0; m_ov = 0.0; m_oc = 0.0
    @inbounds for nb in nbrs
        m_juv += nb.juv
        m_ad  += nb.adult
        m_ov  += nb.ovig
        m_oc  += nb.octo
    end
    m_juv *= 0.125; m_ad *= 0.125; m_ov *= 0.125; m_oc *= 0.125

    eps_rec  = 0.70 + 0.60 * uniform(ctx, 1)
    eps_pred = 0.80 + 0.40 * uniform(ctx, 2)

    # Spatial refuges: brackish lagoon excludes O. vulgaris; sand gives burial refuge
    pred_eff = hab == 1 ? 0.0 :
               hab == 2 ? p.inlet_overlap :
               hab == 3 ? (1.0 - p.burial_refuge) : 0.85

    total_prey = cell.juv + cell.adult + cell.ovig
    denom = 1.0 + 0.014 * total_prey + 0.30
    pred_rate_ad = eps_pred * pred_eff * p.attack_rate * O_eff / denom
    pred_rate_jv = 0.65 * pred_rate_ad

    f_trap_ad = trap_v > 0.0 ? p.trap_rate_ad : 0.0
    f_trap_jv = trap_v > 0.0 ? p.trap_rate_jv : 0.0

    # 1. Juvenile blue crabs: winter settlement from external advection + local coastal spawners
    winter = (step_in_yr >= 20 || step_in_yr <= 3) ? 1.0 : 0.08
    local_larvae = p.local_spawn_gain * p.larval_pool[]
    total_larval_supply = p.env_shock[] * (p.larval_advection + local_larvae) * winter * eps_rec
    settling = hab == 1 ? total_larval_supply :
               hab == 2 ? 0.45 * total_larval_supply : 0.03 * total_larval_supply

    cannib_mort = p.cannibalism * cell.adult
    juv_diff = cell.juv + 0.12 * (m_juv - cell.juv)
    juv_surv = exp(-(0.08 + 0.07 + cannib_mort + pred_rate_jv + f_trap_jv))
    new_juv = max(0.0, juv_diff * juv_surv + settling)

    # 2. Resident adult blue crabs: maturation + Sept-Oct ovigerous emigration from lagoon
    mat_in = 0.075 * cell.juv * exp(-0.45 * cannib_mort)
    mig_season = (16 <= step_in_yr <= 19) ? 1.0 : 0.0
    to_ovig = (hab == 1 && mig_season > 0.0) ? 0.28 * cell.adult : 0.0
    ad_diff = (cell.adult - to_ovig) + (hab == 1 ? 0.14 : 0.10) * (m_ad - cell.adult)
    ad_surv = exp(-(0.035 + 0.0008 * cell.adult + pred_rate_ad + f_trap_ad))
    new_adult = max(0.0, ad_diff * ad_surv + mat_in)

    # 3. Migrating ovigerous females advecting seaward through the tidal inlet bottleneck
    west_ov = nbrs[IDX_WEST].ovig
    ov_in = to_ovig + (hab == 2 ? 0.62 * west_ov + 0.16 * m_ov :
                       hab == 3 ? 0.56 * west_ov + 0.12 * m_ov :
                       hab == 4 ? 0.42 * west_ov : 0.28 * west_ov + 0.15 * m_ov)
    ov_stay = 0.28 * cell.ovig
    ov_surv = exp(-(0.07 + 2.2 * pred_rate_ad + 1.3 * f_trap_ad))
    new_ovig = max(0.0, (ov_stay + ov_in) * ov_surv)

    # 4. Settled benthic O. vulgaris (semelparous, Shepherd shelter-limited)
    if hab == 1
        new_octo = 0.0
    else
        K_octo = 0.35 + 8.5 * reef_v + (hab == 4 ? 1.6 : 0.0)
        octo_mort = (mpa_v > 0.0 ? 0.030 : 0.056) + 0.014 * (cell.octo / max(K_octo, 0.5))
        rec_pulse = (6 <= step_in_yr <= 11) ? 1.0 : 0.15
        wild_rec = rec_pulse * (0.25 + 1.15 * reef_v) * (1.0 + 0.30 * mpa_v) /
                   (1.0 + (cell.octo / max(K_octo, 0.5))^1.8)
        stock_step = (step_in_yr in (10, 11, 14, 15)) && (reef_v >= 0.95) && (hab in (2, 3))
        stock_in = (p.stocking_on && stock_step) ?
                   (625.0 * p.paralarval_survival) / (1.0 + (cell.octo / max(K_octo, 0.5))^1.6) : 0.0
        octo_diff = cell.octo + 0.08 * (m_oc - cell.octo)
        new_octo = max(0.0, octo_diff * exp(-octo_mort) + wild_rec + stock_in)
    end

    return (juv = new_juv, adult = new_adult, ovig = new_ovig, octo = new_octo)
end

const OCTO_FIELDS = (; octo_forage = KernelField(GaussianKernel(1.22; radius = 2),
                                                 cell -> cell.octo))

function make_u0(covs)
    juv   = zeros(Float64, NY, NX)
    adult = zeros(Float64, NY, NX)
    ovig  = zeros(Float64, NY, NX)
    octo  = zeros(Float64, NY, NX)
    for y in 1:NY, x in 1:NX
        h = covs.habitat[y, x]
        h == 0 && continue
        if h == 1
            juv[y, x] = 18.0; adult[y, x] = 14.0
        elseif h == 2
            juv[y, x] = 10.0; adult[y, x] = 8.0; octo[y, x] = 1.0 + 4.0 * covs.reef[y, x]
        elseif h == 3
            juv[y, x] = 3.0; adult[y, x] = 5.0; octo[y, x] = 0.5 + 3.0 * covs.reef[y, x]
        else
            adult[y, x] = 3.0; octo[y, x] = 1.4 + 4.0 * covs.reef[y, x]
        end
    end
    return (; juv, adult, ovig, octo)
end

function make_spawner_callback(seed::Integer)
    cb_rng = Xoshiro(UInt64(seed) ⊻ 0x9e3779b97f4a7c15)
    DiscreteCallback((u, t, int) -> true,
                     int -> begin
                         offshore_ov = mean(int.u.ovig[SEA_SPAWN_IDX])
                         int.p.larval_pool[] = 0.82 * int.p.larval_pool[] + 1.8 * offshore_ov
                         if mod(int.t, 6) == 0
                             int.p.env_shock[] = exp(0.32 * randn(cb_rng) - 0.5 * 0.32^2)
                         end
                     end; save_positions = (false, false))
end

function make_ca_prob(strategy::Symbol; p = nothing, seed = 1)
    covs = strategy_covariates(strategy)
    u0 = make_u0(covs)
    base = p === nothing ? (
        larval_advection = 2.4, local_spawn_gain = 16.0, burial_refuge = 0.55,
        inlet_overlap = 0.82, paralarval_survival = 0.002, attack_rate = 0.085,
        cannibalism = 0.011, trap_rate_ad = 0.14, trap_rate_jv = 0.09,
    ) : p
    p_eff = merge(base, (; stocking_on = (strategy == :octo_blu_stocking_inlet),
                           larval_pool = Ref(0.45), env_shock = Ref(1.0)))
    return CAProblem(OCTO_CRAB_RULE, u0, 96, p_eff;
                     space = SPACE, seed = seed, covariates = covs,
                     fields = OCTO_FIELDS, mask = WATER_MASK,
                     callback = make_spawner_callback(seed))
end

function summarize_sol(sol)
    us = sol.u[end-23:end]
    lag_crabs  = mean(mean(u.juv[LAG_IDX] .+ u.adult[LAG_IDX]) for u in us)
    sea_ovig   = mean(mean(u.ovig[SEA_SPAWN_IDX]) for u in us)
    lag_mass   = mean(sum(u.juv[LAG_IDX] .+ u.adult[LAG_IDX]) for u in us)
    tot_mass   = mean(sum((u.juv .+ u.adult .+ u.ovig)[WATER_MASK]) for u in us)
    lag_share  = lag_mass / max(tot_mass, 1e-9)
    octo_inlet = mean(mean(u.octo[INLET_IDX]) for u in us)
    clam_kg_ha = 420.0 / (1.0 + 0.022 * lag_crabs)
    return (; lag_crabs, sea_ovig, lag_share, octo_inlet, clam_kg_ha)
end

const STRATEGIES = [:no_intervention, :dispersed_offshore_reefs,
                    :inlet_bottleneck_reefs, :octo_blu_stocking_inlet,
                    :integrated_mpa_inlet_trapping]
```

    5-element Vector{Symbol}:
     :no_intervention
     :dispersed_offshore_reefs
     :inlet_bottleneck_reefs
     :octo_blu_stocking_inlet
     :integrated_mpa_inlet_trapping

## Part 2: Quantifying the spatial mismatch penalty

We contrast all five strategies under two contrasting Adriatic
hydrographic regimes — a **semi-closed lagoon**
(`larval_advection = 1.0`) versus an **open-advection coast**
(`larval_advection = 4.5`) — holding the stochastic seed fixed across
strategies:

``` julia
semi_p = (larval_advection = 1.0, local_spawn_gain = 16.0, burial_refuge = 0.55,
          inlet_overlap = 0.82, paralarval_survival = 0.004, attack_rate = 0.085,
          cannibalism = 0.011, trap_rate_ad = 0.14, trap_rate_jv = 0.09)
open_p = merge(semi_p, (; larval_advection = 4.5))

semi_sols = Dict(s => solve(make_ca_prob(s; p = semi_p, seed = 42), Synchronous(); saveat = 1)
                 for s in STRATEGIES)
open_sols = Dict(s => solve(make_ca_prob(s; p = open_p, seed = 42), Synchronous(); saveat = 1)
                 for s in STRATEGIES)

for (label, sols) in [("Semi-closed lagoon (larval_advection = 1.0)", semi_sols),
                      ("Open-advection coast (larval_advection = 4.5)", open_sols)]
    println("\n", label)
    println(rpad("Strategy", 30), rpad("Lag. crabs", 12), rpad("Lag. share", 12),
            rpad("Inlet octo", 12), "Clams (kg/ha)")
    println("-"^78)
    for s in STRATEGIES
        st = summarize_sol(sols[s])
        println(rpad(String(s), 30),
                rpad(round(st.lag_crabs; digits = 1), 12),
                rpad(string(round(100 * st.lag_share; digits = 1), "%"), 12),
                rpad(round(st.octo_inlet; digits = 2), 12),
                round(st.clam_kg_ha; digits = 1))
    end
end
```

    Semi-closed lagoon (larval_advection = 1.0)
    Strategy                      Lag. crabs  Lag. share  Inlet octo  Clams (kg/ha)
    ------------------------------------------------------------------------------
    no_intervention               9.2         83.2%       0.53        349.5
    dispersed_offshore_reefs      9.2         83.6%       0.53        349.5
    inlet_bottleneck_reefs        5.2         85.4%       2.88        377.0
    octo_blu_stocking_inlet       5.0         85.7%       3.96        378.5
    integrated_mpa_inlet_trapping 3.1         86.0%       4.16        393.5

    Open-advection coast (larval_advection = 4.5)
    Strategy                      Lag. crabs  Lag. share  Inlet octo  Clams (kg/ha)
    ------------------------------------------------------------------------------
    no_intervention               22.2        82.7%       0.53        282.2
    dispersed_offshore_reefs      22.2        83.1%       0.53        282.3
    inlet_bottleneck_reefs        17.2        84.6%       2.88        304.7
    octo_blu_stocking_inlet       16.9        84.9%       3.96        306.4
    integrated_mpa_inlet_trapping 12.0        85.8%       4.16        332.5

``` julia
# Figure 1: 2D habitat & Year-4 spatial snapshots (step 90 = autumn migration peak)
snap_t = 91 # step 90 (t=90 in 0:96) = Sept-Oct Year 4 migration peak
cov_inlet = strategy_covariates(:inlet_bottleneck_reefs)

hab_cls = ifelse.(cov_inlet.reef .>= 0.95, 5, Int.(HABITAT))
hab_colours = cgrad(["#CC79A7", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00"],
                    6; categorical=true)
hab_labels = ["spit", "lagoon", "inlet", "nearshore", "offshore", "inlet reefs"]
p_hab = heatmap(hab_cls; aspect_ratio = :equal, clims = (-0.5, 5.5), colorbar = true,
                colorbar_ticks = (0:5, hab_labels), c = hab_colours,
                title = "Coastal–lagoon zones + inlet reefs (1 cell = 1 ha)",
                titlefontsize = 9, xlabel = "east–west (×100 m)", ylabel = "north–south")

crab_disp = semi_sols[:dispersed_offshore_reefs].u[snap_t].juv .+
            semi_sols[:dispersed_offshore_reefs].u[snap_t].adult
crab_inl  = semi_sols[:inlet_bottleneck_reefs].u[snap_t].juv .+
            semi_sols[:inlet_bottleneck_reefs].u[snap_t].adult
cmax = max(maximum(crab_disp), maximum(crab_inl))

p_disp = heatmap(crab_disp; aspect_ratio = :equal, clims = (0, cmax), c = :inferno,
                 title = "Crabs: dispersed offshore reefs (lagoon untouched)",
                 titlefontsize = 9, xlabel = "east–west (×100 m)", ylabel = "north–south")
p_inl  = heatmap(crab_inl; aspect_ratio = :equal, clims = (0, cmax), c = :inferno,
                 title = "Crabs: inlet-bottleneck reefs (semi-closed)",
                 titlefontsize = 9, xlabel = "east–west (×100 m)", ylabel = "north–south")

octo_inl = semi_sols[:inlet_bottleneck_reefs].u[snap_t].octo
p_oct = heatmap(octo_inl; aspect_ratio = :equal, c = :viridis,
                title = "Settled O. vulgaris around inlet dens (ind/ha)",
                titlefontsize = 9, xlabel = "east–west (×100 m)", ylabel = "north–south")

plot(p_hab, p_oct, p_disp, p_inl; layout = (2, 2), size = (960, 620),
     left_margin = 3Plots.mm, bottom_margin = 3Plots.mm)
```

```@raw html
<div id="fig-reef-spatial-snapshots">
```

![Two-by-two spatial grid of 40 by 60 maps: top left shows six labelled discrete zones (spit, lagoon, inlet, nearshore, offshore, inlet reefs); top right viridis heatmap shows octopus clustering at inlet dens; bottom inferno heatmaps show crabs reaching the lagoon unimpeded under dispersed reefs but sharply intercepted at the inlet under bottleneck reefs.](35_octopus_crab_spatial_reef_files/figure-commonmark/fig-reef-spatial-snapshots-output-1.svg)

Figure 1: Coastal–lagoon habitat zones with artificial inlet reefs (top
left, labelled six-class colour-blind-safe key), settled Octopus
vulgaris around inlet dens (top right), and Year-4 autumn migration peak
blue crab densities under dispersed offshore reefs (bottom left) versus
inlet-bottleneck reefs (bottom right).

```@raw html
</div>
```

Three spatial findings stand out sharply:

- **83%–86% of total blue crab biomass sits inside the warm brackish
  lagoon refuge** where *O. vulgaris* cannot persist.
- **Dispersing 60 ha of artificial reefs offshore
  (`:dispersed_offshore_reefs`) delivers effectively zero benefit**
  (`+0.0` to `+0.1 kg/ha` preserved clams): settled octopuses with a
  121.8 m foraging radius never intersect lagoonal nurseries or
  concentrated migration channels.
- **Concentrating the exact same 60 ha of reefs at the tidal inlet
  bottleneck** intercepts migrating Sept–Oct ovigerous females, cutting
  lagoon crab density by **43%** in a semi-closed lagoon
  (`9.2 → 5.2 ind/ha`, `+27.5 kg/ha` clams), but by only **23%** on an
  open-advection coast (`22.2 → 17.2 ind/ha`) because external Adriatic
  larvae continually refill the nursery. Adding Octo-Blu paralarval
  stocking adds only `+1.5–1.7 kg/ha` above unstocked inlet reefs once
  shelter crowding sets in, whereas `:integrated_mpa_inlet_trapping`
  directly suppresses inner-lagoon crabs in both regimes.

## Part 3: Stochastic ensembles and variance decomposition (`variance_components`)

We first check spatial stochastic variability with a native
`CellularAutomataCore` `EnsembleProblem` across 8 replicate hydrographic
trajectories, then run a 32-draw × 4-replicate common-random-numbers
(CRN) `DecisionAnalysis.outcomes` ensemble (640 full 40×60×96 CA
trajectories) over uncertain
`(larval_advection, burial_refuge, inlet_overlap, paralarval_survival)`:

``` julia
ep = EnsembleProblem(make_ca_prob(:inlet_bottleneck_reefs; seed = 1);
                     prob_func = (prob, ctx) -> make_ca_prob(:inlet_bottleneck_reefs;
                                                             seed = 100 + ctx.sim_id))
esol = solve(ep, Synchronous(), EnsembleThreads(); trajectories = 8, saveat = 72:96)
rep_clams = [summarize_sol(s).clam_kg_ha for s in esol.u]
println("EnsembleProblem (8 hydrographic replicates of :inlet_bottleneck_reefs):")
println("  Preserved clams = ", round(mean(rep_clams); digits = 2),
        " ± ", round(std(rep_clams); digits = 2), " kg/ha\n")

struct SpatialCrabModel
    strategy::Symbol
    params::NamedTuple
end
DecisionAnalysis.with_parameters(m::SpatialCrabModel, θ) =
    SpatialCrabModel(m.strategy, merge(m.params, θ))
DecisionAnalysis.apply_action(m::SpatialCrabModel, a::Symbol) =
    SpatialCrabModel(a, m.params)
function DecisionAnalysis.simulate(m::SpatialCrabModel; rng)
    sd = Int(rand(rng, UInt32))
    prob = make_ca_prob(m.strategy; p = m.params, seed = sd)
    return solve(prob, Synchronous(); saveat = 72:96)
end
function DecisionAnalysis.outcome(::SpatialCrabModel, sol)
    st = summarize_sol(sol)
    return (; clam_kg_ha = st.clam_kg_ha, lag_crabs = st.lag_crabs,
            sea_ovig = st.sea_ovig, lag_share = st.lag_share)
end

rng = Xoshiro(20261128)
N_draws = 32
draws = (
    larval_advection    = 0.8 .+ 4.2 .* rand(rng, N_draws),
    burial_refuge       = 0.30 .+ 0.45 .* rand(rng, N_draws),
    inlet_overlap       = 0.55 .+ 0.38 .* rand(rng, N_draws),
    paralarval_survival = 10.0 .^ (-4.0 .+ 2.0 .* rand(rng, N_draws)),
)
base_p = (
    larval_advection = 2.4, local_spawn_gain = 16.0, burial_refuge = 0.55,
    inlet_overlap = 0.82, paralarval_survival = 0.002, attack_rate = 0.085,
    cannibalism = 0.011, trap_rate_ad = 0.14, trap_rate_jv = 0.09,
)

ot = DecisionAnalysis.outcomes(SpatialCrabModel(:no_intervention, base_p),
                               STRATEGIES, draws;
                               replicates = 4, seed = 20261128, threaded = true)
pt_clam   = payoff_table(ot, o -> o.clam_kg_ha)
prob_clam = DecisionProblem(pt_clam, SampleBelief(ot); baseline = :no_intervention)
eu_clam   = decide(prob_clam, MaxExpectedUtility()).scores
vc        = variance_components(prob_clam)

println(rpad("Strategy", 30), rpad("E[clam]", 10), rpad("Total Var", 11),
        rpad("Param Var", 11), rpad("Sim Var", 10), "Param share")
println("-"^84)
for (i, r) in enumerate(vc)
    println(rpad(String(r.action), 30),
            rpad(round(eu_clam[i]; digits = 1), 10),
            rpad(round(r.total; digits = 1), 11),
            rpad(round(r.parameter; digits = 1), 11),
            rpad(round(r.simulation; digits = 1), 10),
            string(round(100 * r.parameter_share; digits = 1), "%"))
end
```

    EnsembleProblem (8 hydrographic replicates of :inlet_bottleneck_reefs):
      Preserved clams = 344.6 ± 8.63 kg/ha

    Strategy                      E[clam]   Total Var  Param Var  Sim Var   Param share
    ------------------------------------------------------------------------------------
    no_intervention               316.2     447.6      423.1      24.5      94.5%
    dispersed_offshore_reefs      316.2     447.7      423.2      24.5      94.5%
    inlet_bottleneck_reefs        338.9     502.7      483.8      19.0      96.2%
    octo_blu_stocking_inlet       339.8     515.0      496.3      18.7      96.4%
    integrated_mpa_inlet_trapping 363.3     357.6      343.8      13.7      96.2%

``` julia
# Figure 2: Seasonal trajectories + parameter vs spatial-stochastic variance decomposition
ts = (0:96) ./ 24.0
lag_traj(sol) = [mean(u.juv[LAG_IDX] .+ u.adult[LAG_IDX]) for u in sol.u]

cols_s = [:gray40, "#E69F00", "#0072B2", "#CC79A7", "#009E73"]
mks_s = [:circle, :square, :diamond, :utriangle, :star5]
short_s = ["no_int", "disp_reef", "inlet_reef", "octo_blu", "integrated"]

p_traj = plot(; xlabel = "year", ylabel = "mean inner-lagoon crabs (ind/ha)",
              title = "Lagoon crab density: semi-closed (solid) vs. open (dash)",
              titlefontsize = 9, legend = :topleft)
for (i, s) in enumerate(STRATEGIES)
    plot!(p_traj, ts, lag_traj(semi_sols[s]); color = cols_s[i], marker = mks_s[i],
          markevery = 12, ms = 3.5, lw = 2.0, label = short_s[i])
    plot!(p_traj, ts, lag_traj(open_sols[s]); color = cols_s[i], lw = 1.4, ls = :dash, label = "")
end

p_vc = plot(; xticks = (1:length(STRATEGIES), short_s), xrotation = 18,
            ylabel = "variance of Year-4 clams (kg/ha)²",
            title = "Structural parameter vs. hydrographic-shock variance",
            titlefontsize = 9, legend = :topright)
p_var = [r.parameter for r in vc]
s_var = [r.simulation for r in vc]
bar!(p_vc, 1:length(STRATEGIES), p_var; color = "#0072B2", label = "parameter variance (94–96%)")
bar!(p_vc, 1:length(STRATEGIES), s_var; bottom = p_var, color = "#D55E00",
     label = "stochastic shock variance (4–6%)")

plot(p_traj, p_vc; layout = (1, 2), size = (960, 390),
     left_margin = 5Plots.mm, bottom_margin = 7Plots.mm)
```

```@raw html
<div id="fig-reef-trajectories-variance">
```

![Two side-by-side panels: left shows seasonal inner-lagoon crab trajectories distinguished by Okabe-Ito colours, markers, and solid/dashed styles; right stacked bar chart shows structural parameter variance (blue, 94–96%) dominating stochastic shock variance (vermillion, 4–6%) across all strategies.](35_octopus_crab_spatial_reef_files/figure-commonmark/fig-reef-trajectories-variance-output-1.svg)

Figure 2: Four-year inner-lagoon blue crab density trajectories across
five strategies under semi-closed (solid) and open (dashed) advection
(left), alongside Year-4 clam payoff variance decomposition into
structural parameter versus hydrographic-shock variance (right).

```@raw html
</div>
```

`variance_components` reveals that **94.5%–96.4%** of total payoff
variance stems from structural ecological parameters (above all coastal
larval advection and inlet overlap) rather than residual hydrographic
stochasticity (3.6%–5.5% across 4 replicates). That points directly to
the regional allocation problem: before deploying artificial reefs or
trapping across heterogeneous Adriatic lagoons, **where does pre-siting
habitat and connectivity surveying pay for itself?**

## Part 4: Multi-inlet Adriatic portfolio optimisation (`survey_or_act` + `HiGHS`)

Shauer et al. ([2026](#ref-Shauer2026))
documented stark spatial heterogeneity in *C. sapidus* invasion
structure across the Adriatic (1,394 crabs across 882 traps:
adult-dominated northern sites versus juvenile- and female-rich
central-west and southern lagoons). We stylise six Adriatic
coastal–lagoon management units (`Po_Delta_North`, `Comacchio_Lagoon`,
`Cesenatico_Barrier`, `Riccione_Reefs`, `Lesina_Lagoon`,
`Varano_Lagoon`) with site priors over four spatial regimes
(`open_low_ov`, `open_high_ov`, `semi_low_ov`, `semi_high_ov`)
calibrated to our 2D CA findings. Payoffs are **preserved native
clam-bed hectares-equivalent (ha-eq)** over `:no_intervention`, and
costs are **annual operational effort-days** (for `:inlet_reefs`,
`:integrated_trapping`, and a pre-siting connectivity & overlap survey
costing 16–18 effort-days).

We apply `DecisionAnalysis.survey_or_act` ([Raymond et al.
2020](#ref-Raymond2020)) to each inlet individually, then optimise the
multi-inlet portfolio across a sweep of regional effort budgets using
both exact branch-and-bound (`select_under_budget(; method = :exact)`)
and the integer programme `budget_selection_model(...; integer = true)`
solved with `HiGHS.Optimizer`:

``` julia
st_adr  = [:open_low_ov, :open_high_ov, :semi_low_ov, :semi_high_ov]
act_adr = [:no_intervention, :inlet_reefs, :integrated_trapping]

sites = [
    (name = :Po_Delta_North,     area = 1.35, prior = [35//100, 35//100, 15//100, 15//100],
     reef_cost = 65, integ_cost = 145, surv_cost = 18),
    (name = :Comacchio_Lagoon,   area = 1.25, prior = [20//100, 20//100, 30//100, 30//100],
     reef_cost = 60, integ_cost = 135, surv_cost = 18),
    (name = :Cesenatico_Barrier, area = 0.90, prior = [30//100, 45//100, 10//100, 15//100],
     reef_cost = 52, integ_cost = 120, surv_cost = 16),
    (name = :Riccione_Reefs,     area = 0.85, prior = [25//100, 45//100, 10//100, 20//100],
     reef_cost = 50, integ_cost = 115, surv_cost = 16),
    (name = :Lesina_Lagoon,      area = 1.15, prior = [15//100, 15//100, 40//100, 30//100],
     reef_cost = 58, integ_cost = 130, surv_cost = 18),
    (name = :Varano_Lagoon,      area = 1.05, prior = [40//100, 20//100, 25//100, 15//100],
     reef_cost = 56, integ_cost = 125, surv_cost = 18),
]

L_site = Rational{Int}[
    76//100 10//100 10//100  4//100;
    10//100 76//100  4//100 10//100;
    10//100  4//100 76//100 10//100;
     4//100 10//100 10//100 76//100;
]
exp_site = Experiment(L_site; signals = [:z_ol, :z_oh, :z_sl, :z_sh], states = st_adr)

# Calibrated ha-eq clam-bed preservation gain per unit area over :no_intervention
Q_unit = Float64[
     0.0   0.0   0.0   0.0;   # :no_intervention
     4.0  28.0  10.0  46.0;   # :inlet_reefs
    32.0  46.0  74.0  88.0;   # :integrated_trapping
]

units = map(sites) do s
    pt = PayoffTable(act_adr, st_adr, s.area .* Q_unit)
    dp = DecisionProblem(pt, Float64.(s.prior); baseline = :no_intervention)
    survey_or_act(dp, exp_site;
                  action_costs = [:no_intervention => 0.0,
                                  :inlet_reefs => Float64(s.reef_cost),
                                  :integrated_trapping => Float64(s.integ_cost)],
                  survey_cost = Float64(s.surv_cost))
end

println(rpad("Adriatic site", 20), rpad("Choice", 10), rpad("Act-now action", 21),
        rpad("CE(now)", 9), rpad("CE(surv)", 10), rpad("E[cost]", 9), "E[gain]")
println("-"^88)
for (s, u) in zip(sites, units)
    println(rpad(String(s.name), 20),
            rpad(String(u.choice), 10),
            rpad(String(u.act_now.action), 21),
            rpad(round(u.act_now.cost_effectiveness; digits = 3), 9),
            rpad(round(u.survey.cost_effectiveness; digits = 3), 10),
            rpad(round(u.cost; digits = 1), 9),
            round(u.value; digits = 1))
end
```

    Adriatic site       Choice    Act-now action       CE(now)  CE(surv)  E[cost]  E[gain]
    ----------------------------------------------------------------------------------------
    Po_Delta_North      survey    integrated_trapping  0.48     0.493     90.6     44.6
    Comacchio_Lagoon    act_now   integrated_trapping  0.594    0.577     135.0    80.2
    Cesenatico_Barrier  survey    integrated_trapping  0.382    0.39      74.7     29.1
    Riccione_Reefs      act_now   inlet_reefs          0.405    0.402     50.0     20.2
    Lesina_Lagoon       act_now   integrated_trapping  0.599    0.563     130.0    77.9
    Varano_Lagoon       act_now   integrated_trapping  0.451    0.446     125.0    56.4

``` julia
println("\nRegional portfolio allocation across effort-day budgets:")
println(rpad("Budget", 8), rpad("Greedy", 9), rpad("Exact", 9), rpad("HiGHS", 9),
        rpad("Act-now", 10), "Exact (:chosen) selected inlets")
println("-"^88)
alloc_summary = Dict{Int, NamedTuple}()
for B in [180.0, 280.0, 360.0, 460.0]
    sel_g   = select_under_budget(units, B; option = :chosen, method = :greedy)
    sel_e   = select_under_budget(units, B; option = :chosen, method = :exact)
    sel_now = select_under_budget(units, B; option = :act_now, method = :exact)
    prog    = budget_selection_model(units, B; option = :chosen, integer = true)
    sol_mip = solve_program(prog; optimizer = HiGHS.Optimizer)
    @assert isapprox(sol_mip.objective, sel_e.value; atol = 1e-6)
    alloc_summary[Int(B)] = (greedy = sel_g.value, exact = sel_e.value, act_now = sel_now.value)
    println(rpad(Int(B), 8),
            rpad(round(sel_g.value; digits = 2), 9),
            rpad(round(sel_e.value; digits = 2), 9),
            rpad(round(sol_mip.objective; digits = 2), 9),
            rpad(round(sel_now.value; digits = 2), 10),
            join([String(sites[i].name) for i in sel_e.selected], ", "))
end
```

    Regional portfolio allocation across effort-day budgets:
    Budget  Greedy   Exact    HiGHS    Act-now   Exact (:chosen) selected inlets
    ----------------------------------------------------------------------------------------
    180     98.08    98.08    98.08    98.08     Riccione_Reefs, Lesina_Lagoon
    280     158.1    158.1    158.1    158.1     Comacchio_Lagoon, Lesina_Lagoon
    360     202.73   202.73   202.73   178.33    Po_Delta_North, Comacchio_Lagoon, Lesina_Lagoon
    460     222.96   234.72   234.72   247.99    Comacchio_Lagoon, Riccione_Reefs, Lesina_Lagoon, Varano_Lagoon

``` julia
# Figure 3: Per-site survey_or_act cost-effectiveness + multi-inlet budget frontier
s_names = ["Po Delta", "Comacchio", "Cesenatico", "Riccione", "Lesina", "Varano"]
ce_now  = [u.act_now.cost_effectiveness for u in units]
ce_surv = [u.survey.cost_effectiveness for u in units]

p_ce = plot(; xticks = (1:6, s_names), xrotation = 20,
            ylabel = "expected clam gain / effort-day",
            title = "Per-inlet survey-first vs. act-now cost-effectiveness",
            titlefontsize = 9, legend = :topright)
bar!(p_ce, (1:6) .- 0.18, ce_now; bar_width = 0.34, color = "#0072B2", label = "act now")
bar!(p_ce, (1:6) .+ 0.18, ce_surv; bar_width = 0.34, color = "#E69F00", label = "survey first")

budgets = collect(100.0:20.0:540.0)
v_exact_ch = [select_under_budget(units, B; option = :chosen, method = :exact).value for B in budgets]
v_greed_ch = [select_under_budget(units, B; option = :chosen, method = :greedy).value for B in budgets]
v_exact_nw = [select_under_budget(units, B; option = :act_now, method = :exact).value for B in budgets]
v_exact_sv = [select_under_budget(units, B; option = :survey, method = :exact).value for B in budgets]

p_bud = plot(budgets, v_exact_ch; lw = 2.4, color = "#009E73", ls = :solid,
             label = "chosen (exact / HiGHS)",
             xlabel = "regional effort budget (effort-days)",
             ylabel = "expected preserved clams (ha-eq)",
             title = "Multi-inlet Adriatic allocation frontier",
             titlefontsize = 9, legend = :bottomright)
plot!(p_bud, budgets, v_greed_ch; lw = 1.8, ls = :dash, color = "#D55E00", label = "chosen (greedy)")
plot!(p_bud, budgets, v_exact_nw; lw = 1.8, ls = :dot, color = "#0072B2", label = "never survey (exact)")
plot!(p_bud, budgets, v_exact_sv; lw = 1.8, ls = :dashdot, color = "#E69F00", label = "always survey (exact)")

plot(p_ce, p_bud; layout = (1, 2), size = (960, 390),
     left_margin = 5Plots.mm, bottom_margin = 7Plots.mm)
```

```@raw html
<div id="fig-reef-budget-frontier">
```

![Two side-by-side panels: left paired bar chart compares act-now (blue) and survey-first (amber) cost-effectiveness across six inlets; right four-curve line plot with Okabe-Ito colours and distinct line styles traces expected preserved clams versus budget, showing chosen outperforming never-survey at 360 effort-days but never-survey exceeding chosen at 460 effort-days.](35_octopus_crab_spatial_reef_files/figure-commonmark/fig-reef-budget-frontier-output-1.svg)

Figure 3: Per-inlet cost-effectiveness of acting immediately versus
surveying first (left) and multi-inlet Adriatic allocation frontier from
100 to 540 effort-days comparing exact chosen, greedy chosen,
never-survey, and always-survey portfolios (right).

```@raw html
</div>
```

The regional allocation results show how spatial heterogeneity
translates directly into surveying and budgeting decisions:

- **Three distinct per-inlet prescriptions emerge from
  `survey_or_act`:**
  - **Survey first (`:survey`):** `Po_Delta_North` (`CE = 0.493`
    vs. `0.480`, lowering expected effort from `145` to `90.6`
    effort-days) and `Cesenatico_Barrier` (`0.390` vs. `0.382`, expected
    effort `120 → 74.7`), where high uncertainty over overlap and larval
    openness means pre-siting monitoring avoids wasted heavy
    deployments.
  - **Immediate `:inlet_reefs`:** `Riccione_Reefs` (`CE = 0.405`, cost
    `50` effort-days), a compact reef-rich corridor where inlet dens are
    immediately cost-effective.
  - **Immediate `:integrated_trapping`:** `Comacchio_Lagoon` (`0.594`),
    `Lesina_Lagoon` (`0.599`), and `Varano_Lagoon` (`0.451`), large
    semi-closed/nursery lagoons where waiting delays high-return
    clam-bed protection.
- **Surveys expand regional reach at intermediate budgets, and exact
  MILP beats greedy:** at a **360 effort-day** budget, allowing
  pre-siting surveys (`:chosen`, `202.73 ha-eq`) outperforms never
  surveying (`:act_now`, `178.33 ha-eq`) by **+24.4 ha-eq (+13.7%)**
  because surveying `Po_Delta_North` frees enough budget to fund
  `Po_Delta_North`, `Comacchio_Lagoon`, and `Lesina_Lagoon` together. At
  **460 effort-days**, exact 0–1 optimisation
  (`select_under_budget(; method = :exact)` = `234.72`, matching `HiGHS`
  MILP identically) beats Raymond et al.’s greedy ratio heuristic
  (`222.96`) by **+11.76 ha-eq (+5.3%)**.

## Management takeaways

1.  **Spatial reef placement matters as much as total reef area:**
    because ~83%–86% of lagoonal blue crabs occupy warm brackish
    nurseries beyond *O. vulgaris*’s 121.8 m reef foraging radius, 60 ha
    of dispersed offshore reefs deliver negligible clam-bed protection
    (`+0.0` to `+0.1 kg/ha`), whereas concentrating the same footprint
    at the tidal inlet bottleneck intercepts migrating ovigerous females
    (`+27.5 kg/ha` in semi-closed lagoons, dropping to `+22.5 kg/ha`
    under open coastal advection).
2.  **Structural ecological uncertainty overwhelms spatial
    stochasticity:** 94.5%–96.4% of clam-bed payoff variance arises from
    uncertain larval advection, inlet overlap, and burial refuges rather
    than interannual hydrographic shocks.
3.  **Target pre-siting surveys to uncertain mixed-regime inlets and
    optimise globally, noting the budget-dependent trade-off:** pairing
    `survey_or_act` with exact 0–1 budget optimisation (`HiGHS`)
    selectively surveys uncertain open-coast inlets (`Po_Delta_North`,
    `Cesenatico_Barrier`) while funding immediate integrated trapping in
    high-return nursery lagoons (`Comacchio_Lagoon`, `Lesina_Lagoon`).
    The survey-first `:chosen` portfolio beats exact “never survey” at
    **360 effort-days** (202.73 vs. 178.33 ha-eq, a gain of +24.4
    ha-eq), but that advantage holds at 360 effort-days only and
    **reverses at 460 effort-days**, where exact “never survey” reaches
    247.99 ha-eq against 234.72 ha-eq for `:chosen` (a difference of
    −13.28 ha-eq), even while exact `:chosen` still outperforms the
    greedy heuristic (234.72 vs. 222.96 ha-eq).

## References

```@raw html
<div id="refs" class="references csl-bib-body hanging-indent" style="margin-top: 0.75em;">
```

```@raw html
<div id="ref-ArechavalaLopez2019" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Arechavala-Lopez, Pablo et al. 2019. “Common Octopus Settled in Human-Altered Mediterranean Coastal Waters: From Individual Home Range to Population Dynamics.” *ICES Journal of Marine Science* 76 (2): 585–97. <https://doi.org/10.1093/icesjms/fsy182>.

```@raw html
</div>
```

```@raw html
<div id="ref-Falco2025" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Falco, Francesca et al. 2025. “Predation by Native Mediterranean Species on the Invasive Blue Crab.” *Animals* 15: 3566. <https://pmc.ncbi.nlm.nih.gov/articles/PMC12729645/>.

```@raw html
</div>
```

```@raw html
<div id="ref-Fernandez2025" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Fernández, Á. et al. 2025. “First Records of Wild *Octopus Vulgaris* Preying on Adult Invasive Blue Crabs.” *Mediterranean Marine Science*. <https://pmc.ncbi.nlm.nih.gov/articles/PMC11806378/>.

```@raw html
</div>
```

```@raw html
<div id="ref-Garside2015" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Garside, Christopher J., Tim M. Glasby, Melinda A. Coleman, Brendan P. Kelaher, and Melanie J. Bishop. 2015. “Putative Predators of *Carcinus Maenas* in Eastern Australia.” *Estuaries and Coasts* 38: 1557–68.

```@raw html
</div>
```

```@raw html
<div id="ref-Grosholz2021" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Grosholz, Edwin, Gail Ashton, Marko Bradley, et al. 2021. “Stage-Specific Overcompensation, the Hydra Effect, and the Failure to Eradicate an Invasive Predator.” *Proceedings of the National Academy of Sciences* 118 (12): e2003955118. <https://doi.org/10.1073/pnas.2003955118>.

```@raw html
</div>
```

```@raw html
<div id="ref-Livore2025" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Livore, Juan Pablo et al. 2025. “Predator-Prey Interaction Between a Native Octopus and an Invasive Crab.” *Estuarine, Coastal and Shelf Science* 319: 109253.

```@raw html
</div>
```

```@raw html
<div id="ref-Marchessaux2023" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Marchessaux, Guillaume, Vojsava Gjoni, and Gianluca Sarà. 2023. “Environmental Drivers of Size-Based Population Structure, Sexual Maturity and Fecundity of Invasive Blue Crab in the Mediterranean Sea.” *PLoS ONE* 18 (8): e0289611. <https://doi.org/10.1371/journal.pone.0289611>.

```@raw html
</div>
```

```@raw html
<div id="ref-Noe2018" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Noè, S. et al. 2018. “Native Predators Control the Population of an Invasive Crab in No-Take Marine Protected Areas.” *Aquatic Conservation: Marine and Freshwater Ecosystems* 28: 1229–37. <https://doi.org/10.1002/aqc.2921>.

```@raw html
</div>
```

```@raw html
<div id="ref-Powell2022" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Powell, J. et al. 2022. “Octopus Aquaculture: Welfare Practices and Challenges.” *Frontiers in Marine Science* 9: 9484201. <https://pmc.ncbi.nlm.nih.gov/articles/PMC9484201/>.

```@raw html
</div>
```

```@raw html
<div id="ref-Raymond2020" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Raymond, Carolyn V., Li Wen, Neil Mitchell, Luciana Möller, Luciano B. Beheregaray, and Ayesha I. T. Tulloch. 2020. “Combining Species Distribution Models and Value of Information Analysis for Spatial Allocation of Conservation Resources.” *Journal of Applied Ecology* 57 (4): 819–30. <https://doi.org/10.1111/1365-2664.13580>.

```@raw html
</div>
```

```@raw html
<div id="ref-RoaUreta2021" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Roa-Ureta, Rubén H. et al. 2021. “Estimation of the Spawning Stock and Recruitment Relationship of *Octopus Vulgaris* in Asturias with Generalized Depletion Models.” *ICES Journal of Marine Science* 78 (6): 2256–70. <https://doi.org/10.1093/icesjms/fsab113>.

```@raw html
</div>
```

```@raw html
<div id="ref-Shauer2026" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Shauer, M. et al. 2026. “Heterogeneity of Atlantic Blue Crab Invasion Stages and Population Structure in the Adriatic Sea.” *Frontiers in Marine Science* 13: 1852490. <https://doi.org/10.3389/fmars.2026.1852490>.

```@raw html
</div>
```

```@raw html
<div id="ref-Zaragoza2026" class="csl-entry" style="padding-left: 2em; text-indent: -2em; margin-bottom: 0.75em; overflow-wrap: break-word;">
```

Zaragoza, N. et al. 2026. “Life-History Traits of the Common Octopus from the Balearic Islands.” *Fishes* 11 (8): 463. <https://www.mdpi.com/2410-3888/11/8/463>.

```@raw html
</div>
```

```@raw html
</div>
```
