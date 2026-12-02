# EcologicalInterfaces adapter verbs across published zoo models.
import EcologicalInterfaces as EI

@testset "EcologicalInterfaces on published zoo models" begin
    SB = CellularAutomataCore.SciMLBase

    @testset "eab_management (deterministic coupled map lattice)" begin
        prob = problem("eab_management"; n = 21, years = 5, seed = 1)
        p_fast = EI.with_parameters(prob, (r0 = 45.0,))
        @test p_fast.p.r0 == 45.0 && prob.p.r0 != 45.0

        p_none = EI.apply_action(p_fast, EI.no_intervention)
        p_ins = EI.apply_action(p_fast, (p = (treatment = :insecticide,),))
        p_gird = EI.apply_action(p_fast, (p = (treatment = :girdling,),))

        s_none = EI.simulate(p_none; rng = Xoshiro(11))
        s_ins = EI.simulate(p_ins; rng = Xoshiro(11))
        s_gird = EI.simulate(p_gird; rng = Xoshiro(11))
        @test s_none isa SB.AbstractSciMLSolution && SB.successful_retcode(s_none)
        @test s_ins isa SB.AbstractSciMLSolution && SB.successful_retcode(s_ins)

        o_none = EI.outcome(p_none, s_none)
        o_ins = EI.outcome(p_ins, s_ins)
        o_gird = EI.outcome(p_gird, s_gird)
        @test keys(o_none) == keys(o_ins) == keys(o_gird)
        @test :phloem in keys(o_none) && :larvae1 in keys(o_none)
        @test all(v -> v isa Real && isfinite(v), values(o_none))
        @test all(v -> v isa Real && isfinite(v), values(o_ins))
        @test o_ins.phloem >= o_none.phloem
    end

    @testset "coffee_rust (stochastic CA + spore callback, CRN)" begin
        prob = problem("coffee_rust"; n = 30, buffer = 5, tspan = 12, seed = 1)
        p_param = EI.with_parameters(prob, (scale = 0.25, spore_infection = 0.4))
        @test p_param.p.scale == 0.25 && p_param.p.spore_infection == 0.4

        p_none = EI.apply_action(p_param, EI.no_intervention)
        p_nospore = EI.apply_action(p_param, (p = (spore_infection = 0.0,),))

        s1 = EI.simulate(p_none; rng = Xoshiro(42))
        s2 = EI.simulate(p_none; rng = Xoshiro(42))
        s3 = EI.simulate(p_none; rng = Xoshiro(99))
        s_ctrl = EI.simulate(p_nospore; rng = Xoshiro(42))

        @test s1.prob.seed == s2.prob.seed == s_ctrl.prob.seed
        @test final_state(s1) == final_state(s2)
        @test s1.prob.seed != s3.prob.seed

        o1 = EI.outcome(p_none, s1)
        o2 = EI.outcome(p_none, s2)
        o_ctrl = EI.outcome(p_nospore, s_ctrl)
        @test o1 == o2
        @test keys(o1) == keys(o_ctrl) == (:coffee, :canopy)
        @test all(v -> v isa Real && isfinite(v), values(o1))
    end

    @testset "bark_beetle_forest (stochastic forest CA, CRN)" begin
        prob = problem(
            "bark_beetle_forest"; n = 40, years = 8, trees = 10, planting_radius = 8,
            seed = 1
        )
        p_param = EI.with_parameters(prob, (mort_adult = 0.02,))
        @test p_param.p.mort_adult == 0.02

        p_harv = EI.apply_action(
            p_param,
            (p = (harvest = true, harvest_start = 1, harvest_age = 5),)
        )
        s1 = EI.simulate(p_param; rng = Xoshiro(7))
        s2 = EI.simulate(p_param; rng = Xoshiro(7))
        s_h = EI.simulate(p_harv; rng = Xoshiro(7))
        @test final_state(s1) == final_state(s2)
        @test s1.prob.seed == s_h.prob.seed
        o1 = EI.outcome(p_param, s1)
        o_h = EI.outcome(p_harv, s_h)
        @test keys(o1) == keys(o_h)
        @test :tree in keys(o1) && :mass in keys(o1) && :beetles in keys(o1)
        @test all(v -> v isa Real && isfinite(v), values(o1))
    end

    if Base.find_package("DecisionAnalysis") !== nothing
        @testset "DecisionAnalysis.outcomes end-to-end" begin
            DA = Base.require(Base.identify_package("DecisionAnalysis"))
            prob = problem("coffee_rust"; n = 30, buffer = 5, tspan = 10, seed = 1)
            draws = (scale = [0.15, 0.3], spore_infection = [0.2, 0.5])
            actions = [
                :bau => EI.no_intervention,
                :suppress_spores => (p = (spore_infection = 0.0,),),
            ]
            tbl = DA.outcomes(prob, actions, draws; replicates = 2, seed = 123, on_error = :throw)
            @test DA.run_counts(tbl).ok == 8
            @test DA.run_counts(tbl).failed == 0
            @test :coffee in DA.outcome_names(tbl)
        end
    end
end
