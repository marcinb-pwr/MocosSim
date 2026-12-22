using DataFrames

@testset "Hospitalization multipliers by age" begin
  # Recover the exact distribution without Monte Carlo noise. An alias entry is
  # only initialized for a column whose acceptance probability is below one.
  function probabilities(sampler)
    n = length(sampler.nonalias_probs)
    result = zeros(n)
    for (i, p) in enumerate(sampler.nonalias_probs)
      result[i] += min(p, 1) / n
      if p < 1
        result[sampler.alias_indices[i]] += (1-p) / n
      end
    end
    result
  end

  build(factors) = MocosSim.make_progression_params(1.0, 1.2, 0.9;
    hospitalization_multiplier_by_age=factors).dist_severity_by_age
  factors = Dict("00_14"=>0.0, "15_34"=>0.6, "35_59"=>0.7, "60_79"=>1.1, "80_plus"=>0.8)
  scaled = build(factors)
  partial = build(Dict("15_34"=>0.6))
  baseline = MocosSim.make_progression_params(1.0, 1.2, 0.9).dist_severity_by_age
  neutral = build(Dict(k=>1 for k in keys(factors)))
  @test size(scaled) == (MocosSim.max_age_hosp, 2)
  for (sex, table) in enumerate((MocosSim.hospitalization_men_probs, MocosSim.hospitalization_women_probs))
    for idx in eachindex(table)
      age = idx - 1
      multiplier = age < 15 ? 0.0 : age < 35 ? 0.6 : age < 60 ? 0.7 : age < 80 ? 1.1 : 0.8
      p = table[idx] * 1.2 * multiplier
      q = MocosSim.critical_probs[idx] * 0.9
      @test probabilities(scaled[idx, sex]) ≈ [0, 1-p, p*(1-q), p*q]
      @test probabilities(baseline[idx, sex]) == probabilities(neutral[idx, sex])
      expected = 15 <= age <= 34 ? scaled : baseline
      @test probabilities(partial[idx, sex]) == probabilities(expected[idx, sex])
    end
  end

  population = DataFrame(household_index=[1,1], attending_school=[1,0],
    school_index=[1,0], class_index=[1,0], age=[14,95], gender=[0,1], ishealthcare=[false,false])
  params = MocosSim.load_params(population=population,
    hospitalization_multiplier_by_age=Dict("00_14"=>0, "80_plus"=>0))
  dist = params.progression_params.dist_severity_by_age
  @test probabilities(dist[15, 1]) == [0, 1, 0, 0]
  @test MocosSim.sample_severity(MersenneTwister(4), 95, true, false, dist) == MocosSim.Mild

  for invalid in (nothing, [1, 1, 1, 1, 1], Dict("00_15"=>1), Dict("80_plus"=>2))
    @test_throws ArgumentError build(invalid)
  end
  for invalid in (-0.1, NaN, Inf, true, "0.64", nothing)
    @test_throws ArgumentError build(Dict("35_59"=>invalid))
  end
end
