@testset "Incubation by strain" begin
  make(r) = MocosSim.make_progression_params(1., 1., 1.; incubation_period_ratio=r)
  base = MocosSim.make_progression_params(1., 1., 1.)
  alt = make([1, 1, 1, 0.75])
  @test base.incubation_period_ratio == (1.,1.,1.,1.)
  for bad in ([1], [1,1,1,0], [1,1,1,-1], [1,1,1,NaN], [1,1,1,Inf], Any[1,1,1,true])
    @test_throws ArgumentError make(bad)
  end
  for s in instances(MocosSim.StrainKind)
    a, b = MersenneTwister(46), MersenneTwister(46)
    # Immune episodes are mild in this sampler.
    x = MocosSim.sample_progression(a, base, 30, true, true, 0., s)
    y = MocosSim.sample_progression(b, alt, 30, true, true, 0., s)
    @test rand(a) == rand(b)
    if s == MocosSim.OmicronStrain
      @test Float64(y.mild_symptoms_time) ≈ 0.75 * Float64(x.mild_symptoms_time) atol=3e-5
      @test Float64(y.incubation_time) ≈ 0.75 * Float64(x.incubation_time) atol=3e-5
      @test Float64(y.recovery_time-y.mild_symptoms_time) ≈ Float64(x.recovery_time-x.mild_symptoms_time) atol=4e-5
    else
      @test x === y
    end
  end
  @test isequal(MocosSim.scale_to_onset(0.5, 2., missing, 4., missing, 8.),
                (1., missing, 2., missing, 6.))
  @test isequal(MocosSim.scale_to_onset(2., 2., 4., 7., 9., missing),
                (4., 8., 11., 13., missing))
end
