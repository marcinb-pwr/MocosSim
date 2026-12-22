@testset "Household timing" begin
  draw = MocosSim.household_delay
  a, b = MersenneTwister(46), MersenneTwister(46)
  lo, hi = MocosSim.TimeDiff(4), MocosSim.TimeDiff(20)
  for _ in 1:32
    @test draw(a, :uniform, lo, hi) == rand(b, MocosSim.Uniform(0, hi - lo))
  end
  @test_throws ArgumentError draw(a, :unknown, lo, hi)
  @test ismissing(MocosSim.latent_period(MocosSim.Progression()))
  @test ismissing(MocosSim.infectiousness_end_time(MocosSim.Progression()))
  for (start, stop) in [(4., 20.), (5., 5.0001), (12., 15.)]
    delays = [draw(a, :hart_gamma, start, stop) for _ in 1:4096]
    @test all(d -> 0 <= d <= stop - start, delays)
    # Conditional CDF at the middle of the window, on the infection clock.
    F(t) = MocosSim.cdf(MocosSim.HOUSEHOLD_GI, t)
    expected = (F((start + stop)/2) - F(start)) / (F(stop) - F(start))
    @test count(d -> d <= (stop-start)/2, delays) / length(delays) ≈ expected atol=0.04
  end
end
