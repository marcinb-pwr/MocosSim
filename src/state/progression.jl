struct Progression
  severity::Severity
  # times given with respect to the infection time
  # Legacy field for the latent period, ending at onset of infectiousness.
  incubation_time::Union{Missing, TimeDiff}
  mild_symptoms_time::Union{Missing,TimeDiff}
  severe_symptoms_time::Union{Missing,TimeDiff}
  #critical_symptoms_time::Float32
  # End of infectiousness for surviving cases, measured from infection.
  recovery_time::Union{Missing,TimeDiff}
  death_time::Union{Missing, TimeDiff}
  #Progression(severity::Severity, incubation_time::Real, mild_time::Real, severe_time::Real, recovery_time) = incubation < mild_time < severe_time < recovery_time
end

Progression() = Progression(UndefinedSeverity, missing, missing, missing, missing, missing)

# Keep stored fields compatible with existing Launcher output.
latent_period(p::Progression) = p.incubation_time
infectiousness_end_time(p::Progression) = p.recovery_time
