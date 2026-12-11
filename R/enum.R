# Family and link codes, as stored in the data list and read by the RTMB
# objective. Saved fits store these codes, so don't renumber them.

.valid_family <- c(
  gaussian = 0,
  binomial = 1,
  tweedie  = 2,
  poisson  = 3,
  Gamma    = 4,
  nbinom2  = 5,
  lognormal= 6,
  student  = 7,
  Beta     = 8,
  truncated_nbinom2  = 9,
  nbinom1  = 10,
  truncated_nbinom1  = 11,
  censored_poisson  = 12,
  gamma_mix = 13,
  lognormal_mix = 14,
  nbinom2_mix = 15,
  gengamma = 16,
  betabinomial = 17,
  ordbeta = 18,
  censored_betabinomial = 19,
  censored_binomial = 20,
  censored_nbinom1 = 21,
  censored_nbinom2 = 22,
  compois = 23,
  stdcurve = 24
)
.valid_link <- c(
  identity = 0,
  log      = 1,
  logit    = 2,
  inverse  = 3,
  cloglog  = 4
)
