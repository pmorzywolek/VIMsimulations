# Called automatically by run_empirical.R when the default synthetic CSV is absent.
# These artificial values are unrelated to real trial records.
make_synthetic_data <- function(raw_data_path) {
  set.seed(803)
  n <- 597L  # All synthetic patients satisfy the analysis inclusion criteria.
  # Simulate on the model scale, then store the titers on their original scale.
  baseline_titer <- rnorm(n)
  age <- rnorm(n)
  bmi <- rnorm(n)
  # Include every country and both sexes in the retained cohort. Randomize
  # their order so the categories are not determined by participant order.
  country <- sample(rep(c(1, 2, 4, 6, 7, 9, 10), length.out=n))
  binding <- 0.5 * baseline_titer + rnorm(n, sd=0.85)
  sex <- sample(rep(0:1, length.out=n))
  treatment <- rbinom(n, 1, 0.5)
  tau <- 2 - 1.3*baseline_titer + 0.65*(country == 1) +
    0.35*age*baseline_titer + 0.2*bmi + 0.2*binding + 0.25*sex
  log_day43 <- 2 + 0.55*baseline_titer + 0.35*binding +
    treatment*tau + rnorm(n, sd=0.65)

  dt <- data.frame(
    Ptid=sprintf("SIM%04d", seq_len(n)),
    Day43pseudoneutid50_BA.1=10^log_day43,
    Trt=treatment,
    Sex=ifelse(sex == 1L, "Female", "Male"),
    Age=45 + 10*age,
    BMI=27 + 3*bmi,
    Country=country,
    Bpseudoneutid50_BA.1=10^(2 + baseline_titer),
    BbindSpike_omicron=10^(3 + binding),
    Day43bindSpike_omicron=10^(3 + binding + treatment + rnorm(n, sd=0.3)),
    Perprotocol=1L, Bserostatus=1L, ph2.D43.nAb=TRUE,
    Trialstage=2L, ph2.D43.bAb=1L
  )

  write.csv(dt, raw_data_path, row.names=FALSE)

  message("Created ", nrow(dt), " synthetic records in ", raw_data_path)
  invisible(raw_data_path)
}
