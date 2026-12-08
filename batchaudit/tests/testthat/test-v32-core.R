test_that("v3.2.1 Core Regression Suite", {

  # T01 Balanced orthogonal -> NEGLIGIBLE
  b1 <- rep(c("B1", "B2"), each = 30)
  c1 <- rep(c("Ctrl", "Treat"), times = 30)
  r1 <- assess_batch_confounding(b1, c1, verbose = FALSE)
  expect_equal(r1$identifiability$status, "IDENTIFIABLE")
  expect_equal(r1$decision$risk_level, "NEGLIGIBLE")

  # T02 Highly unbalanced but full rank -> MODERATE (not CRITICAL)
  b2 <- c(rep("B1", 30), rep("B2", 30))
  c2 <- c(rep("Ctrl", 27), rep("Treat", 3),
          rep("Ctrl", 3),  rep("Treat", 27))
  r2 <- assess_batch_confounding(b2, c2, verbose = FALSE)
  expect_true(r2$identifiability$is_full_rank)
  expect_equal(r2$decision$risk_level, "MODERATE")

  # T03 Complete confounding -> CRITICAL
  b3 <- c(rep("B1", 20), rep("B2", 20))
  c3 <- c(rep("Ctrl", 20), rep("Treat", 20))
  r3 <- assess_batch_confounding(b3, c3, verbose = FALSE)
  expect_equal(r3$identifiability$status, "NON_IDENTIFIABLE")
  expect_equal(r3$decision$risk_level, "CRITICAL")

  # T04 Deterministic local missing group -> PARTIALLY_IDENTIFIABLE + HIGH
  b4 <- rep(c("B1", "B2", "B3"), each = 20)
  c4 <- c(rep(c("Ctrl", "Treat"), each = 10),
          rep(c("Ctrl", "Treat"), each = 10),
          rep("Ctrl", 20))
  r4 <- assess_batch_confounding(b4, c4, verbose = FALSE)
  expect_equal(r4$identifiability$status, "PARTIALLY_IDENTIFIABLE")
  expect_equal(r4$decision$risk_level, "HIGH")
  expect_true("B3" %in% r4$identifiability$single_condition_batches)

  # T05 Two disconnected subgraphs -> CRITICAL
  b5 <- rep(c("B1", "B2", "B3", "B4"), each = 10)
  c5 <- c(rep(c("A", "B"), 10), rep(c("C", "D"), 10))
  r5 <- assess_batch_confounding(b5, c5, verbose = FALSE)
  expect_equal(r5$identifiability$n_components, 2L)
  expect_equal(r5$decision$risk_level, "CRITICAL")

  # T06 Tiny sample does not crash
  r6 <- assess_batch_confounding(
    c("B1", "B1", "B2", "B2"),
    c("Ctrl", "Treat", "Ctrl", "Treat"),
    verbose = FALSE
  )
  expect_true(is.finite(r6$association$v_for_decision))

  # T07 bootstrap < 100 skips CI
  expect_warning(
    r7 <- assess_batch_confounding(
      rep(c("B1", "B2"), each = 10),
      rep(c("Ctrl", "Treat"), times = 10),
      bootstrap = 50, verbose = FALSE
    )
  )
  expect_true(all(is.na(r7$association$ci)))

  # T08 Subject spanning combinations must error
  expect_error(
    assess_batch_confounding(
      c("B1", "B1", "B2", "B2"),
      c("Ctrl", "Treat", "Ctrl", "Treat"),
      subject_id = c("S1", "S1", "S2", "S2"),
      experimental_unit = "subject",
      verbose = FALSE
    )
  )

  # T09 Duplicate sample_id must error
  expect_error(
    assess_batch_confounding(
      c("B1", "B2", "B1", "B2"),
      c("Ctrl", "Treat", "Ctrl", "Treat"),
      sample_id = c("X1", "X2", "X1", "X3"),
      verbose = FALSE
    )
  )

  # T11 Duplicate sample_id in dropped (invalid) rows must NOT error
  expect_warning(
    r11 <- assess_batch_confounding(
      c("B1", "B1", NA, "B2"),
      c("Ctrl", "Treat", "Ctrl", "Treat"),
      sample_id = c("S1", "S2", "S3", "S3"),
      verbose = FALSE
    )
  )
  expect_equal(r11$metadata$n_dropped_missing, 1L)
  expect_equal(r11$metadata$n_analysis_units, 3L)

  # T12 subject_id present -> defaults to subject unit
  r12 <- assess_batch_confounding(
    c("B1", "B1", "B2", "B2"),
    c("Ctrl", "Treat", "Ctrl", "Treat"),
    subject_id = c("S1", "S2", "S3", "S4"),
    verbose = FALSE
  )
  expect_equal(r12$metadata$experimental_unit, "subject")
  expect_equal(r12$metadata$n_analysis_units, 4L)

  # T13 Bootstrap invalid resamples do not abort the function
  # (small n makes many resamples invalid; must still return a full object)
  r13 <- suppressWarnings(assess_batch_confounding(
    c("B1", "B1", "B2", "B2", "B1", "B2"),
    c("Ctrl", "Treat", "Ctrl", "Treat", "Ctrl", "Treat"),
    bootstrap = 100, verbose = FALSE
  ))
  expect_true(inherits(r13, "batch_confounding_assessment"))
  expect_true(is.list(r13$association))
})

test_that("Bootstrap preserves global RNG state", {
  set.seed(2026)
  if (!exists(".Random.seed", envir = .GlobalEnv)) set.seed(2026)
  old_seed <- get(".Random.seed", envir = .GlobalEnv)
  suppressWarnings(
    assess_batch_confounding(
      batch = rep(c("B1", "B2"), each = 20),
      condition = rep(c("Ctrl", "Treat"), times = 20),
      bootstrap = 100,
      verbose = FALSE
    )
  )
  expect_identical(get(".Random.seed", envir = .GlobalEnv), old_seed)
})

test_that("Fixed seed produces identical bootstrap CI", {
  b <- rep(c("B1", "B2", "B3"), each = 15)
  c <- sample(rep(c("Ctrl", "Treat", "Other"), each = 15))
  r1 <- suppressWarnings(assess_batch_confounding(b, c, seed = 99, bootstrap = 100, verbose = FALSE))
  r2 <- suppressWarnings(assess_batch_confounding(b, c, seed = 99, bootstrap = 100, verbose = FALSE))
  expect_equal(r1$association$ci, r2$association$ci)
  expect_equal(r1$association$v_for_decision, r2$association$v_for_decision)
})
