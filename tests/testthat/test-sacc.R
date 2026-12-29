for (case in c("addf8", "addf8x6", "a1", "arctic_a0007", "vaiueo2d"))
  test_that(paste("sacc() equals MATLAB:", case), {
    m <- fixture(case)
    r <- sacc(m$x, m$fs)
    expect_identical(r$temporal_positions, m$times)
    expect_identical(r$f0, m$f0)
    expect_parity(r$p_voiced, m$pvx)
    expect_parity(t(r$log_posteriors)[seq(1, length(r$f0), 5), ], m$lobs)
    y <- rsacc:::resample_cpp(m$x, 8000L, as.integer(m$fs), rsacc:::model)
    expect_identical(y[seq(1, length(y), 7)], m$resampled)
  })

test_that("sacc() equals MATLAB at other sampling frequencies", {
  m <- fixture("rates")
  for (fs in c(11025, 12000, 22050, 24000, 32000, 48000, 51200, 88200, 96000, 37800, 7350, 44056)) {
    r <- sacc(m$x, fs)
    expect_identical(r$f0, m[[paste0("f0_", fs)]], label = paste("f0 at", fs))
    # Without a stored filter for resample(), the last bit differs, which SAcC amplifies (see QUIRKS.md)
    expect_parity(r$p_voiced, m[[paste0("pvx_", fs)]], abs = if (fs == 44056) 1e-5 else 1e-12, label = paste("p_voiced at", fs))
  }
})

test_that("short, silent and invalid input is handled", {
  for (n in c(1, 199, 200, 281)) {
    r <- sacc(sin(seq_len(n)), 8000)
    expect_length(r$f0, 1 + max(floor((n - 200) / 80), 0))
    expect_true(all(is.finite(r$log_posteriors)))
  }
  expect_true(all(sacc(numeric(8000), 8000)$f0 == 0))
  expect_error(sacc(c(1, NA), 8000), "finite")
  expect_error(sacc(matrix(0, 10, 2), 8000), "one channel")
  expect_error(sacc(1:10 / 10, 8000.5), "whole")
})

test_that("R's random numbers are left alone", {
  set.seed(1); a <- runif(1)
  set.seed(1); sacc(sin(1:4000 / 9), 8000)
  expect_identical(runif(1), a)
})
