# Small deterministic inputs from the reviewed native seed campaign.
# Repetition comparisons are within one process, not cross-platform oracles.
native_seed_inputs <- function(code) {
  fixtures <- normalizePath(test_path("fixtures", "native-seed"))
  root <- tempfile("lea-native-seed-")
  dir.create(root)
  old <- getwd()
  had_rng <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_rng) old_rng <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    setwd(old)
    unlink(root, recursive = TRUE)
    if (had_rng) {
      assign(".Random.seed", old_rng, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  for (name in c("tiny.geno", "tiny.lfmm", "tiny.env")) {
    stopifnot(file.copy(file.path(fixtures, paste0(name, ".txt")),
                       file.path(root, name)))
  }
  setwd(root)
  code()
}

native_seed_metadata <- function(project, expected = NULL) {
  seeds <- vapply(project@runs, function(run) {
    expect_type(run@seed, "integer")
    expect_length(run@seed, 1L)
    expect_false(anyNA(run@seed))
    run@seed
  }, integer(1))
  if (!is.null(expected)) expect_identical(unname(seeds), expected)
  invisible(seeds)
}

native_seed_snmf_values <- function(project, run) {
  q <- Q(project, K = 2L, run = run)
  g <- G(project, K = 2L, run = run)
  expect_identical(dim(q), c(30L, 2L))
  expect_identical(dim(g), c(144L, 2L))
  expect_true(all(is.finite(q)))
  expect_true(all(is.finite(g)))
  expect_true(all(q >= -1e-8 & q <= 1 + 1e-8))
  expect_true(all(abs(rowSums(q) - 1) <= 1e-5))
  # Historical diploid G: normalize, clip to [a,b], then C %G (six digits).
  # Invert rounding/clipping to test compatibility with a unit-sum precursor.
  # Unclipped triplets retain the original absolute 1e-5 sum criterion.
  a <- 0.0001
  b <- 1 - a
  expect_true(all(g >= a & g <= b))
  e <- 0.5 * 10^(floor(log10(g)) - 5)
  lo <- g - e
  hi <- g + e
  lo[g == a] <- 0
  hi[g == b] <- 1
  fp <- 16 * .Machine$double.eps
  for (k in seq_len(ncol(g))) {
    triplets <- matrix(g[, k], nrow = 3L)
    affected <- colSums(triplets == a | triplets == b) > 0L
    expect_true(all(abs(colSums(triplets)[!affected] - 1) <= 1e-5))
    expect_true(all(colSums(matrix(lo[, k], nrow = 3L))[affected] <= 1 + fp))
    expect_true(all(colSums(matrix(hi[, k], nrow = 3L))[affected] >= 1 - fp))
  }
  list(Q = q, G = g)
}

native_seed_lfmm_values <- function(project, repetitions) {
  expect_identical(project@n, 30L)
  expect_identical(project@L, 48L)
  expect_identical(project@D, 2L)
  lapply(1:2, function(d) {
    z <- z.scores(project, K = 2L, d = d, all = FALSE)
    p <- lfmm.pvalues(project, K = 2L, d = d, all = FALSE,
                     genomic.control = FALSE, lambda = 1)$pvalues
    expect_identical(dim(z), c(48L, repetitions))
    expect_true(all(is.finite(z)))
    expect_length(p, 48L)
    expect_true(all(is.finite(p) & p >= 0 & p <= 1))
    z
  })
}

test_that("sNMF preserves signed seeds and repeats fixed-seed outputs", {
  native_seed_inputs(function() {
    seeds <- c(42L, 42L, 0L, -2L, -2L, .Machine$integer.max)
    project <- snmf("tiny.geno", K = 2L, seed = seeds, repetitions = 6L,
                    project = "new", iterations = 80L, CPU = 1L)
    expect_length(project@runs, 6L)
    native_seed_metadata(project, seeds)
    saved <- load.snmfProject(paste0(project@projDir, project@snmfProject.file))
    native_seed_metadata(saved, seeds)
    values <- lapply(1:6, function(run) native_seed_snmf_values(project, run))
    expect_identical(values[[1]], values[[2]])
    expect_identical(values[[4]], values[[5]])
  })
})

test_that("LFMM accepts integer seed boundaries and repeats fixed-seed outputs", {
  native_seed_inputs(function() {
    seeds <- c(42L, 42L, 0L, -2L, -2L, .Machine$integer.max)
    project <- lfmm("tiny.lfmm", "tiny.env", K = 2L, seed = seeds,
                    repetitions = 6L, project = "new", all = FALSE,
                    iterations = 100L, burnin = 50L, CPU = 1L)
    expect_length(project@runs, 12L)
    native_seed_metadata(project, rep(seeds, each = 2L))
    values <- native_seed_lfmm_values(project, 6L)
    for (z in values) {
      expect_identical(z[, 1L], z[, 2L])
      expect_identical(z[, 4L], z[, 5L])
    }
  })
})

test_that("both native interfaces handle default, sentinel and NA seeds", {
  native_seed_inputs(function() {
    for (seed_args in list(list(), list(seed = -1L), list(seed = NA_integer_))) {
      set.seed(20261206L)
      sn <- do.call(snmf, c(list(input.file = "tiny.geno", K = 2L,
        project = "new", repetitions = 1L, iterations = 80L, CPU = 1L), seed_args))
      expect_length(sn@runs, 1L)
      sn_seeds <- native_seed_metadata(sn)
      expect_true(all(sn_seeds >= 0L & sn_seeds <= .Machine$integer.max))
      native_seed_snmf_values(sn, 1L)
      lf <- do.call(lfmm, c(list(input.file = "tiny.lfmm",
        environment.file = "tiny.env", K = 2L, project = "new", all = FALSE,
        repetitions = 1L, iterations = 100L, burnin = 50L, CPU = 1L), seed_args))
      expect_length(lf@runs, 2L)
      lf_seeds <- native_seed_metadata(lf)
      expect_true(all(lf_seeds >= 0L & lf_seeds <= .Machine$integer.max))
      expect_identical(lf_seeds[1L], lf_seeds[2L])
      native_seed_lfmm_values(lf, 1L)
    }
  })
})
