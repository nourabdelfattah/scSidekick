# The session replay example installed with the package (inst/examples/session_replay).
test_that("the session replay example runs and every check matches", {
  skip_on_cran()
  skip_if_not_installed("Seurat"); skip_if_not_installed("digest")
  scr <- system.file("examples/session_replay/run_replay_example.R", package = "scSidekick")
  skip_if_not(nzchar(scr), "replay example not found")
  # the script starts fresh R processes, which load the INSTALLED package
  has_copy <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
    c("--vanilla", "-e", shQuote("cat(nzchar(system.file('examples/session_replay', package = 'scSidekick')))")),
    stdout = TRUE, stderr = FALSE))
  skip_if_not(identical(has_copy, "TRUE"), "installed scSidekick does not contain the example")
  od <- tempfile("replay_example")
  st <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
    c("--vanilla", shQuote(scr), shQuote(od)), stdout = FALSE, stderr = FALSE))
  expect_equal(st, 0L)
  tab <- utils::read.csv(file.path(od, "verification_table.csv"))
  expect_false(any(tab$match == "NO"))
})
