# Skip slow tests. 'snapshots' are the vdiffr snapshots of the test: testthat
# deletes those of a skipped test as unused unless they are announced.
skip_slow <- function(message = "Slow test skipped", snapshots = NULL) {
  run <- if (exists("run_slow_tests", envir = .GlobalEnv)) {
    get("run_slow_tests", envir = .GlobalEnv)
  } else {
    identical(Sys.getenv("RUN_SLOW_TESTS"), "true")
  }
  if (!run) {
    local_edition(3) # announce_snapshot_file() needs it; reverts on exit
    for (snapshot in snapshots) {
      announce_snapshot_file(name = paste0(snapshot, ".svg"))
    }
    skip(message)
  }
}
