# Skip slow tests
skip_slow <- function(message = "Slow test skipped") {
  run <- if (exists("run_slow_tests", envir = .GlobalEnv)) {
    get("run_slow_tests", envir = .GlobalEnv)
  } else {
    identical(Sys.getenv("RUN_SLOW_TESTS"), "true")
  }
  if (!run) {
    announce_on_skip(skip(message))
  }
}
