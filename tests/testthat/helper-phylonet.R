skip_if_no_phylonet <- function() {
  testthat::skip_if(Sys.which("java") == "", "java not available")
  testthat::skip_if_not(file.exists(Sys.getenv("PHYLONET_JAR")),
                        "PHYLONET_JAR not set or missing")
}

fixture <- function(...) testthat::test_path("fixtures", ...)
