skip_if_no_phylonet <- function() {
  testthat::skip_if(Sys.which("java") == "", "java not available")
  testthat::skip_if_not(file.exists(Sys.getenv("PHYLONET_JAR")),
                        "PHYLONET_JAR not set or missing")
}

# PhyloNet >= 3.8.3 for the network method
network_jar <- function() {
  testthat::skip_if(Sys.which("java") == "", "java not available")
  jar <- Sys.getenv("PHYLONET_NETWORK_JAR")
  testthat::skip_if_not(file.exists(jar), "PHYLONET_NETWORK_JAR not set or missing")
  jar
}

fixture <- function(...) testthat::test_path("fixtures", ...)
