# Jars are faked: known versions are recognised by their MD5 sum.
fake_versions <- function(dir) {
  v <- c("3.8.5", "3.8.2")
  src <- file.path(dir, paste0("src_", v, ".jar"))
  for (i in 1:2) writeLines(paste("jar", v[i]), src[i])
  data.frame(version = v, md5 = unname(tools::md5sum(src)), mdc = c(FALSE, TRUE), network = c(TRUE, FALSE),
             url = paste0("file://", if (.Platform$OS.type == "windows") "/", normalizePath(src, "/")), src = src,
             stringsAsFactors = FALSE)
}

test_that("a jar that cannot do the job is replaced by an installed one, or explained", {
  skip_if(Sys.which("java") == "", "java not available")
  d <- tempfile("jars_"); dir.create(d); store <- file.path(d, "store"); dir.create(store)
  fv <- fake_versions(d)
  local_mocked_bindings(.pn_versions = fv, phylonet_dir = function() store)
  old <- options(PolyploidNet.phylonet = NULL); on.exit(options(old), add = TRUE)
  expect_equal(phylonet_jar(fv$src[2], need = "mdc"), normalizePath(fv$src[2]))
  expect_equal(phylonet_jar(fv$src[1], need = "network"), normalizePath(fv$src[1]))
  expect_error(phylonet_jar(fv$src[1], need = "mdc"), "install_phylonet\\(\"3.8.2\"\\)")
  expect_error(phylonet_jar(fv$src[2], need = "network"), "install_phylonet\\(\"3.8.5\"\\)")
  file.copy(fv$src, file.path(store, paste0("PhyloNet_", fv$version, ".jar")))
  expect_equal(basename(phylonet_jar(fv$src[1], need = "mdc")), "PhyloNet_3.8.2.jar")
  expect_equal(basename(phylonet_jar(fv$src[2], need = "network")), "PhyloNet_3.8.5.jar")
  # an unknown jar given by the user is used as it is
  own <- file.path(d, "own.jar"); writeLines("own", own)
  expect_equal(phylonet_jar(own, need = "network"), normalizePath(own))
})

test_that("install_phylonet checks what it downloads", {
  d <- tempfile("jars_"); dir.create(d); store <- file.path(d, "a", "b")
  fv <- fake_versions(d)
  local_mocked_bindings(.pn_versions = fv)
  expect_message(p <- install_phylonet(c("3.8.5", "3.8.2"), dir = store), "installed")
  expect_equal(unname(tools::md5sum(p)), fv$md5)
  expect_error(install_phylonet("9.9"), "must be one of: 3.8.5, 3.8.2")
  # a different file at the address is not installed
  writeLines("something else", fv$src[1])
  bad <- file.path(d, "c")
  expect_error(suppressWarnings(install_phylonet("3.8.5", dir = bad)), "different MD5")
  expect_length(list.files(bad), 0)
  # already there: not downloaded again
  file.remove(fv$src)
  expect_no_error(suppressMessages(install_phylonet("3.8.2", dir = store)))
  expect_error(suppressWarnings(install_phylonet("3.8.2", dir = bad)), "Could not download")
})

test_that("a path that does not exist is named together with its origin", {
  withr_env <- Sys.getenv("PHYLONET_JAR", NA)
  on.exit(if (is.na(withr_env)) Sys.unsetenv("PHYLONET_JAR") else Sys.setenv(PHYLONET_JAR = withr_env), add = TRUE)
  old <- options(PolyploidNet.phylonet = NULL); on.exit(options(old), add = TRUE)
  Sys.setenv(PHYLONET_JAR = "/no/such/file.jar")
  expect_error(phylonet_jar(), "PHYLONET_JAR points to a file that does not exist: /no/such/file.jar", fixed = TRUE)
  expect_error(phylonet_jar("nope.jar"), "`jar` points to", fixed = TRUE)
})

test_that("damaged jars are not used", {
  d <- tempfile(); dir.create(d)
  writeLines("x", file.path(d, "PhyloNet_3.8.5.jar"))
  local_mocked_bindings(phylonet_dir = function() d)
  expect_warning(f <- installed_jars(), "damaged")
  expect_length(f, 0L)
})
