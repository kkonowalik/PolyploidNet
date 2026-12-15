test_that("parser reads 3.5.0 and 3.8.2 outputs identically", {
  a <- parse_phylonet_output(readLines(fixture("pn350", "T_step2.txt")), 512)
  b <- parse_phylonet_output(readLines(fixture("pn382", "T_step2.txt")), 512)
  expect_equal(a$extra_lineages, b$extra_lineages)
  expect_equal(min(a$extra_lineages), 33)
  expect_equal(sum(a$extra_lineages == 33), 2)
})

test_that("parser ignores stray lines and reads the _Time form", {
  x <- c("Picked up JAVA_TOOL_OPTIONS: x", "", "Infer_ST_MDC_Time (g1) -a <A:a1>",
         "(O:0,(A:1,B:1):2):0; 8 extra lineages in total")
  r <- parse_phylonet_output(x, 1)
  expect_equal(r$extra_lineages, 8)
  expect_equal(r$tree, "(O:0,(A:1,B:1):2):0;")
  x2 <- sub("8 extra", "8.0 extra", x)
  expect_equal(parse_phylonet_output(x2, 1)$extra_lineages, 8)
})

test_that("parser errors on a count mismatch", {
  expect_error(parse_phylonet_output(readLines(fixture("pn350", "T_step1.txt")), 31),
               "expected 31.*Infer_ST_MDC")
  expect_error(parse_phylonet_output(c("Infer_ST_MDC (g1) -a <A:a1>", "(A,B);"), 1),
               "no score.*Infer_ST_MDC")
})

test_that("parser errors on a block without tree or score", {
  expect_error(parse_phylonet_output(c("Infer_ST_MDC (g1) -a <A:a1>", "(A,B);"), 1), "no score")
  expect_error(parse_phylonet_output(c("Infer_ST_MDC (g1) -a <A:a1>", " Total number of extra lineages:3"), 1),
               "block 1 has no tree.*Infer_ST_MDC \\(g1\\)")
})

test_that("parser checks the echoed mapping against submitted commands", {
  lines <- readLines(fixture("pn350", "T_step1.txt"))
  cmds <- sub("^Infer_ST_MDC \\(g1\\) -a (<.*>)$", "Infer_ST_MDC(g1) -a \\1;",
              grep("^Infer_ST_MDC", lines, value = TRUE))
  expect_length(cmds, 30)
  r <- parse_phylonet_output(lines, 30, commands = cmds)
  expect_equal(nrow(r), 30)
  expect_match(r$command[1], "^Infer_ST_MDC \\(g1\\)")
  cmds[7] <- sub("O1,O2", "O2,O1", cmds[7])
  expect_error(parse_phylonet_output(lines, 30, commands = cmds),
               "block 7 does not match.*first 20 lines.*Infer_ST_MDC \\(g1\\)")
})

test_that("parser rejects an echoed line without a mapping when commands are given", {
  x <- c("Infer_ST_MDC (g1)", "(O,(A,B)); 3 extra lineages in total")
  expect_equal(parse_phylonet_output(x, 1)$extra_lineages, 3)
  expect_error(parse_phylonet_output(x, 1, commands = "Infer_ST_MDC(g1);"),
               "block 1 has no species-allele mapping")
})

test_that("DeepCoalCount_tree commands and output", {
  expect_equal(deepcoal_command("mul", c("g1", "g2"), list(A = c("a1", "a2"), B = "b1", C = character(0))),
               "DeepCoalCount_tree {mul} (g1,g2) -a <A:a1,a2;B:b1>;")
  out <- c("Picked up _JAVA_OPTIONS: x", "",
           "DeepCoalCount_tree {mul} (g1, g2) -a <A:a1,a2; B:b1>",
           "Species_Tree#1 = (O:1.0,(A:2.0,B:0.0):3.0):0.0;",
           "Total number of extra lineages: 6.0", "")
  r <- parse_deepcoal_output(out, "DeepCoalCount_tree {mul} (g1,g2) -a <A:a1,a2;B:b1>;")
  expect_equal(r$extra_lineages, 6)
  expect_equal(r$tree, "(O:1.0,(A:2.0,B:0.0):3.0):0.0;")
  expect_equal(parse_deepcoal_output(out)$extra_lineages, 6)
  expect_error(parse_deepcoal_output(out, "DeepCoalCount_tree {mul} (g1,g2) -a <A:a1;B:b1,a2>;"),
               "does not match.*first 20 lines")
  expect_error(parse_deepcoal_output(out[-5]), "no score.*DeepCoalCount_tree")
  expect_error(parse_deepcoal_output(out[-4]), "no tree.*DeepCoalCount_tree")
  expect_error(parse_deepcoal_output(c(out, out[3:5])), "2 result blocks; expected 1")
})

test_that("nexus writer adds a comment line and topology-only extra trees", {
  f <- tempfile()
  on.exit(unlink(f))
  trs <- c(g1 = ape::read.tree(text = "((A1:1,A2:1):1,B1:2);"))
  mul <- ape::read.tree(text = "(O:1,(A:2,B:3)0.5:1);")
  write_phylonet_nexus(trs, "x", f, TRUE, comment = "accession: P[1]",
                       extra_trees = list(mul = mul))
  txt <- readLines(f)
  expect_equal(txt[1:2], c("#NEXUS", "[accession: P(1)]"))
  expect_true("Tree g1 = ((A1:1,A2:1):1,B1:2);" %in% txt)
  expect_true("Tree mul = (O,(A,B));" %in% txt)
})

test_that("phylonet_command builds the command string", {
  expect_equal(phylonet_command(c("g1", "g2"), list(A = c("a1", "a2"), B = "b1", C = character(0)), FALSE),
               "Infer_ST_MDC(g1,g2) -a <A:a1,a2;B:b1>;")
  expect_equal(phylonet_command("g1", list(A = "a1"), TRUE),
               "Infer_ST_MDC_Time(g1) -a <A:a1>;")
  expect_error(phylonet_command("g1", list(A = character(0)), FALSE))
})

test_that("nexus writer strips node labels and branch lengths", {
  tr <- ape::read.tree(text = "((A1:1,A2:1)0.95:1,B1:2);")
  trs <- c(g1 = tr)
  f <- tempfile()
  write_phylonet_nexus(trs, "Infer_ST_MDC(g1) -a <A:A1,A2;B:B1>;", f, FALSE)
  txt <- readLines(f)
  expect_true(any(grepl("Tree g1 = ((A1,A2),B1);", txt, fixed = TRUE)))
  expect_equal(txt[1], "#NEXUS")
  expect_true("BEGIN PHYLONET;" %in% txt)
  write_phylonet_nexus(trs, "Infer_ST_MDC_Time(g1) -a <A:A1,A2;B:B1>;", f, TRUE)
  txt <- readLines(f)
  expect_true(any(grepl("Tree g1 = ((A1:1,A2:1):1,B1:2);", txt, fixed = TRUE)))
  expect_error(write_phylonet_nexus(trs, "x", f, TRUE), NA)
  expect_error(write_phylonet_nexus(c(g1 = ape::read.tree(text = "((A,B),C);")), "x", f, TRUE),
               "g1.*branch_lengths")
  expect_error(write_phylonet_nexus(unname(trs), "x", f, FALSE), "name")
})

test_that("missing jar gives a plain message", {
  withr_opt <- options(PolyploidNet.phylonet = NULL)
  on.exit(options(withr_opt))
  expect_error(phylonet_jar("/nonexistent.jar"), "PhyloNet jar not found")
  expect_error(set_phylonet("/nonexistent.jar"), "PhyloNet jar not found")
})

test_that("jar resolution order: argument, option, env var", {
  j1 <- tempfile(fileext = ".jar"); j2 <- tempfile(fileext = ".jar")
  file.create(j1, j2)
  old <- options(PolyploidNet.phylonet = j1)
  on.exit(options(old), add = TRUE)
  skip_if(Sys.which("java") == "", "java not available")
  expect_equal(phylonet_jar(j2), normalizePath(j2))
  expect_equal(phylonet_jar(), normalizePath(j1))
  old_env <- Sys.getenv("PHYLONET_JAR", unset = NA)
  on.exit(if (is.na(old_env)) Sys.unsetenv("PHYLONET_JAR") else Sys.setenv(PHYLONET_JAR = old_env),
          add = TRUE)
  Sys.setenv(PHYLONET_JAR = j2)
  options(PolyploidNet.phylonet = NULL)
  expect_equal(phylonet_jar(), normalizePath(j2))
  # an option pointing to a missing file is an error, not a fall-through
  options(PolyploidNet.phylonet = tempfile(fileext = ".jar"))
  expect_error(phylonet_jar(), "PhyloNet jar not found")
  expect_error(phylonet_jar(tempfile(fileext = ".jar")), "PhyloNet jar not found")
})

test_that("missing Java gives a plain message", {
  j <- tempfile(fileext = ".jar"); file.create(j)
  old <- Sys.getenv("PATH"); on.exit(Sys.setenv(PATH = old))
  Sys.setenv(PATH = "")
  expect_error(phylonet_jar(j), "Java not found on PATH")
})

test_that("unknown jar versions warn once", {
  j <- tempfile(fileext = ".jar"); writeLines(paste("not a jar", runif(1)), j)
  expect_warning(v <- phylonet_version(j), "untested PhyloNet version")
  expect_equal(v, "unknown")
  expect_no_warning(phylonet_version(j))
})

test_that("known jar is recognised", {
  skip_if_no_phylonet()
  expect_equal(phylonet_version(Sys.getenv("PHYLONET_JAR")), "3.8.2")
})

test_that("live run reproduces the shipped final score", {
  skip_if_no_phylonet()
  out <- run_phylonet(fixture("pn350", "final_run_step3.nex"), phylonet_jar(Sys.getenv("PHYLONET_JAR")))
  expect_equal(parse_phylonet_output(out, 1)$extra_lineages, 33)
})

test_that("live run reproduces the shipped step-1 scores", {
  skip_if_no_phylonet()
  out <- run_phylonet(fixture("pn350", "T_step1.nex"), phylonet_jar(Sys.getenv("PHYLONET_JAR")))
  live <- parse_phylonet_output(out, 30)
  ref <- parse_phylonet_output(readLines(fixture("pn350", "T_step1.txt")), 30)
  expect_equal(live$extra_lineages, ref$extra_lineages)
})

test_that("run_phylonet reports a missing input file plainly", {
  skip_if_no_phylonet()
  bad <- tempfile(fileext = ".nex"); writeLines("garbage", bad)
  expect_error(run_phylonet("/nonexistent.nex", phylonet_jar(Sys.getenv("PHYLONET_JAR"))),
               "not found")
})
