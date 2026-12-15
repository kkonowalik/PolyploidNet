# PolyploidNet 0.2.0

* Input files are read with an explicit encoding, so results no longer depend
  on the locale.
* New `root_gene_trees()` roots gene trees on the alleles of an outgroup
  species (outgroup clade, else the first outgroup allele; trees without an
  outgroup allele are left alone) and records what was done in a `"rooting"`
  attribute. Node labels (e.g. MrBayes posteriors) are kept on the right
  nodes.
* `check_alleles()` notes polytomies and unrooted gene trees; polytomies are
  never resolved.
* The package has a sole author, and a `CITATION` pointing to Oberprieler et
  al. (2017).
* Step 2 runs each distinct assignment only once (duplicates are removed).
* `extra_lineages` is now the score of the returned rooted tree;
  PhyloNet's own score is in `phylonet_extra_lineages`.
* Results gain a `notes` field.
* Step files are named by index rather than by species name.
* Continuous integration on Linux, macOS and Windows (R release and R 4.1).

# PolyploidNet 0.1.0

* First version.
