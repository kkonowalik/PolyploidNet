# Plan: comparing PolyploidNet with newer polyploid phylogenetics tools

Date: 2026-12-15. Status: carried out on 2026-12-23 for the programs that work on
gene trees; the results are in [`docs/tool-comparison.md`](../tool-comparison.md).
homologizer and AlloppNET, which work on alignments, were not run.

Corrections of 2026-12-23: PhyloNet 3.8.5 with `InferNetwork_MP_Allopp` is
available at <https://github.com/NakhlehLab/PhyloNet/releases>. It does not need
an assignment of the alleles, and `infer_network_phylonet()` runs it. PhyNetPy
is under the MIT licence (PyPI). PolyploidNet no longer needs PhyloNet, and
simulated gene trees can be made with `simulate_gene_trees()`.

## Why

PolyploidNet re-implements the 2017 permutation/MDC method. Since 2017,
several tools address the same or neighbouring questions. Before investing
in new features we need to know:

1. Where PolyploidNet is the right tool, and where users should use
   something else.
2. Which ideas are worth adopting rather than reinventing, such as
   consensus over posterior samples, network folding and heuristic search.
3. How PolyploidNet's results and run times compare on the same data.

The outputs are a one-page comparison for users (README and vignette
section "Which tool when?") and a reproducible benchmark.

## Tools in scope

| Tool | Year, reference | Input | Assigns homoeologs? | Output | Criterion | Implementation, licence |
|---|---|---|---|---|---|---|
| **PolyploidNet** | this package; method: Oberprieler et al. 2017, *MEE* 8:835 | gene trees (+ allele table) | yes, by exhaustive permutation | MUL species tree | MDC (PhyloNet) | R + PhyloNet 3.8.2; GPL ≥ 3 |
| **AllCoPol** | Lautenschlager, Wagner & Oberprieler 2020, *BMC Bioinf.* 21:441 | rooted gene trees, preferably **posterior samples** (e.g. 100 per locus) | yes, by **tabu search** | subgenome species tree + allele partition; consensus over replicate runs | MDC (PhyloNet Infer_ST_MDC) | Python ≥ 3.5 + PhyloNet ≥ 3.6; MIT; github.com/AGOberprieler/allcopol |
| **MPAllopp** (PhyloNet `InferNetwork_MP_Allopp`) | Yan, Cao, Liu, Ogilvie & Nakhleh 2022, *Syst. Biol.* 71:706 | gene tree topologies (polyploid alleles labelled) | no; none is needed | species **network** with allopolyploid reticulations | MDC on networks | PhyloNet 3.8.5 (Java) |
| **Polyphest** | Yan, Cao & Nakhleh 2024, *Bioinformatics* 40(S2):ii20 | multilabeled gene trees | no; gives the number of copies of each species | consensus MUL-tree, then **folded into a network** | clustering/compatibility (extends PADRE to ILS) | github.com/NakhlehLab/Polyphest (Python; MIT) |
| **GRAMPA** | Thomas, Ather & Hahn 2017, *Syst. Biol.* 66:1007 | gene trees with duplications | no; reconciliation-based | best MUL-tree (auto- vs allopolyploidy, WGD placement) | gene-tree/MUL-tree reconciliation (duplication + loss) | Python |
| **homologizer** | Freyman, Johnson & Rothfels 2023, *MEE* 14:1230 | **alignments** per locus + an initial phasing | yes, Bayesian (MCMC over phasings) | posterior of phasings + gene/species trees | likelihood/Bayes (RevBayes) | RevBayes scripts |
| **AlloppNET** | Jones, Sagitov & Oxelman 2013, *Syst. Biol.* 62:467 | alignments | yes, within MCMC | allotetraploid network (tetraploids only) | Bayesian MSC | BEAST 1 |
| **PADRE / Dendroscope** | Huber et al. 2006; Lott et al. 2009; Huson & Scornavacca 2012 | MUL-tree | no | network from a MUL-tree (no ILS model) | combinatorial | Java |
| **PhyNetPy** | Kessler & Nakhleh, v0.7.0 (2025), no paper yet | gene trees, alignments, biallelic markers | not stated | networks | MDC, likelihood, pseudo-likelihood, Bayesian; "Allopolyploid" model | Python (pip); MIT |

Out of scope:
- **PhyloNet-HMM** (Liu et al. 2014, *PLoS Comput. Biol.*): it detects introgression along genome alignments, which is a different question.
- **Diploid-only network methods** such as SNaQ and SpeciesNetwork: mentioned in the docs only.

## Comparison axes

1. Question answered: assignment of alleles to subgenomes; MUL-tree; network; detecting polyploidy events.
2. Input required: alignments vs gene trees vs multilabeled gene trees; phasing needed; rooted gene trees needed.
3. Gene-tree uncertainty: point estimate, posterior sample, or sets of trees.
4. Ploidy levels supported (4x only, any even level), and multiple accessions per species.
5. Statistical framework: parsimony (MDC), likelihood or Bayesian; how support is reported.
6. Scalability: run time against ploidy, number of loci, number of taxa and number of trees per locus.
7. Practicalities: installation, operating systems, maintenance status, licence, documentation, and how easily R users can call it.

## Benchmark data

1. **Published example** (`inst/extdata/example.txt`): every tool that accepts gene trees.
2. ***Leucanthemopsis*** (`Input_Mainz.txt`): real data with 4x and 6x polyploids, unrooted MrBayes trees and polytomies.
3. **AllCoPol's *Leucanthemum* data set**, if it is in the AllCoPol repository or its Dryad deposit: this allows a direct comparison with the closest relative.
4. **Simulations** repeating the design of the 2017 paper (three topological scenarios × t2 × Ne × 2/6/10 genes, 100 replicates), with the truth known. Gene trees would be simulated with PhyloNet `SimGTinNetwork`, which is already in the jar we use, so no new dependency. A second set with 6x polyploids and with estimated rather than true gene trees would also be useful.

Metrics:
- correct parentage (the score in the 2017 paper);
- Robinson–Foulds distance of the MUL-tree to the truth;
- whether the network topology is correct (for network-producing tools);
- run time;
- failure rate.

## Steps

1. **Verify availability** (½ day): install AllCoPol and Polyphest; check whether `InferNetwork_MP_Allopp` is downloadable anywhere (ask the Nakhleh lab or check the PhyloNet source); and check the GRAMPA and homologizer requirements. Remove any tool that cannot be run, and say why.
2. **Feature comparison table** (1 day): fill the table above from the papers and documentation, and mark each cell as verified or claimed.
3. **Runs on real data** (2–3 days): datasets 1–3 with each runnable tool, using scripts kept under `inst/benchmarks/` (or a separate repository if they need Python or RevBayes).
4. **Simulation benchmark** (3–5 days, mostly CPU time): generate the gene trees once, then run PolyploidNet, AllCoPol and MPAllopp/Polyphest if available. The cost is about 100 replicates × 36 scenario combinations per tool, so it should run on a cluster or in parallel.
5. **Write-up** (1–2 days):
   - a user-facing "Which tool when?" section in the README and vignette;
   - a longer `docs/tool-comparison.md` with tables and figures;
   - a list of ideas to adopt, which feeds the improvements plan.

## Questions for you

- Do you have contact with the AllCoPol authors? It is the direct successor of the 2017 method, from the same group. A joint comparison, or making the two tools interoperable, may be better than competing.
- Do you have access to a cluster for the simulation benchmark, or should it stay small enough for a laptop?
- Is a publication possible later? The comparison could become an applications note. If so, the benchmark design should be fixed before the runs start.

## Sources

- Oberprieler et al. 2017, doi:10.1111/2041-210X.12694
- AllCoPol: doi:10.1186/s12859-020-03750-9; https://github.com/AGOberprieler/allcopol
- MPAllopp: doi:10.1093/sysbio/syab081
- Polyphest: doi:10.1093/bioinformatics/btae390; https://github.com/NakhlehLab/Polyphest
- homologizer: doi:10.1111/2041-210X.14072; https://github.com/wf8/homologizer
- AlloppNET: Jones et al. 2013, *Syst. Biol.* 62:467–478
- PhyNetPy: https://phylogenomics.rice.edu/html/phynetpy.html
- PhyloNet command list: https://phylogenomics.rice.edu/html/phylonetCommands.html
- PhyloNet-HMM: https://phylogenomics.rice.edu/html/phyloHMM.html
