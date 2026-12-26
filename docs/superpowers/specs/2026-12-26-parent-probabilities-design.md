# Probabilities of the parents (version 0.6.0): design

Date: 2026-12-26
Status: proposal approved, with the additions under "Intent"

## Intent

`infer_parents()` (0.5.0) analyses one polyploid at a time and compares the best
trees with one, two, ... parents. Its support values are honest but too cautious,
and in the *Leucanthemopsis* data three of four polyploids stayed "uncertain". The
user wants to see how probable each possible parent is, how sure this is, and
wants the evidence that was ignored so far to be used:

- the other polyploids. Lower ploidies normally come first, but 8x can be 4x + 4x
  or 6x + 2x, and there are uneven ploidies, so all scenarios should be tried; the true
  one should appear most often, and this gives the probability;
- parents that were not sampled or are extinct;
- diploids that are hybrids themselves.

Time matters, but it is not the main criterion.

Added by the user while this was being built:

- a chart like a building: diploids on the top floor, tetraploids below, then hexaploids, ...,
  with lines whose width is the probability, and numbers for the probability and the
  confidence; also a tree or network, and the present chart per polyploid;
- a good way to deal with several accessions of a species: a summary for the species, and
  each accession separately, because differences can mean a taxonomic problem or
  several origins.

## Approaches

1. **One polyploid after the other, lower ploidies first**, with `infer_parents()`.
   Fast. But an early error is carried on, and the order must be assumed.
2. **All possible scenarios one by one**, each with its best tree. The number of
   scenarios explodes: there are thousands for one hexaploid and ten diploids.
3. **One tree with all species, sampled in proportion to its probability**
   (reversible-jump MCMC). Scenarios are visited as often as they are probable; no
   order is assumed; every question is a count of samples. Slower. *Chosen.*

## Parts

- `src/coal_mcmc.cpp`: the sampler. The likelihood of 0.5.0 sums over all
  assignments of the alleles of one polyploid. For several polyploids the sum is
  impossible, so they take turns: the alleles of one are summed while its lineages
  change; then they are assigned at random with their exact probabilities; then
  everything else in the tree changes. With more than five alleles per locus,
  five random ones are summed at a time. Related polyploids can also exchange their
  lineages together at a locus: otherwise a 4x and its 8x descendant, one at a time,
  could hardly change to the other way round.
- `parent_probabilities()`: probabilities of auto/allo, of the number of parents, of every
  possible parent, of groups of relatives, of combinations of parents, of
  polyploids as parents, of unsampled parents and of hybrids among the diploids.
- Two kinds of confidence besides the probability: the differences between
  independent chains (`error`), and the results without each of the loci (`leave_out`).
- `loci_needed()`: how clear would the answer be with more loci?

## Decisions

- **Prior:** every number of different parents is equally probable. This is what the
  probabilities are relative to; the column `prior` shows it for every row. A
  polyploid descends from another one with probability 0.5 (`polyploid_prior`), whatever
  the number of its lineages. Otherwise parents with several different genomes would have a
  great disadvantage: more lineages must be in the right place (found with an 8x
  from 6x + 2x). The sampler finds the necessary factors in a chain without data.
- **A polyploid as a parent** must give all its parental lineages, and its gametes must
  fit: 4x can be a parent of 6x, but also of 3x; 3x only after doubling. If it cannot be
  a parent, only "shares a lineage" is reported, because gene trees do not show the
  direction. If several polyploids are equally close, the parent is "a relative of" them.
- **Accessions** of a polyploid species are separate polyploids in one tree. As possible parents
  of others they are one taxon. A common origin means that each lineage of one accession has its
  closest relative in another one, with no other species in between; its prior is 0.5
  (`origin_prior`). For a clearer answer, pool the accessions if they agree.
- **Unsampled parents:** a lineage whose closest relatives are several species
  branched off before they separated. A parent that is the sister of a sampled species cannot be
  told from this species; the length of the branch (`split`) is a hint.
- **Hybrid diploids** have two lineages with estimated shares. Off by default,
  because it adds many possibilities.
- **Charts:** `"floors"` shows only *direct* parents, so that a hexaploid from a tetraploid hangs
  below the tetraploid. Relatives that were not sampled are dashed. Lines that skip a floor get a place of
  their own there. The confidence is the range without one of the loci, or between the accessions.
- `infer_parents()` stays: it is fast, and the only way above about 12x.

## Checks

- Without data, the sampler must return the prior.
- Data simulated from the prior: probabilities must be equal to the frequencies of
  the truth (calibration).
- A second way to the same probabilities: trees from the prior, weighted by the
  likelihood of the separately tested engine.
- Simulations of all kinds of origin, the data of the comparison with other
  programs, and *Leucanthemopsis*.
- An independent review.
