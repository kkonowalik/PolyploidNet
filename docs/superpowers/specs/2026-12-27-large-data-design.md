# Runs that agree, large data sets, scenarios and charts: design of the additions to 0.6.0

Date: 2026-12-27. Extends `2026-12-26-parent-probabilities-design.md`.

## Why

- Two independent runs on *Leucanthemopsis* gave 0.60 and 0.73 for the same parent. This is
  too much: a user cannot know which one to report.
- The next data set (*Leucanthemum*) has ploidies from 2x to 22x, possible hybrids among the
  diploids, several accessions per species and ten loci. It must be possible to calculate, and
  nothing may be excluded to save time, because the right answer could be among it.
- The charts did not show the ploidies, and the network did not show that a polyploid
  comes from another one.

## Goals

1. The chains run until a given standard error is reached (`precision`, default 0.02), and
   say so if they stop before.
2. A long calculation can be interrupted and continued (`file`).
3. A data set with 20 diploids, 12 polyploids up to 22x and ten loci takes hours, not weeks.
4. No limit removes a possible parent, place or tree. Only the accuracy of the likelihood may
   depend on the size of the data.
5. The possible crosses follow from the ploidies by themselves, for any ploidy.
6. Charts: ploidy next to every name; network with one column per ploidy; hybrids among the
   diploids are drawn with their parents.

Not a goal: to say more than the data can. Ten loci can leave a question open; then the
probabilities must show it.

## Approaches

| Problem | Considered | Chosen |
|---|---|---|
| Runs differ | longer fixed runs; more chains; run until precise | run until precise, with the error from the autocorrelation within and between chains |
| Slow mixing | gradient-based changes of all lengths; heated chains; helpers with a coarse likelihood | helpers with a coarse likelihood that exchange trees with the main chain. Gradient-based changes gave no gain and were removed |
| Wrong first trees in large data | warm-up; systematic search of all subtrees; building the tree step by step | step by step: diploids, then polyploids by rising ploidy, several attempts for each, the most probable tree is kept |
| Good trees are not found in large data | place single polyploids again; several trees side by side; quick cycles before those that count | the last two. While the tree grows, the four best trees are kept. Then the chains look for better trees with the quick likelihood until the best one does not improve; a chain in a clearly worse tree continues from the best one. These cycles are never part of the result |
| Number of parents frozen with many alleles | sum over more alleles; move alleles one by one; two sources at a time | two sources at a time, see below |
| Alleles of several related polyploids on the wrong side | exchange whole sources (kept); divide them again | divide them again, one polyploid after the other, see below |
| Size limits | refuse large trees; ignore improbable ways to divide the alleles | the latter: every tree has a likelihood, and the least probable ways are left out |
| Many accessions | all separate; all pooled | pooled if there are many, and any species can be separated |
| Crosses | a list for common ploidies; all gametes | all gametes: half of the chromosomes (even ploidies) or all of them |

**Two sources at a time.** With more alleles per locus than can be summed at once (`block`), a
source of a polyploid can only lose a genome if exactly the right alleles are free at every
locus. In a test with 3 pooled accessions this never happened in more than 10,000 attempts, so
the number of parents stayed as it was in the first tree, and the probabilities were wrong.
Therefore two sources are chosen at random (one may be unused), and all of *their* alleles are
summed over all ways to divide them between these two. In this space, sources split, unite, exchange genomes and
move. A new place is any one, one close by, or one that explains the alleles well; the
ratio of the proposals corrects for this. On four small data sets with 1 to 4 possible sources, the
result is that of the complete sum (for example 0.53, 0.35, 0.12 and 0.55, 0.33, 0.12), whereas
the sampler without this step gave up to 1.00 for a number of sources with the probability 0.00.

**New deals.** If a 4x, its descendants and theirs all have a locus the wrong way round, no single species can
turn: its alleles would leave those of its relatives. This was the main difference between
the trees that the search found and the true history in a data set up to 22x. So for one locus and two branches of
the tree, the alleles of all polyploids with one source below each of them are divided again: one
polyploid after the other, by rising ploidy, each with the exact probabilities given
those before it. The ratio of the proposals is known, so the step does not change the result (compared in tests with
and without it).

The first tree is only a start. Every place in the tree stays possible for every lineage
afterwards, and different chains build different first trees.

## Checks

- The sampler without data against the prior; with data against exact sums and against a
  sampler without the new moves.
- All assignments of a fixed tree, enumerated, against the frequencies of the sampler.
- Two complete, independent runs on *Leucanthemopsis*.
- Simulated data like *Leucanthemum* with random histories: right parents, agreement of the
  chains, time.
