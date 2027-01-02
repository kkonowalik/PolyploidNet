// Samples species trees with all polyploids from their posterior distribution
// under the multispecies coalescent (see coal.h).
//
// The tree has one leaf for every diploid and one for every parental lineage
// ("source") of a polyploid. A diploid of hybrid origin has two leaves, too.
// Numbers of sources, their places, the numbers of genomes, all branch lengths
// and the tree of the diploids change at random (reversible-jump MCMC), so that
// every state is visited in proportion to its probability.
//
// The sum over all assignments of the alleles is only possible for one species
// at a time. The alleles of the others are assigned at random, and the species
// take turns:
//   1. `focal` moves: the alleles of one species are summed exactly while its
//      sources change; the others keep their assignment.
//   2. its alleles are assigned at random, with the exact probabilities of all
//      assignments (Data::draw).
//   3. `free` moves: with all alleles assigned, a gene tree is calculated very
//      quickly. All branches and the whole tree can change.
//   4. `swap` moves: at one locus, several species exchange their sources together.
//
// Prior: all trees with the same leaves are equally probable; branch lengths are
// exponential with mean 1; 1, 2, ... sources are equally probable, and so are all
// divisions of the genomes among them. A diploid is a hybrid with probability
// `hybrid`, and its share from the first parent is uniform. This can be multiplied by
// factors for every polyploid (Relations): for its number of different parents, for
// being a descendant of another polyploid, and for one cross that explains all its genomes (this
// one is multiplied by the number of other trees, see Relations::rarity). R chooses them.
#include "coal.h"
#include "mdc.h"
#include <R_ext/Random.h>
#include <R_ext/Utils.h>
#include <iterator>
#include <set>

using namespace coal;

namespace {

double uniform() { return unif_rand(); }
int pick(int n) { return std::min((int)(unif_rand() * n), n - 1); }
double lchoose_int(int n, int k) { double x = 0; for (int i = 1; i <= k; i++) x += std::log((n - k + i) / (double)i); return x; }

enum Kind { PLAIN = 0, POLYPLOID = 1, HYBRID = 2 };    // HYBRID: a diploid that may be one

struct Species {
  int kind, genomes, ploidy, per, slot, slots;         // its leaves are slot, slot + 1, ...
  int taxon;                                           // the same for accessions of one species
};
struct Locus {
  std::vector<int> sp, acc;                            // of the alleles
  std::vector<RawTree> trees;                          // group: number of the allele
  std::vector<double> weight;
  std::shared_ptr<std::vector<StorePtr>> store[2];     // for every gene tree; coarse and fine
  int now;                                             // gene tree in use
  std::vector<int> z;                                  // allele -> source
  std::unique_ptr<Data> all[2];                        // with all alleles assigned; coarse and fine
  std::vector<float> apart;                            // distances of the alleles in gene tree `of` (see Chain::distances)
  int of;
};
// What changes while one species is in focus
struct State {
  Tree T;                                              // tip: slot
  std::vector<int> genomes;                            // of all possible sources, 0: not there
  std::vector<double> share;                           // for a hybrid: the same as probabilities
  std::vector<int> sources() const { std::vector<int> k; for (size_t i = 0; i < genomes.size(); i++) if (genomes[i]) k.push_back((int)i); return k; }
  std::vector<int> unused() const { std::vector<int> k; for (size_t i = 0; i < genomes.size(); i++) if (!genomes[i]) k.push_back((int)i); return k; }
};
int any(const std::vector<int> &x) { return x[pick((int)x.size())]; }

// Can a polyploid be a parent of another one? With an even ploidy it gives half of its
// chromosome sets, and the descendant doubles them if its ploidy is even: 4x -> 6x, 8x, ...,
// but also 4x -> 3x and 6x -> 5x. Uneven polyploids are (almost) sterile unless their genome
// is doubled: 3x -> 6x. No two polyploids can be parents of each other.
inline bool may_descend(int parent, int child) {
  return parent % 2 ? 2 * parent <= child : child % 2 ? parent < 2 * child : parent < child;
}
// Can a polyploid with `child` chromosome sets come from one cross of parents with p and q sets? Every parent
// gives half of its sets, or all of them (an unreduced gamete, or the hybrid doubles its chromosomes); the same rules
// as in possible_crosses() in R.
inline bool one_cross(int p, int q, int child) {
  if (p == q && p == child) return false;
  return (p % 2 == 0 && q % 2 == 0 && p / 2 + q / 2 == child) || (q % 2 == 0 && p + q / 2 == child) ||
         (p % 2 == 0 && p / 2 + q == child) || p + q == child;
}
typedef std::vector<uint64_t> Bits;
inline int count_bits(uint64_t x) { int n = 0; for (; x; x &= x - 1) n++; return n; }

// A question about the tree: is a group of polyploids (accessions of one species)
// PARENT: a parent of the polyploid `child`? Every lineage of one of the accessions must
//   have a lineage of the child next to it, with nothing else in between (other
//   accessions of the same species do not matter).
// ORIGIN: of the same origin as `child`, another accession of the species? The same, and
//   the child must not have any other lineages.
// ANY: does `child` descend from any polyploid, or from a relative of several of them? Like
//   PARENT, for all possible parents together.
// SINGLE: did one cross give all lineages of `child`? They come from one or two parents, at least one of them is
//   another polyploid (or a relative of several with the same ploidy), and the ploidies fit (one_cross()).
struct Relation {
  int kind, child, taxon;
  std::vector<int> of;                                 // accessions
  std::vector<double> no, yes;                         // factors of the prior (logarithms), by the number of lineages
  std::vector<uint64_t> among, same;                   // leaves that matter; those of the species
};
enum { PARENT = 0, ORIGIN = 1, ANY = 2, SINGLE = 3 };

// Relationships in the tree, and the factors of the prior that depend on them
class Relations {
 public:
  std::vector<std::vector<double>> number;             // [species][number of different parents - 1]: factor
  std::vector<Relation> list;
  void prepare(const std::vector<int> &owner_, const std::vector<Species> &sp) {
    owner = owner_;
    W = (int)(owner.size() + 63) / 64;
    dip = Bits(W, 0);
    leaves.assign(sp.size(), Bits(W, 0));
    taxon.clear(); ploidy.clear();
    for (size_t s = 0; s < sp.size(); s++) { taxon.push_back(sp[s].taxon); ploidy.push_back(sp[s].ploidy); }
    single.assign(sp.size(), -1);
    for (size_t i = 0; i < list.size(); i++) if (list[i].kind == SINGLE) single[list[i].child] = (int)i;
    for (size_t k = 0; k < owner.size(); k++) {
      set(leaves[owner[k]], (int)k);
      if (sp[owner[k]].kind != POLYPLOID) set(dip, (int)k);
    }
    twice.clear();
    for (size_t s = 0; s < sp.size(); s++) if (sp[s].kind == HYBRID) twice.push_back((int)s);
    for (size_t i = 0; i < list.size(); i++) {
      Relation &r = list[i];
      r.among = dip; r.same = Bits(W, 0);
      for (size_t s = 0; s < sp.size(); s++) if (sp[s].kind == POLYPLOID && (int)s != r.child) {
        if (r.kind == ANY ? std::find(r.of.begin(), r.of.end(), (int)s) != r.of.end() : sp[s].taxon == r.taxon) add(r.same, leaves[s]);
        if (r.kind != ORIGIN ? may_descend(sp[s].ploidy, sp[r.child].ploidy) : !may_descend(sp[r.child].ploidy, sp[s].ploidy)) add(r.among, leaves[s]);
      }
    }
  }
  // Is it true, and how many lineages does the other one have? (the lowest number of the accessions)
  // `part`: the share of these lineages that have one of the child next to them (the highest of the accessions)
  void answer(const Tree &T, std::vector<int> &whole, std::vector<int> &size, std::vector<double> *part = 0) const {
    std::vector<int> o;
    std::vector<uint64_t> below;
    leaves_below(T, o, below);
    answer(T, o, below, whole, size, part);
  }
  // For every lineage (node) of a polyploid: the polyploid (taxon) that it comes from, if that is a
  // parent as a whole. If the other lineages come from a relative of several polyploids: all of
  // these that can descend from it, too. If this is only one: twice (a relative of this one).
  // `whole`: the result of answer().
  std::vector<std::vector<int>> direct(const Tree &T, const std::vector<int> &whole) const {
    std::vector<std::vector<int>> out(T.v.size());
    std::vector<int> o;
    std::vector<uint64_t> below;
    leaves_below(T, o, below);
    direct(T, o, below, whole, -1, out);
    return out;
  }
  double prior(const Tree &T) const {
    if (number.empty()) return 0;
    std::vector<int> &n = W_n, &whole = W_whole, &size = W_size;
    state(T, n, whole, size);
    double x = 0;
    for (size_t s = 0; s < number.size(); s++) if (!number[s].empty()) x += number[s][n[s] - 1];
    for (size_t i = 0; i < list.size(); i++) if (!list[i].no.empty() && !explained(i, whole)) {
      const std::vector<double> &t = whole[i] ? list[i].yes : list[i].no;
      x += t[cell(i, size)];
      if (list[i].kind == SINGLE && whole[i]) x += rarity(T, list[i].child);
    }
    return x;
  }
  // Does one cross explain all lineages of the child? Then only the factor for this counts. Those for
  // its polyploid parents (PARENT, ANY) are for all other trees: otherwise, they would be added to it.
  bool explained(size_t i, const std::vector<int> &whole) const {
    const int j = single[list[i].child];
    return (list[i].kind == PARENT || list[i].kind == ANY) && j >= 0 && !list[j].yes.empty() && whole[j];
  }
  // While the first tree is built (without the species in `absent`): only the factors for the polyploids that can come from
  // a simple cross. Without them, every lineage of a high ploidy would cost as much as one that came alone, and crosses
  // would hardly ever be chosen; with rarity() alone, too often.
  double growing(const Tree &T, const std::vector<char> &absent) const {
    bool any = false;
    for (size_t s = 0; s < single.size() && !any; s++) any = single[s] >= 0 && !absent[s];
    if (!any || number.empty()) return 0;
    std::vector<int> &n = W_n, &whole = W_whole, &size = W_size;
    state(T, n, whole, size);
    const auto counts = [&](int s) { return has_single(s) && !absent[s]; };
    double x = 0;
    for (size_t s = 0; s < number.size(); s++) if (counts((int)s) && !number[s].empty()) x += number[s][n[s] - 1];
    for (size_t i = 0; i < list.size(); i++) if (counts(list[i].child) && !list[i].no.empty() && !explained(i, whole)) {
      x += (whole[i] ? list[i].yes : list[i].no)[cell(i, size)];
      if (list[i].kind == SINGLE && whole[i]) x += rarity(T, list[i].child);
    }
    return x;
  }
  bool has_single(int s) const { return s < (int)single.size() && single[s] >= 0; }
  // All ways to add the lineages of polyploid `child` to the rest of the tree, divided by those in which they
  // come from one cross (logarithm; the latter only roughly: every lineage of the parents has at least one next to it).
  // With this factor, one cross is about as probable as all other trees together. For a 22x with 11
  // lineages, it is more than 1e13. The factor in the list only has to correct this a little.
  double rarity(const Tree &T, int child) const {
    std::vector<int> &have = W_have;
    have.assign(leaves.size(), 0);
    int rest = 0;
    for (size_t v = 0; v < T.v.size(); v++) if (T.v[v].tip >= 0 && T.v[v].left < 0 && (T.v[v].parent >= 0 || (int)v == T.root)) have[owner[T.v[v].tip]]++;
    const int n = have[child];
    for (size_t s = 0; s < have.size(); s++) if ((int)s != child) rest += have[s];
    double x = -log_factorial(n), ways = 0;
    for (int k = 0; k < n; k++) x += std::log(2.0 * (rest + k) - 1);
    // n lineages, at least one for each of k places
    const auto count = [&](int k) { return k > n ? 0.0 : std::exp(log_factorial(n - 1) - log_factorial(k - 1) - log_factorial(n - k)); };
    const std::vector<int> &of = list[single[child]].of;
    for (size_t a = 0; a < of.size(); a++) {
      const int p = ploidy[of[a]], k = have[of[a]];
      if (!k) continue;
      if (one_cross(p, 2, ploidy[child])) ways += (2.0 * rest - 1) * count(k + 1);
      if (one_cross(p, p, ploidy[child])) ways += count(k);
      for (size_t b = a + 1; b < of.size(); b++) if (have[of[b]] && one_cross(p, ploidy[of[b]], ploidy[child])) ways += count(k + have[of[b]]);
    }
    // (0 ways: a lineage can be next to a group of several of the parents, so that fewer are enough)
    return std::max(0.0, x - std::log(std::max(1.0, ways)));
  }
  // Finds the factors that give the wanted probabilities (`aims`): in a chain without data, the factor
  // of the present state becomes a little smaller, and all others larger, in steps
  // that get shorter and shorter (stochastic approximation). The result is the mean of
  // the second half. Numbers of parents that never occur may be impossible (the two lineages
  // of a hybrid diploid count as one species), so the others share their probability.
  std::vector<std::vector<double>> aims;               // [species][number of different parents - 1]
  std::vector<double> aim;                             // [relation]: probability that it is true, or < 0
  void learn(const Tree &T, int now, int cycles) {
    std::vector<int> n, whole, size;
    state(T, n, whole, size);
    if (now == 1) {
      visits.resize(list.size());
      for (size_t i = 0; i < list.size(); i++) visits[i].assign(list[i].yes.size(), 0);
      last = turns = visits;
      seen.resize(number.size());
      for (size_t s = 0; s < number.size(); s++) seen[s].assign(number[s].size(), 0);
      mean.assign(factors().size(), 0.0);
      added = 0;
    }
    const double most = 25, least = 4;
    for (size_t s = 0; s < number.size(); s++) if (!number[s].empty()) {
      seen[s][n[s] - 1] = 1;
      double sum = 0;
      for (size_t k = 0; k < number[s].size(); k++) if (seen[s][k]) sum += aims[s][k];
      for (size_t k = 0; k < number[s].size(); k++) {
        double &x = number[s][k];
        const double want = seen[s][k] && sum > 0 ? aims[s][k] / sum : aims[s][k];
        x = std::min(most, std::max(-most, x + gain(now) * (want - (n[s] == (int)k + 1))));
      }
    }
    for (size_t i = 0; i < list.size(); i++) if (aim[i] >= 0) {
      if (explained(i, whole)) continue;
      const size_t z = cell(i, size);
      if (list[i].kind == SINGLE) { learn_single(i, z, whole[i]); continue; }
      double &x = list[i].yes[z];
      // (Among many polyploids, one with many lineages is nearly always next to one of the others.
      // The factor may only correct this to a limited degree: otherwise hardly any tree would be
      // left. Then the probability is higher than the wanted one, and is reported as it is.)
      x = std::min(most, std::max(-least, x + gain(++visits[i][z]) * (aim[i] - whole[i])));
    }
    if (2 * now <= cycles) return;
    const std::vector<double> f = factors();
    for (size_t i = 0; i < f.size(); i++) mean[i] += f[i];
    added++;
  }
  std::vector<double> learned() const { std::vector<double> x = mean; for (size_t i = 0; i < x.size(); i++) x[i] /= added; return x; }

 private:
  static double log_factorial(int n) {
    static std::vector<double> x(1, 0.0);
    while ((int)x.size() <= n) x.push_back(std::lgamma(x.size() + 1.0));
    return x[n];
  }
  // Memory that is used again and again: this is calculated for every tree that is tried
  mutable std::vector<int> W_have, W_o, W_n, W_whole, W_size, W_first, W_start, W_mine, W_nodes;
  mutable std::vector<uint64_t> W_below, W_sets, W_found;
  int W;
  std::vector<int> owner, twice, taxon, ploidy;        // species of a leaf; possible hybrids; taxon and ploidy of a species
  std::vector<int> single;                             // [species]: its relation SINGLE, or -1
  // (`only`: for this polyploid, or -1: for all)
  void direct(const Tree &T, const std::vector<int> &o, const std::vector<uint64_t> &below, const std::vector<int> &whole, int only, std::vector<std::vector<int>> &out) const {
    const uint64_t *all = &below[T.root * W];
    Bits c;
    for (size_t i = 0; i < list.size(); i++) if (list[i].kind == PARENT && whole[i] && (only < 0 || list[i].child == only)) for (size_t k = 0; k < o.size(); k++) if (of_species(T, o[k], list[i].child)) {
      closest(T, below, o[k], list[i].among, c);
      if (!outside(c, list[i].same)) out[o[k]].assign(1, list[i].taxon);
    }
    for (size_t i = 0; i < list.size(); i++) if (list[i].kind == ANY && whole[i] && (only < 0 || list[i].child == only)) {
      const Relation &r = list[i];
      std::vector<int> nodes, taxa;                    // the best group: as few species as possible
      for (size_t a = 0; a < r.of.size(); a++) {
        const Bits &other = leaves[r.of[a]];
        Bits have(W, 0), group(W, 0);
        std::vector<int> used, names;
        for (size_t k = 0; k < o.size(); k++) if (of_species(T, o[k], r.child) && out[o[k]].empty()) {
          const int p = closest(T, below, o[k], other, c);
          if (p < 0) continue;
          Bits g(W);
          for (int w = 0; w < W; w++) g[w] = below[p * W + w] & r.among[w];
          if (outside(g, r.same)) continue;
          add(have, c); add(group, g); used.push_back(o[k]);
        }
        bool complete = !used.empty();
        for (int w = 0; w < W; w++) if (have[w] != (all[w] & other[w])) complete = false;
        if (!complete) continue;
        for (size_t s = 0; s < leaves.size(); s++) if (common(group, leaves[s])) names.push_back(taxon[s]);
        std::sort(names.begin(), names.end());
        names.erase(std::unique(names.begin(), names.end()), names.end());
        if (taxa.empty() || names.size() < taxa.size()) { taxa = names; nodes = used; }
      }
      if (!nodes.empty()) {
        taxa = with_all_genomes(T, below, nodes, taxa);
        if (taxa.size() == 1) taxa.push_back(taxa[0]);
      }
      for (size_t k = 0; k < nodes.size(); k++) out[nodes[k]] = taxa;
    }
  }
  // Who can descend from the parent of these lineages (leaves of one polyploid)? All of these taxa are next to some of
  // them. But one that has no lineage from the closest diploids of every lineage lacks a genome that the parent had: it
  // only shares an older ancestor. (If all of them lack one, nothing can be excluded.)
  std::vector<int> with_all_genomes(const Tree &T, const std::vector<uint64_t> &below, const std::vector<int> &nodes, const std::vector<int> &taxa) const {
    std::vector<Bits> need;
    for (size_t k = 0; k < nodes.size(); k++) {
      const Bits d = closest_diploids(T, below, nodes[k]);
      if (std::find(need.begin(), need.end(), d) == need.end()) need.push_back(d);
    }
    std::vector<int> can;
    for (size_t t = 0; t < taxa.size(); t++) {
      std::vector<char> has(need.size(), 0);
      for (size_t v = 0; v < T.v.size(); v++) if (T.v[v].left < 0 && T.v[v].tip >= 0 && (T.v[v].parent >= 0 || (int)v == T.root) && taxon[owner[T.v[v].tip]] == taxa[t]) {
        const Bits d = closest_diploids(T, below, (int)v);
        for (size_t g = 0; g < need.size(); g++) if (common(d, need[g])) has[g] = 1;
      }
      if (std::find(has.begin(), has.end(), 0) == has.end()) can.push_back(taxa[t]);
    }
    return can.empty() ? taxa : can;
  }
  bool from_one_cross(const Tree &T, const std::vector<int> &o, const std::vector<uint64_t> &below, const std::vector<int> &whole, const Relation &r, const std::vector<int> &mine) const {
    bool some = false;                                 // (quick: most trees have no polyploid parent as a whole)
    for (size_t i = 0; i < list.size() && !some; i++) some = whole[i] && list[i].child == r.child && (list[i].kind == PARENT || list[i].kind == ANY);
    if (!some) return false;
    std::vector<std::vector<int>> from(T.v.size()), poly;
    direct(T, mine, below, whole, r.child, from);      // (only the lineages of this child matter)
    std::vector<Bits> dips;
    for (size_t k = 0; k < mine.size(); k++) {
      const std::vector<int> &f = from[mine[k]];
      if (!f.empty()) { if (std::find(poly.begin(), poly.end(), f) == poly.end()) poly.push_back(f); }
      else {
        const Bits d = closest_diploids(T, below, mine[k]);
        if (std::find(dips.begin(), dips.end(), d) == dips.end()) dips.push_back(d);
      }
      if (poly.size() + dips.size() > 2) return false;
    }
    if (poly.empty()) return false;
    // (A relative of several polyploids is only a clear parent if all of them have the same ploidy. A
    // single parent was crossed with its own species, or doubled.)
    const std::vector<int> a = levels(poly[0]), b = poly.size() == 2 ? levels(poly[1]) : dips.empty() ? a : std::vector<int>(1, 2);
    return a.size() == 1 && b.size() == 1 && one_cross(a[0], b[0], ploidy[r.child]);
  }
  std::vector<int> levels(const std::vector<int> &taxa) const {   // ploidies of these taxa
    std::vector<int> x;
    for (size_t s = 0; s < taxon.size(); s++) if (ploidy[s] > 2 && std::find(taxa.begin(), taxa.end(), taxon[s]) != taxa.end() && std::find(x.begin(), x.end(), ploidy[s]) == x.end()) x.push_back(ploidy[s]);
    return x;
  }
  // The closest diploids of leaf v (the two lineages of a hybrid diploid count as one species)
  Bits closest_diploids(const Tree &T, const std::vector<uint64_t> &below, int v) const {
    Bits d;
    closest(T, below, v, dip, d);
    for (size_t h = 0; h < twice.size(); h++) if (common(d, leaves[twice[h]])) add(d, leaves[twice[h]]);
    return d;
  }
  Bits dip;                                            // leaves of diploids
  std::vector<Bits> leaves;                            // of a species
  static void set(Bits &x, int k) { x[k / 64] |= (uint64_t)1 << (k % 64); }
  static void add(Bits &x, const Bits &y) { for (size_t w = 0; w < x.size(); w++) x[w] |= y[w]; }
  static bool outside(const Bits &x, const Bits &y) { for (size_t w = 0; w < x.size(); w++) if (x[w] & ~y[w]) return true; return false; }
  bool of_species(const Tree &T, int v, int s) const { return T.v[v].tip >= 0 && owner[T.v[v].tip] == s; }
  static bool common(const Bits &x, const Bits &y) { for (size_t w = 0; w < x.size(); w++) if (x[w] & y[w]) return true; return false; }
  void leaves_below(const Tree &T, std::vector<int> &o, std::vector<uint64_t> &below) const {
    postorder(T, T.root, o);
    below.assign(T.v.size() * W, 0);
    for (size_t i = 0; i < o.size(); i++) {
      uint64_t *b = &below[o[i] * W];
      const Node &x = T.v[o[i]];
      if (x.left < 0) b[x.tip / 64] |= (uint64_t)1 << (x.tip % 64);
      else for (int w = 0; w < W; w++) b[w] = below[x.left * W + w] | below[x.right * W + w];
    }
  }
  // The first group of relatives of leaf v that has leaves of `among`: these leaves. Returns the node.
  int closest(const Tree &T, const std::vector<uint64_t> &below, int v, const Bits &among, Bits &c) const {
    c.assign(W, 0);
    for (int p = T.v[v].parent; p >= 0; p = T.v[p].parent) {
      for (int w = 0; w < W; w++) c[w] = below[p * W + w] & among[w];
      if (common(c, c)) return p;
    }
    return -1;
  }
  // Only a correction of rarity(). The answer can stay the same for a long time, so the steps only get
  // shorter each time it changes: with time alone, a factor that is much too high would stay so. The
  // factors for similar numbers of lineages are similar, so a part of every step counts for them, too
  // (not if one cross never occurs with this number: it can be impossible).
  void learn_single(size_t i, size_t z, int now) {
    const double most = 40;
    int &old = last[i][z];                             // 0: never seen, 1: no, 2: yes
    if (old && old != now + 1) turns[i][z]++;
    old = now + 1;
    if (now) visits[i][z]++;
    const double step = std::min(0.5, 10.0 / (turns[i][z] + 1)) * (aim[i] - now);
    std::vector<double> &x = list[i].yes;
    for (size_t k = 0; k < x.size(); k++) {
      const int d = std::abs((int)k - (int)z);
      if (d && (d > 5 || !visits[i][z])) continue;
      x[k] = std::min(most, std::max(-most, x[k] + step * std::pow(0.5, d)));
    }
  }
  std::vector<std::vector<int>> visits, seen, last, turns;
  std::vector<double> mean;                            // sum of the factors in the second half
  int added;
  static double gain(int n) { return std::min(0.5, 30.0 / n); }
  size_t cell(size_t i, const std::vector<int> &size) const { return std::min((size_t)size[i], list[i].yes.size()) - 1; }
  std::vector<double> factors() const {
    std::vector<double> x;
    for (size_t s = 0; s < number.size(); s++) x.insert(x.end(), number[s].begin(), number[s].end());
    for (size_t i = 0; i < list.size(); i++) x.insert(x.end(), list[i].yes.begin(), list[i].yes.end());
    return x;
  }
  // The number of different parents of every polyploid, and the answers for all relations
  void state(const Tree &T, std::vector<int> &n, std::vector<int> &whole, std::vector<int> &size) const {
    std::vector<int> &o = W_o;
    std::vector<uint64_t> &below = W_below;
    o.clear();
    leaves_below(T, o, below);
    by_species(T, o);
    n.assign(leaves.size(), 0);
    for (size_t s = 0; s < leaves.size(); s++) if (!number[s].empty()) {
      W_nodes.clear(); W_sets.clear();
      int found = 0;
      for (int k = W_start[s]; k < W_start[s + 1]; k++) {
        const int p = relatives(T, below, W_mine[k], dip);
        if (std::find(W_nodes.begin(), W_nodes.end(), p) != W_nodes.end()) continue;
        W_nodes.push_back(p);
        W_sets.resize((found + 1) * (size_t)W);
        uint64_t *d = &W_sets[found * (size_t)W];
        for (int w = 0; w < W; w++) d[w] = p < 0 ? 0 : below[p * W + w] & dip[w];
        for (size_t h = 0; h < twice.size(); h++) {
          const Bits &two = leaves[twice[h]];
          bool there = false;
          for (int w = 0; w < W && !there; w++) there = d[w] & two[w];
          if (there) for (int w = 0; w < W; w++) d[w] |= two[w];
        }
        bool old = false;
        for (int i = 0; i < found && !old; i++) old = std::equal(d, d + W, &W_sets[i * (size_t)W]);
        if (!old) found++;
      }
      n[s] = std::min(found, (int)number[s].size());
    }
    answer(T, o, below, whole, size);
  }
  // The leaves of every species: W_mine[W_start[s]], ..., W_mine[W_start[s + 1] - 1]
  void by_species(const Tree &T, const std::vector<int> &o) const {
    W_start.assign(leaves.size() + 2, 0);
    for (size_t i = 0; i < o.size(); i++) if (T.v[o[i]].left < 0) W_start[owner[T.v[o[i]].tip] + 2]++;
    for (size_t s = 2; s < W_start.size(); s++) W_start[s] += W_start[s - 1];
    W_mine.resize(W_start.back());
    for (size_t i = 0; i < o.size(); i++) if (T.v[o[i]].left < 0) W_mine[W_start[owner[T.v[o[i]].tip] + 1]++] = o[i];
  }
  // The same node as closest(), or -1
  int relatives(const Tree &T, const std::vector<uint64_t> &below, int v, const Bits &among) const {
    for (int p = T.v[v].parent; p >= 0; p = T.v[p].parent) for (int w = 0; w < W; w++) if (below[p * W + w] & among[w]) return p;
    return -1;
  }
  void answer(const Tree &T, const std::vector<int> &o, const std::vector<uint64_t> &below, std::vector<int> &whole, std::vector<int> &size, std::vector<double> *part = 0) const {
    whole.assign(list.size(), 0); size.assign(list.size(), 1);
    if (part) part->assign(list.size(), 0.0);
    if (list.empty()) return;
    by_species(T, o);
    // The closest relatives of every lineage of the child: a node, or -1 if there are none. (They are the same for all
    // relations of the same kind. If there is another species among them, it is also in every larger
    // group, so that most of the questions are answered at once.)
    std::vector<int> &first = W_first;
    std::vector<uint64_t> &have = W_found;
    int child = -1, kind = -1;
    for (size_t i = 0; i < list.size(); i++) if (list[i].kind != SINGLE) {
      const Relation &r = list[i];
      const int *mine = W_mine.data() + W_start[r.child], many = W_start[r.child + 1] - W_start[r.child];
      const auto others = [&](int p) { for (int w = 0; w < W; w++) if (below[p * W + w] & r.among[w] & ~r.same[w]) return true; return false; };
      if (r.child != child || (r.kind == ORIGIN) != (kind == ORIGIN)) {
        first.resize(many);
        for (int k = 0; k < many; k++) first[k] = relatives(T, below, mine[k], r.among);
        child = r.child; kind = r.kind;
      }
      int fewest = 0;
      bool alone = true;
      if (r.kind == ORIGIN) for (int k = 0; k < many && alone; k++) alone = first[k] < 0 || !others(first[k]);
      for (size_t a = 0; a < r.of.size(); a++) {
        const Bits &other = leaves[r.of[a]];
        const int n = W_start[r.of[a] + 1] - W_start[r.of[a]];
        if (!fewest || n < fewest) fewest = n;
        if (!alone || whole[i]) continue;
        have.assign(W, 0);
        for (int k = 0; k < many; k++) {
          if (first[k] >= 0 && others(first[k])) continue;
          const int p = relatives(T, below, mine[k], other);
          if (p < 0 || others(p)) continue;
          for (int w = 0; w < W; w++) have[w] |= below[p * W + w] & other[w];
        }
        int found = 0;
        for (int w = 0; w < W; w++) found += count_bits(have[w]);
        whole[i] = n > 0 && found == n;                // (an accession may be missing while the first tree is built)
        if (part && n > 0) (*part)[i] = std::max((*part)[i], (double)found / n);
      }
      size[i] = std::max(fewest, 1);
    }
    for (size_t i = 0; i < list.size(); i++) if (list[i].kind == SINGLE) {
      const std::vector<int> mine(W_mine.begin() + W_start[list[i].child], W_mine.begin() + W_start[list[i].child + 1]);
      size[i] = std::max((int)mine.size(), 1);         // (the lineages of the child: the more there are, the less often by chance)
      whole[i] = from_one_cross(T, o, below, whole, list[i], mine);
    }
  }
};

class Chain {
 public:
  std::vector<Species> sp;
  std::vector<Locus> loci;
  std::vector<int> owner;                              // slot -> species
  // The probability of the gene trees is calculated in two ways: coarsely (only the most important
  // states, very fast) and finely. A change of the tree is first examined coarsely. If it passes,
  // the difference between the two decides in a second step, so that the result is that of the
  // fine calculation (delayed acceptance; Christen & Fox 2005).
  // Chains that only explore (see class Ladder) use nothing but the coarse calculation.
  enum { COARSE, FINE };
  int last;                                            // FINE, or COARSE
  Settings set[2];
  double scale;                                        // all branch lengths are multiplied by it (1 but for heated chains)
  double longest, hybrid;                              // branches are not longer in the calculation; prior
  int outgroup;                                        // slot of the species at the root
  bool prior_only;
  Relations relations;
  double Lb;                                           // its value for the present tree
  Tree T;
  std::vector<std::vector<int>> genomes;               // [species][source]
  std::vector<std::vector<double>> share;
  // focal species
  int f;
  std::vector<std::unique_ptr<Data>> part[2];          // its alleles are not assigned (or only some of them)
  std::vector<std::vector<int>> summed;                // [locus]: these alleles
  int block;                                           // at most so many at a locus
  std::vector<int> two;                                // if not empty: only the alleles of these two sources (see couples())
  int pairs;                                           // so many times per cycle and polyploid
  int new_deals;                                       // the same for deal()
  double times;                                        // so many chances per cycle for every allele to change its source alone
  int joint_moves;                                     // changes of several polyploids together in every cycle
  int group_moves;                                     // attempts per cycle to complete a group of lineages
  int role_moves;                                      // attempts per cycle to make a relative of a hybrid the hybrid
  double daring;                                       // in the search for the first trees: these two may be worse by this, because the gain comes later
  bool some_fixed;                                     // there are others
  int most_two;                                        // the same as `block`, for couples()
  int blends;                                          // changes of the second lineage of a hybrid with all its alleles, per cycle
  int local;                                           // size of the neighbourhood in divide()
  double visits;                                       // the slow steps for a possible hybrid are done in this share of the cycles
  int new_parents;                                     // per cycle and polyploid: its lineages go to or from another polyploid together
  std::vector<double> Lf[2];                           // the log-likelihoods of the loci with these alleles
  std::vector<double> each[2];                         // log-likelihoods of the loci with all alleles assigned
  static double sum(const std::vector<double> &y) { double x = 0; for (size_t l = 0; l < y.size(); l++) x += y[l]; return x; }
  double total() const { return sum(each[last]); }
  // total() is for the present sources of all alleles. The more lineages a polyploid has, the larger it can become, so
  // trees with different numbers of lineages can only be compared together with the probability of the sources,
  // and with the whole prior (see above)
  double density() const {
    double x = total() + Lb;
    for (size_t l = 0; l < loci.size(); l++) x += assignment(loci[l], loci[l].z);
    int leaves = 0;
    for (size_t v = 0; v < T.v.size(); v++) { if (T.v[v].tip >= 0) leaves++; if ((int)v != T.root) x -= T.v[v].length; }
    for (int k = 2; k < leaves - 1; k++) x -= std::log(2.0 * k - 1);  // the number of trees; the outgroup is always at the root
    for (size_t s = 0; s < sp.size(); s++) if (sp[s].kind != PLAIN) {
      const int K = (int)std::count_if(genomes[s].begin(), genomes[s].end(), [](int g) { return g > 0; });
      if (sp[s].kind == HYBRID) x += std::log(K > 1 ? hybrid : 1 - hybrid);
      else x -= lchoose_int(sp[s].genomes - 1, K - 1);
      for (int k = 2; k <= K; k++) x += std::log((double)k);        // (the numbers of the sources have no meaning)
    }
    return x;
  }
  // For every species, and in the last row for the moves of the whole tree: how often all its
  // moves were tried, and had to wait because the present tree was too large to calculate;
  // single changes that were examined, and refused because the new tree was too large.
  enum { TRIED, WAITED, EXAMINED, REFUSED };
  std::vector<double> limits;
  double &count(int s, int what) { return limits[4 * (s < 0 ? sp.size() : (size_t)s) + what]; }
  std::map<std::string, std::pair<double, double>> moves;  // proposed, accepted
  std::vector<char> absent;                            // while the first tree is built: species that are not there yet

  Chain() : last(FINE), scale(1), longest(8), hybrid(0.1), outgroup(0), prior_only(false), Lb(0), f(-1), block(5), times(0), joint_moves(0), some_fixed(false), pairs(0), new_deals(0), most_two(12), blends(0), visits(1), new_parents(0) { group_moves = role_moves = 0; daring = 0; local = 12; }

  // A species tree on which a gene tree has very many states is a very bad one.
  // It is not examined any further, and counts as impossible: false.
  template <class F> static bool possible(F calculate) {
    try { calculate(); return true; }
    catch (std::runtime_error &e) { if (!std::strstr(e.what(), "too many states") && !std::strstr(e.what(), "impossible")) throw; return false; }
  }

  double prior(const Tree &X) const { return absent.empty() ? relations.prior(X) : relations.growing(X, absent); }

  // ---- likelihood ----
  static double value(Data &D, const Flat &x, const std::vector<int> &cap) { return D.compile(x, cap)->eval(x.length, 0, 0); }
  // The tree with the lengths that this chain uses
  Flat flat(const Tree &X) const {
    Flat x(X);
    for (size_t i = 0; i < x.length.size(); i++) x.length[i] = std::min(std::max(x.length[i] * scale, 1e-6), longest);
    return x;
  }
  RawTree raw(const Locus &l, int tree, int focal, const std::vector<int> &open) const {
    RawTree r = l.trees[tree];
    for (size_t i = 0; i < r.group.size(); i++) {
      const int a = r.group[i], s = l.sp[a];
      r.group[i] = s == focal && std::find(open.begin(), open.end(), a) != open.end() ? -1 - l.acc[a] : sp[s].slot + l.z[a];
    }
    if (absent.empty()) return r;
    std::vector<char> drop;
    std::vector<int> kept;
    for (size_t i = 0; i < r.group.size(); i++) drop.push_back(absent[l.sp[l.trees[tree].group[i]]]);
    return without(r, drop, kept);
  }
  std::unique_ptr<Data> data(int level, const Locus &l, int tree, int focal, const std::vector<int> &open = std::vector<int>()) const {
    return make_data(std::vector<RawTree>(1, raw(l, tree, focal, open)), (int)owner.size(), set[level], &(*l.store[level])[tree]);
  }
  Tree focal_tree(const State &S) const {
    Tree X = S.T;
    for (size_t v = 0; v < X.v.size(); v++) if (X.v[v].tip >= 0 && owner[X.v[v].tip] == f) X.v[v].tip = -2 - (X.v[v].tip - sp[f].slot);
    X.genomes = S.genomes; X.distinct = some_fixed;
    return X;
  }
  std::vector<int> capacity(const State &S) const {
    std::vector<int> c = S.genomes;
    if (sp[f].kind == POLYPLOID) for (size_t k = 0; k < c.size(); k++) c[k] *= sp[f].per;
    return c;
  }
  // Is there room for the alleles that keep their source?
  bool room(const State &S) const {
    if (prior_only || !some_fixed) return true;
    const std::vector<int> c = capacity(S);
    for (size_t l = 0; l < part[0].size(); l++) for (size_t k = 0; k < c.size(); k++) for (size_t a = 0; a < part[0][l]->fixed[k].size(); a++) {
      const int n = part[0][l]->fixed[k][a];
      if (sp[f].kind == POLYPLOID ? n > c[k] : n > 0 && !c[k]) return false;
    }
    return true;
  }
  // The log-likelihood of locus l, summed over the sources of the alleles of species f. x: the tree of S
  double focal_value(int level, const State &S, const Flat &x, size_t l) {
    part[level][l]->share = S.share;
    return value(*part[level][l], x, capacity(S));
  }

  // ---- decisions ----
  // Most changes are bad ones, and one or two loci show it. So the loci are calculated one after the
  // other, in a random order, and a change that is much worse so far is probably given up at once. Every step has the
  // probability min(1, exp(h(x) - h(x before))), where x is the logarithm of the ratio so far and
  // h(x) = 0 for |x| < `slack`, x - slack or x + slack beyond. For the change in the opposite direction all x have
  // the opposite sign, and so has h. So the steps together fulfil detailed balance, whatever `slack` is
  // (delayed acceptance; Banterle et al. 2019).
  struct Gate {
    double passed;
    Gate() : passed(0) {}
    bool decide(double x) { const bool good = std::log(u01()) < x - passed; passed = x; return good; }
    bool step(double x) { const double slack = 5; return decide(x > slack ? x - slack : x < -slack ? x + slack : 0); }
  };
  std::vector<size_t> any_order() const {
    std::vector<size_t> o(loci.size());
    for (size_t l = 0; l < o.size(); l++) o[l] = l;
    for (size_t l = o.size(); l > 1; l--) std::swap(o[l - 1], o[pick((int)l)]);
    return o;
  }
  // `d`: the logarithm of the ratio without the likelihood; new_value(k, l): the log-likelihood of locus l,
  // old[k][l]: that of the present state. The new ones are put into y. -1: a value could not be calculated.
  template <class F> int decide(double d, int levels, const std::vector<double> *old, std::vector<double> *y, F new_value) {
    Gate g;
    if (prior_only) return g.decide(d);
    const std::vector<size_t> o = any_order();
    double x = 0;
    for (int k = 0; k <= levels; k++) {
      y[k].assign(loci.size(), 0.0);
      x = d;
      for (size_t i = 0; i < o.size(); i++) {
        if (!possible([&] { y[k][o[i]] = new_value(k, o[i]); })) return -1;
        x += y[k][o[i]] - old[k][o[i]];
        if (!k && i + 1 < o.size() && !g.step(x)) return 0;
      }
      if (!g.decide(x)) return 0;
    }
    return 1;
  }

  // ---- moves ----
  static double u01() { return unif_rand(); }
  bool place(const Tree &X, int v) const { return v != X.root && X.v[v].parent != -2 && X.v[v].tip != outgroup; }
  std::vector<int> places(const Tree &X) const { std::vector<int> e; for (int v = 0; v < (int)X.v.size(); v++) if (place(X, v)) e.push_back(v); return e; }
  // (not one that was taken out before: remove_leaf() leaves it in the list)
  static int leaf(const Tree &X, int slot) { for (int v = 0; v < (int)X.v.size(); v++) if (X.v[v].tip == slot && X.v[v].parent != -2) return v; return -1; }
  // Puts a leaf at a random point of the branch above e. Returns the length of this branch.
  static double put(Tree &N, int e, int slot, double length) {
    const double te = N.v[e].length, a = u01() * te;
    const int l = insert_leaf(N, e, slot, length), q = N.v[l].parent;
    N.v[e].length = a; N.v[q].length = te - a;
    return te;
  }
  static int sibling(const Tree &X, int v) { const int p = X.v[v].parent; return X.v[p].left == v ? X.v[p].right : X.v[p].left; }
  // Returns the length of the branch that the leaf was on
  static double take(Tree &N, int l) { const int s = sibling(N, l); remove_leaf(N, l); return N.v[s].length; }

  bool accept_focal(State &S, State &N, double logq, const char *what, bool new_tree = true) {
    std::pair<double, double> &m = moves[what];
    m.first++;
    if (!std::isfinite(logq) || !room(N)) return false;
    renumber(N.T);
    std::vector<double> v[2];
    const double b = new_tree ? prior(N.T) : Lb;
    const Flat x = flat(focal_tree(N));
    count(f, EXAMINED)++;
    const int good = decide(logq + b - Lb, last, Lf, v, [&](int k, size_t l) { return focal_value(k, N, x, l); });
    if (good < 0) count(f, REFUSED)++;
    if (good < 1) return false;
    S = N; Lb = b;
    for (int k = 0; k <= last; k++) Lf[k].swap(v[k]);
    m.second++;
    return true;
  }
  void regraft(State &S) {
    State N = S;
    const int slot = sp[f].slot + any(open_sources(S)), l = leaf(N.T, slot);
    const double len = N.T.v[l].length, tm = take(N.T, l);
    const std::vector<int> e = places(N.T);
    const double te = put(N.T, e[pick((int)e.size())], slot, len);
    accept_focal(S, N, std::log(te / tm), "regraft");
  }
  std::vector<int> near(const Tree &X, int v) const {              // branches next to that of v
    std::vector<int> e;
    const int q = X.v[v].parent;
    if (q >= 0) { if (place(X, q)) e.push_back(q); const int b = sibling(X, v); if (place(X, b)) e.push_back(b); }
    if (X.v[v].left >= 0) { if (place(X, X.v[v].left)) e.push_back(X.v[v].left); if (place(X, X.v[v].right)) e.push_back(X.v[v].right); }
    return e;
  }
  void slide(State &S) {
    State N = S;
    const int slot = sp[f].slot + any(open_sources(S)), l = leaf(N.T, slot), s = sibling(N.T, l);
    const double len = N.T.v[l].length, tm = take(N.T, l);
    const std::vector<int> e = near(N.T, s);
    if (e.empty()) return;
    const int to = e[pick((int)e.size())];
    const size_t back = near(N.T, to).size();
    const double te = put(N.T, to, slot, len);
    accept_focal(S, N, std::log(te / tm) + std::log((double)e.size() / back), "slide");
  }
  void transfer(State &S) {                                         // one genome to another source
    std::vector<int> k = S.sources();
    if (sp[f].kind == HYBRID || k.size() < 2) return;
    const int i = pick((int)k.size()), a = k[i];
    k.erase(k.begin() + i);
    if (S.genomes[a] < 2) return;
    State N = S;
    N.genomes[a]--; N.genomes[any(k)]++;
    accept_focal(S, N, 0, "transfer", false);
  }
  void focal_length(State &S) {                                     // of a source, or of a branch next to it
    State N = S;
    const int l = leaf(N.T, sp[f].slot + any(open_sources(S)));
    int v = l;
    const double u = u01();
    if (u > 0.4 && aim.rows.empty()) v = u > 0.7 ? N.T.v[l].parent : sibling(N.T, l);
    if (v == N.T.root) return;
    const double z = (u01() - 0.5) * 2, o = N.T.v[v].length, n = o * std::exp(z);
    N.T.v[v].length = n;
    accept_focal(S, N, z - (n - o), "length of a source", false);
  }
  // ---- two sources of a polyploid with many alleles ----
  // If only some of the alleles are summed, a source can hardly get more or fewer genomes: the others
  // of its alleles take the places. So all alleles of two sources (one of them may be not in use) are summed
  // over all ways to divide them between these two. The two numbers are chosen at random, whatever
  // the state is, and the alleles of the two together stay the same, so every change can be undone.
  // The same for the two possible lineages of a hybrid, and for a polyploid with few alleles: a random place would
  // hardly ever be a good one for the second.
  void couples(int s, int times_, int n) {
    if (sp[s].kind == PLAIN || sp[s].slots < 2) return;
    for (int i = 0; i < times_; i++) {
      const int a = pick(sp[s].slots), b = pick(sp[s].slots - 1), c = b + (b >= a);
      if (sp[s].kind == POLYPLOID && genomes[s][a] + genomes[s][c] < 2) continue;
      two.assign(1, a); two.push_back(c); f = s;
      if (u01() < 0.5 && !prior_only) look();
      focus(s, n);
      two.clear(); aim.rows.clear();
    }
  }
  // The length of the branch of a new source. Relatives of a polyploid are often very young, so short lengths are
  // proposed more often than the prior has them. extra(): the logarithm of the ratio of the two densities.
  static double new_length() { return exp_rand() / (u01() < 0.5 ? 1 : 6); }
  static double extra(double t) { return std::log(0.5 + 3 * std::exp(-5 * t)); }
  // The branches that are not far from that of v (three steps)
  std::vector<int> around(const Tree &X, int v) const {
    std::vector<int> e(1, v), now = e;
    for (int i = 0; i < 3; i++) {
      std::vector<int> next;
      for (size_t j = 0; j < now.size(); j++) {
        const std::vector<int> y = near(X, now[j]);
        for (size_t k = 0; k < y.size(); k++) if (std::find(e.begin(), e.end(), y[k]) == e.end()) { e.push_back(y[k]); next.push_back(y[k]); }
      }
      now = next;
    }
    return e;
  }
  // From which places in the tree do the alleles of the two sources come? Every allele is examined alone, and all
  // places are alike before. This depends only on the tree without the two sources, which stays the same
  // as long as they are the only ones that change. So it is calculated once. Of many alleles, three per locus
  // are enough for advice. (They are chosen at random among those of both sources, so this does not
  // depend on the division between the two either.)
  struct Row { double weight; std::vector<double> p; };
  struct Guide {
    std::vector<Row> rows;                             // empty: no advice
    std::map<uint64_t, int> place;                     // branch of the tree without the two sources, named by the leaves below
  } aim;
  bool one_of_two(int tip) const { return tip == sp[f].slot + two[0] || tip == sp[f].slot + two[1]; }
  void look() {
    aim.rows.clear(); aim.place.clear();
    Tree X = T;
    for (int i = 0; i < 2; i++) { const int v = leaf(X, sp[f].slot + two[i]); if (v >= 0) take(X, v); }
    renumber(X);
    const std::vector<int> e = places(X);
    std::vector<uint64_t> below(X.v.size(), 0);
    std::vector<int> o;
    postorder(X, X.root, o);
    for (size_t i = 0; i < o.size(); i++) {
      const Node &n = X.v[o[i]];
      below[o[i]] = n.left >= 0 ? below[n.left] ^ below[n.right] : Id::scramble((uint64_t)n.tip + 1);
    }
    for (size_t i = 0; i < e.size(); i++) aim.place[below[e[i]]] = (int)i;
    const int K = (int)e.size();
    for (int k = 0; k < K; k++) insert_leaf(X, e[k], -2 - k, 0.5);
    X.genomes.assign(K, 1); X.distinct = true;
    const Flat x = flat(X);
    const int g = sp[f].kind == HYBRID ? 2 : genomes[f][two[0]] + genomes[f][two[1]];   // (it must be the same before and after)
    for (size_t l = 0; l < loci.size(); l++) {
      const Locus &L = loci[l];
      const RawTree &tree = L.trees[L.now];
      std::vector<char> ours;
      for (size_t i = 0; i < tree.group.size(); i++) { const int a = tree.group[i]; ours.push_back(L.sp[a] == f && (L.z[a] == two[0] || L.z[a] == two[1])); }
      std::vector<size_t> ask;
      for (size_t i = 0; i < ours.size(); i++) if (ours[i]) ask.push_back(i);
      const double size = (double)ask.size(), many_ = std::min(size, 3.0);
      for (size_t i = 0; i < many_; i++) std::swap(ask[i], ask[i + pick((int)(ask.size() - i))]);
      ask.resize((size_t)many_);
      for (size_t q = 0; q < ask.size(); q++) {
        const size_t i = ask[q];
        check_interrupt();
        RawTree r = tree;
        std::vector<char> drop;
        std::vector<int> kept;
        for (size_t j = 0; j < ours.size(); j++) {
          const int a = tree.group[j];
          drop.push_back(j != i && (ours[j] || (!absent.empty() && absent[L.sp[a]])));
          r.group[j] = j == i ? -1 : sp[L.sp[a]].slot + L.z[a];
        }
        if (std::count(drop.begin(), drop.end(), 0) < 2) continue;  // (no other alleles at this locus: no advice)
        const std::unique_ptr<Data> D = make_data(std::vector<RawTree>(1, without(r, drop, kept)), (int)owner.size(), set[COARSE]);
        D->share.assign(K, 1.0 / K);
        std::vector<std::vector<double>> p;
        std::vector<double> w;
        if (!possible([&] { D->compile(x, std::vector<int>(K, 1))->assign(x.length, p, w); })) continue;
        for (int k = 0; k < K; k++) p[0][k] = std::isfinite(p[0][k]) ? p[0][k] + 1e-4 : 1.0 / K;
        // (the alleles of one source at one locus have mostly the same history: together one observation)
        aim.rows.push_back(Row{std::min(1.0, std::min(size, (double)g) / many_), p[0]});
      }
    }
  }
  // For every node: the branch of the tree without the two sources on which it is
  std::vector<int> outline(const Tree &X) const {
    std::vector<int> o, at(X.v.size(), -1);
    std::vector<uint64_t> below(X.v.size(), 0);
    postorder(X, X.root, o);
    for (size_t i = 0; i < o.size(); i++) {
      const Node &n = X.v[o[i]];
      below[o[i]] = n.left >= 0 ? below[n.left] ^ below[n.right] : one_of_two(n.tip) ? 0 : Id::scramble((uint64_t)n.tip + 1);
    }
    for (size_t i = o.size(); i-- > 0;) {                           // (the two sources side by side: where they join the others)
      const std::map<uint64_t, int>::const_iterator k = aim.place.find(below[o[i]]);
      at[o[i]] = below[o[i]] ? k == aim.place.end() ? -1 : k->second : at[X.v[o[i]].parent];
    }
    return at;
  }
  // Probabilities of the places e of tree X for one of the two sources, with n genomes, if the other one (leaf v, with
  // m genomes) is in the tree: any place, one that is not far from the other source, or one
  // that explains many of the alleles which the other source does not explain.
  std::vector<double> options(const Tree &X, const std::vector<int> &e, int n, int v, int m, double strict) const {
    const size_t E = e.size();
    std::vector<double> w(E, 0.3 / E);
    const std::vector<int> close = v >= 0 ? around(X, v) : e;
    for (size_t i = 0; i < E; i++) if (v < 0 || std::find(close.begin(), close.end(), e[i]) != close.end()) w[i] += (aim.rows.empty() ? 0.7 : 0.3) / close.size();
    if (aim.rows.empty()) return w;
    const std::vector<int> at = outline(X);
    const size_t K = aim.rows[0].p.size();
    const int here = v >= 0 ? at[v] : -1;
    std::vector<double> x(K, 0.0), y(E, 0.0);
    for (size_t i = 0; i < aim.rows.size(); i++) {
      const std::vector<double> &p = aim.rows[i].p;
      const double q = here >= 0 ? m * p[here] : 0;
      for (size_t k = 0; k < K; k++) x[k] += aim.rows[i].weight * std::log(q + n * p[k]);
    }
    double most = R_NegInf, all = 0;
    for (size_t i = 0; i < E; i++) if (at[e[i]] >= 0) most = std::max(most, x[at[e[i]]]);
    for (size_t i = 0; i < E; i++) all += y[i] = at[e[i]] >= 0 ? std::exp(strict * (x[at[e[i]]] - most)) : 0;
    for (size_t i = 0; i < E; i++) w[i] += 0.4 * (all > 0 ? y[i] / all : 1.0 / E);
    return w;
  }
  static double strictness() { const double x[3] = {0.25, 0.5, 1}; return x[pick(3)]; }
  // Some genomes of one of the two sources to a new one, or all genomes of both to one of them
  void split_or_unite(State &S) {
    if (sp[f].kind == HYBRID) { second_lineage(S); return; }
    const int first = sp[f].slot, G = sp[f].genomes, K = (int)S.sources().size(), g = S.genomes[two[0]] + S.genomes[two[1]];
    const double strict = strictness();
    State N = S;
    if (!S.genomes[two[0]] || !S.genomes[two[1]]) {
      const int a = S.genomes[two[0]] ? two[0] : two[1], b = a == two[0] ? two[1] : two[0], n = 1 + pick(g - 1);
      const std::vector<int> e = places(N.T);
      const std::vector<double> w = options(N.T, e, n, leaf(N.T, first + a), g - n, strict);
      const size_t i = choose_by(w);
      const double len = new_length(), te = put(N.T, e[i], first + b, len);
      N.genomes[a] = g - n; N.genomes[b] = n;
      accept_focal(S, N, -extra(len) + lchoose_int(G - 1, K - 1) - lchoose_int(G - 1, K) + std::log((K + 1.0) / (G - K) * (g - 1) * te / (2 * w[i] * e.size())), "one source to two");
    } else {
      const int b = two[pick(2)], a = b == two[0] ? two[1] : two[0], l = leaf(N.T, first + b), old = sibling(N.T, l);
      const double len = N.T.v[l].length, tm = take(N.T, l);
      const std::vector<int> e = places(N.T);
      const std::vector<double> w = options(N.T, e, S.genomes[b], leaf(N.T, first + a), S.genomes[a], strict);
      N.genomes[a] = g; N.genomes[b] = 0;
      accept_focal(S, N, extra(len) + lchoose_int(G - 1, K - 1) - lchoose_int(G - 1, K - 2) - std::log((double)K / (G - K + 1) * (g - 1) * tm / (2 * w[where(e, old)] * e.size())), "two sources to one");
    }
  }
  // ---- the lineages of a hybrid ----
  // A new tree in which a possible hybrid has one lineage more or less, or its lineages have other places. With one
  // lineage, a hybrid is often somewhere between its two parents. Then both lineages need new places at the
  // same time, so they can be taken out and placed anew, one after the other. The advice is always that of
  // look(). `q`: the logarithm of the ratio of the prior and the proposals, without the shares and the alleles.
  struct Offer { Tree T; bool in[2]; double q; const char *what; };
  Offer offer(const Tree &now, bool zero, bool one, double most = 1) const {      // most = 0.7: always another number of lineages
    Offer x;
    x.T = now; x.in[0] = zero; x.in[1] = one; x.q = 0; x.what = 0;
    Tree &N = x.T;
    const int first = sp[f].slot;
    const bool both = zero && one;
    const double strict = strictness(), u = most * u01(), odds = std::log(hybrid / (1 - hybrid));
    std::vector<int> e;
    std::vector<double> w;
    const auto advice = [&](int other) { e = places(N); w = options(N, e, 1, other < 0 ? -1 : leaf(N, first + other), 1, strict); };
    // lineage k is taken out or put in, if the other one (-1: none) is in the tree: probability of its place
    const auto out = [&](int k, int other) {
      const int v = leaf(N, first + k), old = sibling(N, v);
      const double len = N.v[v].length, t = take(N, v);
      advice(other);
      return std::log(w[where(e, old)] / t) + extra(len);
    };
    const auto in = [&](int k, int other) {
      advice(other);
      const size_t i = choose_by(w);
      const double len = new_length();
      return std::log(w[i] / put(N, e[i], first + k, len)) + extra(len);
    };
    // (these probabilities do not depend on the number of lineages)
    if (u < 0.7) {
      const bool anew = u < 0.35;
      if (both) {
        const int b = pick(2);
        int a = 1 - b;
        x.q = out(b, a);
        x.q += std::log((double)e.size()) - odds;
        if (anew) { x.q += out(a, -1); a = pick(2); x.q -= in(a, -1); }
        x.in[a] = true; x.in[1 - a] = false;
        x.what = anew ? "two lineages of a hybrid to one" : "not hybrid, with advice";
      } else {
        int a = zero ? 0 : 1;
        x.q = odds;
        if (anew) { x.q += out(a, -1); a = pick(2); x.q -= in(a, -1); }
        x.q -= in(1 - a, a);
        x.q -= std::log((double)e.size());
        x.in[0] = x.in[1] = true;
        x.what = anew ? "one lineage of a hybrid to two" : "hybrid, with advice";
      }
    } else {
      const int b = both ? pick(2) : zero ? 1 : 0, a = 1 - b;
      if (both) x.q += out(b, a);
      if (u > 0.85 || !both) { x.q += out(a, -1); x.q -= in(a, -1); }
      if (both) x.q -= in(b, a);
      x.what = "places of a hybrid";
    }
    return x;
  }
  void second_lineage(State &S) {                                   // with all alleles summed
    const Offer x = offer(S.T, S.genomes[0] > 0, S.genomes[1] > 0);
    State N = S;
    N.T = x.T;
    for (int k = 0; k < 2; k++) N.genomes[k] = x.in[k];
    if (!x.in[0] || !x.in[1]) { N.share[0] = x.in[0]; N.share[1] = x.in[1]; }
    else if (!S.genomes[0] || !S.genomes[1]) { N.share[0] = u01(); N.share[1] = 1 - N.share[0]; }
    accept_focal(S, N, x.q, x.what);
  }
  void displace(State &S) {                                         // one of the two to another place
    State N = S;
    const int k = any(open_sources(S)), other = k == two[0] ? two[1] : two[0], l = leaf(N.T, sp[f].slot + k), old = sibling(N.T, l);
    const double len = N.T.v[l].length, tm = take(N.T, l);
    const std::vector<int> e = places(N.T);
    const std::vector<double> w = options(N.T, e, S.genomes[k], leaf(N.T, sp[f].slot + other), S.genomes[other], strictness());
    const size_t i = choose_by(w);
    const double te = put(N.T, e[i], sp[f].slot + k, len);
    accept_focal(S, N, std::log(te / tm * w[where(e, old)] / w[i]), "place of a source");
  }
  void share_out(State &S) {                                        // other numbers of genomes
    if (sp[f].kind == HYBRID) {
      if (!S.genomes[0] || !S.genomes[1]) return;
      State N = S;
      N.share[0] = u01(); N.share[1] = 1 - N.share[0];
      accept_focal(S, N, 0, "shares of a hybrid", false);
      return;
    }
    const int g = S.genomes[two[0]] + S.genomes[two[1]];
    if (!S.genomes[two[0]] || !S.genomes[two[1]] || g < 3) return;
    State N = S;
    N.genomes[two[0]] = 1 + pick(g - 1); N.genomes[two[1]] = g - N.genomes[two[0]];
    accept_focal(S, N, 0, "genomes of two sources", false);
  }
  // One source more or less. The numbers of the sources mean nothing: a new one
  // gets any number that is not in use.
  void jump(State &S) {
    const int first = sp[f].slot;
    std::vector<int> k = S.sources();
    const int K = (int)k.size();
    State N = S;
    if (sp[f].kind == HYBRID) {
      if (K == 1) {
        const std::vector<int> e = places(N.T);
        const int b = S.unused()[0];
        const double te = put(N.T, any(e), first + b, exp_rand());
        N.genomes[b] = 1; N.share[b] = u01(); N.share[k[0]] = 1 - N.share[b];
        accept_focal(S, N, std::log(hybrid / (1 - hybrid) * te), "hybrid");
      } else {
        const int b = pick(2);
        const double tm = take(N.T, leaf(N.T, first + b));
        N.genomes[b] = 0; N.share[b] = 0; N.share[1 - b] = 1;
        accept_focal(S, N, -std::log(hybrid / (1 - hybrid) * tm), "not hybrid");
      }
      return;
    }
    const int G = sp[f].genomes;
    if (G < 2) return;
    // probability of trying one more
    const auto more = [G](int n) { return n == G ? 0.0 : n == 1 ? 1.0 : 0.5; };
    if (u01() < more(K)) {                                          // the new one takes 1 .. g - 1 genomes of another
      std::vector<int> s;
      for (int i = 0; i < K; i++) if (S.genomes[k[i]] > 1) s.push_back(k[i]);
      const int a = any(s), b = any(S.unused()), g = S.genomes[a], n = 1 + pick(g - 1);
      const std::vector<int> e = places(N.T);
      const double len = new_length(), te = put(N.T, any(e), first + b, len);
      N.genomes[a] -= n; N.genomes[b] = n;
      accept_focal(S, N, -extra(len) + lchoose_int(G - 1, K - 1) - lchoose_int(G - 1, K) +
                   std::log((1 - more(K + 1)) / more(K) / K * s.size() * (g - 1) * te), "more sources");
    } else {
      const int M = K - 1, i = pick(K), b = k[i];
      k.erase(k.begin() + i);
      const int a = any(k);
      const int l = leaf(N.T, first + b);
      const double len = N.T.v[l].length, tm = take(N.T, l);
      N.genomes[a] += N.genomes[b]; N.genomes[b] = 0;
      const int g = N.genomes[a];
      int s = 0;
      for (int j = 0; j < M; j++) s += N.genomes[k[j]] > 1;
      accept_focal(S, N, extra(len) + lchoose_int(G - 1, K - 1) - lchoose_int(G - 1, M - 1) -
                   std::log((1 - more(K)) / more(M) / M * s * (g - 1) * tm), "fewer sources");
    }
  }

  // The sources that can change now
  std::vector<int> open_sources(const State &S) const {
    std::vector<int> k = S.sources();
    if (!two.empty()) k.erase(std::remove_if(k.begin(), k.end(), [this](int i) { return i != two[0] && i != two[1]; }), k.end());
    return k;
  }
  // All moves for one species, and a new assignment of its alleles
  void focus(int species, int n) {
    f = species;
    State S;
    S.T = T; S.genomes = genomes[f]; S.share = share[f];
    double before = 0;
    if (!prior_only) {
      choose_alleles();
      for (int k = 0; k <= last; k++) {
        part[k].clear();
        for (size_t l = 0; l < loci.size(); l++) {
          part[k].push_back(data(k, loci[l], loci[l].now, f, summed[l]));
          if (!two.empty()) { part[k][l]->closed.assign(sp[f].slots, 1); part[k][l]->closed[two[0]] = part[k][l]->closed[two[1]] = 0; }
          std::vector<std::vector<int>> &x = part[k][l]->fixed;
          x.assign(sp[f].slots, std::vector<int>());
          part[k][l]->first = sp[f].slot;
          for (size_t a = 0; a < loci[l].sp.size(); a++) if (loci[l].sp[a] == f && std::find(summed[l].begin(), summed[l].end(), (int)a) == summed[l].end()) {
            std::vector<int> &y = x[loci[l].z[a]];
            if ((int)y.size() <= loci[l].acc[a]) y.resize(loci[l].acc[a] + 1, 0);
            y[loci[l].acc[a]]++;
          }
        }
      }
      // (if the sum has too many states, this species has to wait for a better tree)
      count(f, TRIED)++;
      if (!possible([&] { const Flat x = flat(focal_tree(S)); for (int k = 0; k <= last; k++) { Lf[k].assign(loci.size(), 0.0); for (size_t l = 0; l < loci.size(); l++) Lf[k][l] = focal_value(k, S, x, l); } })) { count(f, WAITED)++; return; }
      before = difference(S);
    }
    for (int i = 0; i < n; i++) {
      check_interrupt();
      const double u = u01();
      // (the probability of a jump must not depend on the number of sources)
      if (!two.empty()) { if (u < 0.5) split_or_unite(S); else if (u < 0.6) share_out(S); else if (u < 0.75) displace(S); else if (u < 0.88) slide(S); else focal_length(S); }
      else if (u < (sp[f].kind == HYBRID ? 0.55 : 0.4)) jump(S); else if (u < 0.6) regraft(S); else if (u < 0.8) slide(S); else if (u < 0.88) transfer(S); else focal_length(S);
    }
    std::swap(T, S.T); std::swap(genomes[f], S.genomes); std::swap(share[f], S.share);     // (S: the state before)
    if (!prior_only) {
      State N;
      N.T = T; N.genomes = genomes[f]; N.share = share[f];
      const Tree X = focal_tree(N);
      const Flat x = flat(X);
      const std::vector<int> cap = capacity(N);
      std::vector<std::vector<int>> z, old;
      for (size_t l = 0; l < loci.size(); l++) old.push_back(loci[l].z);
      bool good = true;
      for (size_t l = 0; l < loci.size() && good; l++) {
        part[last][l]->share = N.share;
        good = possible([&] { part[last][l]->compile(x, cap)->draw(x.length, z, uniform); });
        if (!good) break;
        const std::vector<int> &g = loci[l].trees[loci[l].now].group;
        int a = 0;
        for (size_t i = 0; i < g.size(); i++) if (is_summed(l, g[i])) loci[l].z[g[i]] = z[0][a++];
      }
      // The sum over all assignments and the calculation for a single one leave out slightly
      // different states. This step makes up for it: the target is that of the latter.
      const std::vector<double> e[2] = {each[0], each[1]};
      std::vector<std::unique_ptr<Data>> kept[2];
      for (int k = 0; k < 2; k++) for (size_t l = 0; l < loci.size(); l++) kept[k].push_back(std::move(loci[l].all[k]));
      std::pair<double, double> &m = moves["assignment"];
      m.first++;
      if (good) good = possible([&] { ready(); });
      if (good) good = std::log(u01()) < difference(N) - before;
      if (good) m.second++;
      else {
        std::swap(T, S.T); std::swap(genomes[f], S.genomes); std::swap(share[f], S.share);
        for (size_t l = 0; l < loci.size(); l++) loci[l].z = old[l];
        for (int k = 0; k < 2; k++) { each[k] = e[k]; for (size_t l = 0; l < loci.size(); l++) loci[l].all[k] = std::move(kept[k][l]); }
        Lb = prior(T);
      }
      part[0].clear(); part[1].clear();
      if (sp[f].kind == HYBRID && genomes[f][0] && genomes[f][1]) {
        int count[2] = {0, 0};
        for (size_t l = 0; l < loci.size(); l++) for (size_t a = 0; a < loci[l].sp.size(); a++) if (loci[l].sp[a] == f) count[loci[l].z[a]]++;
        const double a = gamma_int(1 + count[0]), b = gamma_int(1 + count[1]);
        share[f][0] = a / (a + b); share[f][1] = b / (a + b);
      }
    } else if (sp[f].kind == HYBRID && genomes[f][0] && genomes[f][1]) { share[f][0] = u01(); share[f][1] = 1 - share[f][0]; }
  }
  bool is_summed(size_t l, int a) const { return loci[l].sp[a] == f && std::find(summed[l].begin(), summed[l].end(), a) != summed[l].end(); }
  // The logarithm of the probability of the present assignment: with all alleles assigned (`each`),
  // divided by that in the sum over all assignments of species f, for the tree of S
  double difference(const State &S) {
    const Tree X = focal_tree(S);
    const Flat x = flat(X);
    const std::vector<int> cap = capacity(S);
    const std::vector<double> &t = x.length;
    double d = 0;
    for (size_t l = 0; l < loci.size(); l++) {
      std::vector<int> z;
      const std::vector<int> &g = loci[l].trees[loci[l].now].group;
      for (size_t i = 0; i < g.size(); i++) if (is_summed(l, g[i])) z.push_back(loci[l].z[g[i]]);
      part[last][l]->share = S.share;
      d += assignment(loci[l], loci[l].z) + each[last][l] - part[last][l]->compile(x, cap)->part(t, 0, z);
    }
    return d;
  }
  // New sources for the alleles of species s, the tree stays as it is. In every step, a few alleles
  // of one accession (they compete for the same places) get sources from the exact distribution of
  // the coarse calculation, given all others. On average, every allele has `times` chances.
  void revise(int s, double times) {
    if (prior_only || !many(s) || (sp[s].kind != POLYPLOID && sp[s].kind != HYBRID) || std::count_if(genomes[s].begin(), genomes[s].end(), [](int g) { return g > 0; }) < 2) return;
    if (each[last].empty() || ISNAN(total())) return;
    f = s; some_fixed = true;
    State S;
    S.T = T; S.genomes = genomes[s]; S.share = share[s];
    const Tree X = focal_tree(S);
    const Flat x = flat(X);
    const std::vector<int> cap = capacity(S);
    const std::vector<double> &t = x.length;
    std::pair<double, double> &m = moves["alleles"];
    for (size_t l = 0; l < loci.size(); l++) {
      Locus &L = loci[l];
      const std::vector<int> &g = L.trees[L.now].group;
      std::vector<int> own;
      for (size_t a = 0; a < L.sp.size(); a++) if (L.sp[a] == s) own.push_back((int)a);
      if (own.empty()) continue;
      const int size = std::min(block, 3);
      const double steps = times * own.size() / size;
      check_interrupt();
      for (int i = (int)steps + (u01() < steps - (int)steps); i > 0; i--) {
        std::vector<int> open;
        const int acc = L.acc[own[pick((int)own.size())]];
        for (size_t j = 0; j < own.size(); j++) if (L.acc[own[j]] == acc) open.push_back(own[j]);
        for (int j = 0; j < size && j < (int)open.size(); j++) std::swap(open[j], open[j + pick((int)open.size() - j)]);
        if ((int)open.size() > size) open.resize(size);
        const std::unique_ptr<Data> D = data(COARSE, L, L.now, s, open);
        D->share = S.share; D->first = sp[s].slot;
        D->fixed.assign(sp[s].slots, std::vector<int>());
        for (size_t j = 0; j < own.size(); j++) if (std::find(open.begin(), open.end(), own[j]) == open.end()) {
          std::vector<int> &y = D->fixed[L.z[own[j]]];
          if ((int)y.size() <= L.acc[own[j]]) y.resize(L.acc[own[j]] + 1, 0);
          y[L.acc[own[j]]]++;
        }
        std::vector<int> z = L.z, a, b;
        double d = 0;
        if (!possible([&] {
          const std::unique_ptr<Compiled> C = D->compile(x, cap);
          std::vector<std::vector<int>> n;
          C->draw(t, n, uniform);
          b = n[0];
          size_t k = 0;
          for (size_t j = 0; j < g.size(); j++) if (std::find(open.begin(), open.end(), g[j]) != open.end()) { a.push_back(L.z[g[j]]); z[g[j]] = b[k++]; }
          if (a != b) d = C->part(t, 0, a) - C->part(t, 0, b);
        })) continue;
        m.first++;
        if (a == b) { m.second++; continue; }
        d += assignment(L, z) - assignment(L, L.z);
        std::swap(z, L.z);
        if (accept_locus((int)l, d)) m.second++; else std::swap(z, L.z);
      }
    }
  }
  static double gamma_int(int n) { double x = 0; for (int i = 0; i < n; i++) x += exp_rand(); return x; }
  // If a locus has many alleles of the species, only some of them are summed; the
  // others keep their source until the next time.
  void choose_alleles() {
    summed.assign(loci.size(), std::vector<int>());
    some_fixed = false;
    for (size_t l = 0; l < loci.size(); l++) {
      std::vector<int> &x = summed[l];
      size_t n = 0;
      for (size_t a = 0; a < loci[l].sp.size(); a++) if (loci[l].sp[a] == f) { n++; if (two.empty() || loci[l].z[a] == two[0] || loci[l].z[a] == two[1]) x.push_back((int)a); }
      // (An allele of a hybrid has only two possible sources. If one is given up, none of its alleles may keep it.)
      const int most = !two.empty() || sp[f].kind == HYBRID ? std::max(block, most_two) : block;
      if ((int)x.size() > most) {
        for (int i = 0; i < most; i++) std::swap(x[i], x[i + pick((int)x.size() - i)]);
        x.resize(most);
      }
      if (x.size() < n) some_fixed = true;
    }
    if (!two.empty()) some_fixed = true;
  }
  // ---- moves with all alleles assigned ----
  std::vector<double> free_value(int level, const Tree &X) {       // the log-likelihoods of the loci
    std::vector<double> x(loci.size(), 0.0);
    if (prior_only) return x;
    const Flat t = flat(X);
    for (size_t l = 0; l < loci.size(); l++) x[l] = value(*loci[l].all[level], t, std::vector<int>());
    return x;
  }
  void accept_free(Tree &N, double logq, const char *what, bool new_tree) {
    std::pair<double, double> &m = moves[what];
    m.first++;
    renumber(N);
    std::vector<double> y[2];
    const double b = new_tree ? prior(N) : Lb;            // (otherwise only a length changed)
    count(-1, EXAMINED)++;
    const Flat x = flat(N);
    const int good = decide(logq + b - Lb, last, each, y, [&](int k, size_t l) { return value(*loci[l].all[k], x, std::vector<int>()); });
    if (good < 0) count(-1, REFUSED)++;
    if (good < 1) return;
    for (int k = 0; k <= last; k++) each[k].swap(y[k]);
    T = N; Lb = b; m.second++;
  }
  // The same for one locus, if its gene tree or the sources of its alleles have changed. `d`: the
  // rest of the ratio.
  bool accept_locus(int l, double d) {
    Locus &L = loci[l];
    std::unique_ptr<Data> D[2];
    double v[2] = {0, 0};
    count(-1, EXAMINED)++;
    for (int k = 0; k <= last; k++) {
      if (!possible([&] { D[k] = data(k, L, L.now, -1); v[k] = value(*D[k], flat(T), std::vector<int>()); })) { count(-1, REFUSED)++; return false; }
      const double x = v[k] - each[k][l];
      if (!(std::log(u01()) < d + x)) return false;
      d = -x;
    }
    for (int k = 0; k <= last; k++) { L.all[k] = std::move(D[k]); each[k][l] = v[k]; }
    return true;
  }
  void length() {
    Tree N = T;
    int v;
    do v = pick((int)N.v.size()); while (v == N.root);
    const double w = u01() < 0.3 ? 2.5 : 0.7, z = w * (u01() - 0.5) * 2, o = N.v[v].length, n = o * std::exp(z);
    N.v[v].length = n;
    accept_free(N, z - (n - o), "length", false);
  }
  void exchange() {                                                 // nearest neighbour interchange
    std::vector<int> c;
    for (int v = 0; v < (int)T.v.size(); v++) if (T.v[v].left >= 0 && T.v[v].parent >= 0 && T.v[sibling(T, v)].tip != outgroup) c.push_back(v);
    if (c.empty()) return;
    Tree N = T;
    const int v = c[pick((int)c.size())], p = T.v[v].parent, s = sibling(T, v), side = pick(2), x = side ? N.v[v].right : N.v[v].left;
    if (side) N.v[v].right = s; else N.v[v].left = s;
    if (N.v[p].left == s) N.v[p].left = x; else N.v[p].right = x;
    N.v[x].parent = p; N.v[s].parent = v;
    std::vector<int> back;
    for (int w = 0; w < (int)N.v.size(); w++) if (N.v[w].left >= 0 && N.v[w].parent >= 0 && N.v[sibling(N, w)].tip != outgroup) back.push_back(w);
    accept_free(N, std::log((double)c.size() / back.size()), "exchange", true);
  }
  // ---- places that the gene trees suggest ----
  // In a large tree, a random place is almost never a good one. So most subtrees go to places
  // that fit to the distances in the gene trees. This only decides what is tried: the
  // probability of every place is part of the ratio, and all places are possible.
  // Distance of two alleles: the logarithm of the number of leaves below their last common ancestor.
  const std::vector<float> &distances(int l) {
    Locus &L = loci[l];
    if (L.of == L.now) return L.apart;
    const RawTree &r = L.trees[L.now];
    const int n = (int)r.group.size(), m = (int)r.parent.size();
    std::vector<std::vector<int>> below(m);
    std::vector<int> o, kids(m, 0);
    for (int v = 0; v < m; v++) if (r.parent[v] >= 0) kids[r.parent[v]]++;
    for (int v = 0; v < m; v++) if (!kids[v]) o.push_back(v);
    L.apart.assign((size_t)n * n, 0.0f);
    for (size_t i = 0; i < o.size(); i++) {                         // children before their parents
      const int v = o[i], p = r.parent[v];
      if (v < n) below[v].push_back(r.group[v]);
      if (p < 0) continue;
      below[p].insert(below[p].end(), below[v].begin(), below[v].end());
      if (--kids[p] == 0) o.push_back(p);
    }
    for (size_t i = o.size(); i-- > 0;) {                           // from the root: later (smaller) groups overwrite
      const std::vector<int> &b = below[o[i]];
      const float x = (float)std::log((double)b.size());
      for (size_t j = 0; j < b.size(); j++) for (size_t k = 0; k < b.size(); k++) L.apart[(size_t)b[j] * n + b[k]] = x;
    }
    L.of = L.now;
    return L.apart;
  }
  // Mean distances of all lineages (slots), -1: unknown
  std::vector<double> lineage_distances(const std::vector<std::vector<int>> &z) {
    const int F = (int)owner.size();
    std::vector<double> D((size_t)F * F, 0.0), one;
    std::vector<int> n((size_t)F * F, 0);
    for (size_t l = 0; l < loci.size(); l++) {
      const std::vector<float> &x = distances((int)l);
      const int A = (int)z[l].size();
      std::vector<int> slot(A), size(F, 0);
      for (int a = 0; a < A; a++) { slot[a] = sp[loci[l].sp[a]].slot + z[l][a]; size[slot[a]]++; }
      one.assign((size_t)F * F, 0.0);
      for (int a = 0; a < A; a++) for (int b = 0; b < A; b++) one[(size_t)slot[a] * F + slot[b]] += x[(size_t)a * A + b];
      for (int i = 0; i < F; i++) if (size[i]) for (int j = 0; j < F; j++) if (size[j]) { D[(size_t)i * F + j] += one[(size_t)i * F + j] / size[i] / size[j]; n[(size_t)i * F + j]++; }
    }
    for (size_t i = 0; i < D.size(); i++) D[i] = n[i] ? D[i] / n[i] : -1;
    return D;
  }
  // What is needed of a tree X to compare places
  struct Shape {
    std::vector<int> order;                            // nodes, children first
    std::vector<std::vector<int>> leaves;              // slots below every node
    std::vector<double> height;                        // mean distance of the lineages on both sides of a node
  };
  Shape shape(const Tree &X, const std::vector<double> &D) const {
    const int F = (int)owner.size();
    Shape s;
    postorder(X, X.root, s.order);
    s.leaves.resize(X.v.size()); s.height.assign(X.v.size(), 0.0);
    for (size_t i = 0; i < s.order.size(); i++) {
      const int v = s.order[i], l = X.v[v].left, r = X.v[v].right;
      if (l < 0) { s.leaves[v].push_back(X.v[v].tip); continue; }
      double sum = 0;
      int n = 0;
      for (size_t a = 0; a < s.leaves[l].size(); a++) for (size_t b = 0; b < s.leaves[r].size(); b++) {
        const double d = D[(size_t)s.leaves[l][a] * F + s.leaves[r][b]];
        if (d >= 0) { sum += d; n++; }
      }
      s.height[v] = std::max(n ? sum / n : 0.0, std::max(s.height[l], s.height[r]));
      s.leaves[v] = s.leaves[l]; s.leaves[v].insert(s.leaves[v].end(), s.leaves[r].begin(), s.leaves[r].end());
    }
    return s;
  }
  // The probability of every place in `e` for something with the distances d to all lineages (-1: unknown).
  // It would have the same distance to all lineages below the place, and to the others that
  // of the branches; the weight falls with the sum of the squared differences, so that about
  // `many` places have most of it.
  void suggest(const Tree &X, const Shape &s, const std::vector<double> &d, const std::vector<int> &e, double many, std::vector<double> &w) const {
    const auto misfit = [&](int v, double h) {
      double x = 0;
      for (size_t i = 0; i < s.leaves[v].size(); i++) { const double y = d[s.leaves[v][i]]; if (y >= 0) x += (y - h) * (y - h); }
      return x;
    };
    std::vector<double> outside(X.v.size(), 0.0);
    for (size_t i = s.order.size() - 1; i-- > 0;) {                 // from the root to the leaves
      const int v = s.order[i], p = X.v[v].parent;
      outside[v] = outside[p] + misfit(sibling(X, v), s.height[p]);
    }
    const size_t n = e.size();
    std::vector<double> x(n);
    double least = R_PosInf;
    for (size_t i = 0; i < n; i++) {
      const std::vector<int> &b = s.leaves[e[i]];
      double sum = 0;
      int k = 0;
      for (size_t j = 0; j < b.size(); j++) if (d[b[j]] >= 0) { sum += d[b[j]]; k++; }
      const double h = k ? std::min(std::max(sum / k, s.height[e[i]]), s.height[X.v[e[i]].parent]) : 0;
      x[i] = outside[e[i]] + misfit(e[i], h);
      least = std::min(least, x[i]);
    }
    double lo = 1e-4, hi = 1e6;                                     // how strictly? (bisection of the entropy)
    w.assign(n, 1.0 / n);
    if (many >= n) return;
    for (int round = 0; round < 24; round++) {
      const double c = std::sqrt(lo * hi);
      double all = 0, h = 0;
      for (size_t i = 0; i < n; i++) { w[i] = std::exp(-c * (x[i] - least)); all += w[i]; }
      for (size_t i = 0; i < n; i++) { w[i] /= all; if (w[i] > 0) h -= w[i] * std::log(w[i]); }
      if (h > std::log(many)) lo = c; else hi = c;
      if (hi < 1.02 * lo) break;
    }
    for (size_t i = 0; i < n; i++) w[i] = 0.95 * w[i] + 0.05 / n;
  }
  static size_t choose_by(const std::vector<double> &w) {           // probabilities, their sum is 1
    double u = u01();
    size_t i = 0;
    while (i + 1 < w.size() && (u -= w[i]) > 0) i++;
    return i;
  }
  static double how_many() { const double x[3] = {2, 5, 15}; return x[pick(3)]; }
  std::vector<std::vector<int>> assignments() const { std::vector<std::vector<int>> z; for (size_t l = 0; l < loci.size(); l++) z.push_back(loci[l].z); return z; }
  // The same for subtree v, which has been taken out of X
  void guide(const Tree &X, int v, const std::vector<int> &e, const std::vector<double> &D, double many, std::vector<double> &w) const {
    const int F = (int)owner.size();
    std::vector<int> b;
    postorder(X, v, b);
    std::vector<double> d(F, 0.0);
    for (int j = 0; j < F; j++) {
      int n = 0;
      for (size_t k = 0; k < b.size(); k++) if (X.v[b[k]].tip >= 0 && D[(size_t)X.v[b[k]].tip * F + j] >= 0) { d[j] += D[(size_t)X.v[b[k]].tip * F + j]; n++; }
      d[j] = n ? d[j] / n : -1;
    }
    suggest(X, shape(X, D), d, e, many, w);
  }
  // A subtree to another place, a suggested one or any
  void prune(bool guided) {
    Tree N = T;
    std::vector<int> c;
    for (int v = 0; v < (int)N.v.size(); v++) if (place(N, v) && N.v[v].parent != N.root) c.push_back(v);
    if (c.empty()) return;
    const int v = c[pick((int)c.size())], p = N.v[v].parent, s = sibling(N, v), g = N.v[p].parent;
    N.v[s].length += N.v[p].length; N.v[s].parent = g;
    if (N.v[g].left == p) N.v[g].left = s; else N.v[g].right = s;
    const double tm = N.v[s].length;
    std::vector<int> o, e;
    postorder(N, N.root, o);
    for (size_t i = 0; i < o.size(); i++) if (place(N, o[i])) e.push_back(o[i]);
    double ratio = 0;
    size_t i = pick((int)e.size());
    if (guided) {
      std::vector<double> w;
      guide(N, v, e, lineage_distances(assignments()), how_many(), w);
      i = choose_by(w);
      if (e[i] == s) return;                                        // (where it was)
      ratio = std::log(w[std::find(e.begin(), e.end(), s) - e.begin()] / w[i]);
    }
    const int to = e[i], q = N.v[to].parent;
    const double te = N.v[to].length, a = u01() * te;
    N.v[p].left = to; N.v[p].right = v; N.v[p].parent = q; N.v[p].length = te - a;
    N.v[to].parent = p; N.v[to].length = a; N.v[v].parent = p;
    if (N.v[q].left == to) N.v[q].left = p; else N.v[q].right = p;
    accept_free(N, ratio + std::log(te / tm), guided ? "guided prune" : "prune", true);
  }
  void other_gene_tree(int l) {                                     // of the same locus, by its weight
    double u = u01();
    int t = 0;
    while (t + 1 < (int)loci[l].weight.size() && (u -= loci[l].weight[t]) > 0) t++;
    if (t == loci[l].now) return;
    std::pair<double, double> &m = moves["gene tree"];
    m.first++;
    std::swap(t, loci[l].now);
    if (accept_locus(l, 0)) m.second++; else loci[l].now = t;
  }
  // The assignment changes for one species at a time, but the alleles of related polyploids
  // belong together: if a 4x is a parent of an 8x, and at one locus both have their two
  // copies the other way round, neither of them can turn alone. `swaps` lists exchanges of
  // sources in several species: of the lineages below two branches of the tree. Every
  // exchange is its own reverse, and the list does not depend on the assignment.
  std::vector<int> several() const {                                // species with more than one source
    std::vector<int> x;
    for (size_t s = 0; s < sp.size(); s++) if (sp[s].kind != PLAIN && std::count_if(genomes[s].begin(), genomes[s].end(), [](int g) { return g > 0; }) > 1) x.push_back((int)s);
    return x;
  }
  std::vector<std::vector<int>> swaps(const std::vector<int> &who) const {
    const int V = (int)T.v.size(), W = (int)who.size();
    std::vector<int> o, same;
    for (size_t k = 0; k < owner.size(); k++) same.push_back((int)k);
    postorder(T, T.root, o);
    std::vector<std::vector<int>> n(V, std::vector<int>(W, 0)), one(V, std::vector<int>(W, -1));   // sources below a branch
    std::vector<std::vector<char>> below(V, std::vector<char>(V, 0));
    for (size_t i = 0; i < o.size(); i++) {
      const int v = o[i];
      below[v][v] = 1;
      if (T.v[v].left < 0) {
        for (int j = 0; j < W; j++) if (owner[T.v[v].tip] == who[j]) { n[v][j] = 1; one[v][j] = T.v[v].tip; }
      } else for (int side = 0; side < 2; side++) {
        const int c = side ? T.v[v].right : T.v[v].left;
        for (int j = 0; j < W; j++) if (n[c][j]) { n[v][j] += n[c][j]; one[v][j] = one[c][j]; }
        for (int w = 0; w < V; w++) if (below[c][w]) below[v][w] = 1;
      }
    }
    std::set<std::vector<int>> found;
    for (size_t a = 0; a < o.size(); a++) for (size_t b = 0; b < a; b++) {
      const int v = o[a], w = o[b];
      if (below[v][w] || below[w][v]) continue;
      std::vector<int> p = same;
      int changed = 0;
      for (int j = 0; j < W; j++) if (n[v][j] == 1 && n[w][j] == 1) { std::swap(p[one[v][j]], p[one[w][j]]); changed++; }
      if (changed > 1) found.insert(p);
    }
    return std::vector<std::vector<int>>(found.begin(), found.end());
  }
  // The probability of an assignment, without the gene tree (as a logarithm)
  double assignment(const Locus &l, const std::vector<int> &z) const {
    std::map<std::pair<int, int>, std::vector<int>> n;              // species and accession: alleles of every source
    for (size_t a = 0; a < z.size(); a++) if (sp[l.sp[a]].kind != PLAIN) {
      std::vector<int> &x = n[std::make_pair(l.sp[a], l.acc[a])];
      x.resize(sp[l.sp[a]].slots, 0);
      x[z[a]]++;
    }
    double b = 0;
    for (auto &x : n) for (size_t k = 0; k < x.second.size(); k++) {
      const int s = x.first.first;
      if (sp[s].kind == HYBRID) { if (x.second[k]) b += x.second[k] * std::log(share[s][k]); continue; }
      const int c = genomes[s][k] * sp[s].per;
      if (x.second[k] > c) return R_NegInf;
      for (int i = 0; i < x.second[k]; i++) b += std::log((double)(c - i));
    }
    return b;
  }
  void swap_sources() {
    const std::vector<int> who = several();
    if (prior_only || who.size() < 2) return;
    const int swaps_per_locus = who.size() > 6 ? 1 : 4;
    const std::vector<std::vector<int>> known = swaps(who);
    std::pair<double, double> &m = moves["swap"];
    for (size_t l = 0; l < loci.size(); l++) for (int i = 0; i < swaps_per_locus; i++) {
      Locus &L = loci[l];
      std::vector<int> z = L.z, p;
      if (!known.empty() && u01() < 0.75) p = known[pick((int)known.size())];
      else {                                                        // any sources
        // (Of about two species if there are many: the alleles of half of them would all be in wrong places. Such a change is
        // never accepted, but with 38 polyploids, its calculation took gigabytes of memory.)
        const double chance = std::min(0.5, 2.0 / who.size());
        for (size_t k = 0; k < owner.size(); k++) p.push_back((int)k);
        for (size_t j = 0; j < who.size(); j++) if (u01() < chance) {
          std::vector<int> k;
          for (size_t q = 0; q < genomes[who[j]].size(); q++) if (genomes[who[j]][q]) k.push_back(sp[who[j]].slot + (int)q);
          const int x = pick((int)k.size());
          int y = pick((int)k.size() - 1);
          if (y >= x) y++;
          std::swap(p[k[x]], p[k[y]]);
        }
      }
      for (size_t a = 0; a < z.size(); a++) if (sp[L.sp[a]].kind != PLAIN) z[a] = p[sp[L.sp[a]].slot + z[a]] - sp[L.sp[a]].slot;
      if (z == L.z) continue;
      m.first++;
      const double d = assignment(L, z) - assignment(L, L.z);
      if (d == R_NegInf) continue;
      std::swap(z, L.z);
      if (accept_locus((int)l, d)) m.second++; else std::swap(z, L.z);
    }
  }
  // ---- several polyploids together ----
  // If a 6x descends from a 4x, both have the same parents. To find a second parent, both need one
  // more lineage at the same time: with only one of them, the alleles that they share do
  // not fit. So a whole clade of lineages of polyploids gets a copy somewhere else
  // in the tree (`copy`), or one of two such clades is removed (`merge`), or moved (`move`).
  // Both clades have the same species, but not always the same topology (see Form).
  struct Clade { int node; std::vector<int> slots; std::string name; };
  // Has this species more alleles at a locus than are summed at the same time? Then focus() cannot add or
  // remove a source with all its alleles, and single lineages have to be copied and merged, too.
  bool many(int s) const {
    for (size_t l = 0; l < loci.size(); l++) if (std::count(loci[l].sp.begin(), loci[l].sp.end(), s) > block) return true;
    return false;
  }
  // All clades of two or more lineages of polyploids, with every species only once (and single lineages, see above)
  std::vector<Clade> clades(const Tree &X) const {
    std::vector<int> o;
    postorder(X, X.root, o);
    std::vector<Clade> below(X.v.size()), out;
    std::vector<char> good(X.v.size(), 0);
    for (size_t i = 0; i < o.size(); i++) {
      const int v = o[i];
      Clade &c = below[v];
      c.node = v;
      if (X.v[v].left < 0) {
        const int s = owner[X.v[v].tip];
        good[v] = sp[s].kind == POLYPLOID;
        c.slots.push_back(X.v[v].tip); c.name = std::to_string(s) + ",";
        if (good[v] && many(s)) out.push_back(c);
        continue;
      }
      const int l = X.v[v].left, r = X.v[v].right;
      if (!good[l] || !good[r] || v == X.root) continue;
      std::set<int> who;
      c.slots = below[l].slots; c.slots.insert(c.slots.end(), below[r].slots.begin(), below[r].slots.end());
      for (size_t k = 0; k < c.slots.size(); k++) who.insert(owner[c.slots[k]]);
      if (who.size() < c.slots.size()) continue;
      good[v] = 1;
      for (std::set<int>::const_iterator k = who.begin(); k != who.end(); ++k) c.name += std::to_string(*k) + ",";
      out.push_back(c);
    }
    return out;
  }
  int genomes_of(int slot) const { return genomes[owner[slot]][slot - sp[owner[slot]].slot]; }
  std::vector<Clade> to_copy(const Tree &X) const {                 // with the present genomes
    std::vector<Clade> c = clades(X), out;
    for (size_t i = 0; i < c.size(); i++) {
      bool enough = true;
      for (size_t k = 0; k < c[i].slots.size(); k++) if (genomes_of(c[i].slots[k]) < 2) enough = false;
      if (enough) out.push_back(c[i]);
    }
    return out;
  }
  std::vector<std::pair<Clade, Clade>> twins(const Tree &X) const {
    const std::vector<Clade> c = clades(X);
    std::vector<std::pair<Clade, Clade>> out;
    for (size_t i = 0; i < c.size(); i++) for (size_t j = 0; j < c.size(); j++) if (i != j && c[i].name == c[j].name) out.push_back(std::make_pair(c[i], c[j]));
    return out;
  }
  std::vector<int> places_outside(const Tree &X, int clade) const { // not inside the clade
    std::vector<int> in, e = places(X), out;
    postorder(X, clade, in);
    in.pop_back();
    for (size_t i = 0; i < e.size(); i++) if (std::find(in.begin(), in.end(), e[i]) == in.end()) out.push_back(e[i]);
    return out;
  }
  // Takes a clade out of the tree, and returns the length of the branch that it was on
  static double take_clade(Tree &X, int v) {
    std::vector<int> o;
    postorder(X, v, o);
    const int s = sibling(X, v);
    remove_leaf(X, v);
    for (size_t i = 0; i < o.size(); i++) X.v[o[i]].parent = -2;
    for (size_t i = 0; i < o.size(); i++) X.v[o[i]].tip = -1;
    return X.v[s].length;
  }
  // The topology of a clade. The leaves 0, 1, ... are its species, sorted.
  struct Form {
    std::vector<int> left, right, up, leaf;                         // nodes; leaf: number, or -1
    std::vector<int> at;                                            // node of every leaf
    int root;
    int add(int l, int r, int k) {
      const int n = (int)left.size();
      left.push_back(l); right.push_back(r); up.push_back(-1); leaf.push_back(k);
      if (l >= 0) up[l] = up[r] = n; else { if ((int)at.size() <= k) at.resize(k + 1, -1); at[k] = n; }
      return n;
    }
    void below(int v, int k, std::vector<int> &out) const {        // the leaves below v with numbers less than k
      if (left[v] < 0) { if (leaf[v] < k) out.push_back(leaf[v]); return; }
      below(left[v], k, out); below(right[v], k, out);
    }
    // The sister group of leaf k, if there were only the leaves 0 ... k
    std::vector<int> sisters(int k) const {
      std::vector<int> out;
      for (int v = at[k]; out.empty(); v = up[v]) below(left[up[v]] == v ? right[up[v]] : left[up[v]], k, out);
      std::sort(out.begin(), out.end());
      return out;
    }
    int ancestor(const std::vector<int> &x) const {                 // the last common one
      std::vector<int> path, step(left.size(), -1);                 // from the first leaf to the root
      for (int v = at[x[0]]; v >= 0; v = up[v]) { step[v] = (int)path.size(); path.push_back(v); }
      int top = 0;
      for (size_t i = 1; i < x.size(); i++) {
        int v = at[x[i]];
        while (step[v] < 0) v = up[v];
        top = std::max(top, step[v]);
      }
      return path[top];
    }
  };
  int form_of(const Tree &X, int v, const std::vector<int> &species, Form &f) const {
    if (X.v[v].left < 0) return f.root = f.add(-1, -1, (int)(std::lower_bound(species.begin(), species.end(), owner[X.v[v].tip]) - species.begin()));
    const int l = form_of(X, X.v[v].left, species, f), r = form_of(X, X.v[v].right, species, f);
    return f.root = f.add(l, r, -1);
  }
  std::vector<int> species_of(const Clade &c) const {
    std::vector<int> x;
    for (size_t k = 0; k < c.slots.size(); k++) x.push_back(owner[c.slots[k]]);
    std::sort(x.begin(), x.end());
    return x;
  }
  // A copy has a similar topology: its leaves come one after the other, in a fixed order. Each one goes to the same place as in the
  // original (the smallest clade with all its sisters there), or, with this probability, to any place.
  static constexpr double other_place = 0.3;
  static Form similar(const Form &from) {
    Form f;
    f.root = f.add(-1, -1, 0);
    for (int k = 1; k < (int)from.at.size(); k++) {
      const int e = u01() < other_place ? pick((int)f.left.size()) : f.ancestor(from.sisters(k)), p = f.up[e];
      const int q = f.add(e, f.add(-1, -1, k), -1);
      f.up[q] = p;
      if (p < 0) f.root = q; else if (f.left[p] == e) f.left[p] = q; else f.right[p] = q;
    }
    return f;
  }
  // The logarithm of the probability that similar(from) gives `to`
  static double similar(const Form &from, const Form &to) {
    double q = 0;
    for (int k = 1; k < (int)from.at.size(); k++) {
      std::vector<int> same;
      to.below(to.ancestor(from.sisters(k)), k, same);
      std::sort(same.begin(), same.end());
      q += std::log((same == to.sisters(k) ? 1 - other_place : 0) + other_place / (2 * k - 1));
    }
    return q;
  }
  // Puts a clade with the topology f and new lengths at a random point of the branch above e.
  static int new_nodes(Tree &X, const Form &f, int v, const std::vector<int> &slot) {
    int l = -1, r = -1;
    if (f.left[v] >= 0) { l = new_nodes(X, f, f.left[v], slot); r = new_nodes(X, f, f.right[v], slot); }
    const int n = (int)X.v.size();
    X.v.push_back(Node{l, r, -1, l < 0 ? slot[f.leaf[v]] : -1, exp_rand()});
    if (l >= 0) X.v[l].parent = X.v[r].parent = n;
    return n;
  }
  static double put_clade(Tree &X, int e, const Form &f, const std::vector<int> &slot) {
    const int c = new_nodes(X, f, f.root, slot), q = (int)X.v.size(), p = X.v[e].parent;
    const double te = X.v[e].length, a = u01() * te;
    X.v.push_back(Node{e, c, p, -1, te - a});
    X.v[e].length = a; X.v[e].parent = q; X.v[c].parent = q;
    if (X.v[p].left == e) X.v[p].left = q; else X.v[p].right = q;
    return te;
  }
  // A gene tree without some of its leaves; `kept`: the others
  static RawTree without(const RawTree &r, const std::vector<char> &drop, std::vector<int> &kept) {
    const int n = (int)r.group.size(), m = (int)r.parent.size();
    std::vector<std::vector<int>> kids(m);
    std::vector<int> o, now(m, -1);
    for (int v = 0; v < m; v++) if (r.parent[v] >= 0) kids[r.parent[v]].push_back(v); else o.push_back(v);
    for (size_t i = 0; i < o.size(); i++) o.insert(o.end(), kids[o[i]].begin(), kids[o[i]].end());
    RawTree t;
    t.locus = r.locus; t.weight = r.weight; t.locus_weight = r.locus_weight;
    kept.clear();
    for (int v = 0; v < n; v++) if (!drop[v]) { now[v] = (int)kept.size(); kept.push_back(v); t.group.push_back(r.group[v]); }
    t.parent.assign(kept.size(), -1);
    for (size_t i = o.size(); i-- > 0;) if (o[i] >= n) {             // children first
      std::vector<int> k;
      for (size_t j = 0; j < kids[o[i]].size(); j++) if (now[kids[o[i]][j]] >= 0) k.push_back(now[kids[o[i]][j]]);
      if (k.size() < 2) { if (k.size()) now[o[i]] = k[0]; continue; }
      now[o[i]] = (int)t.parent.size();
      t.parent.push_back(-1);
      for (size_t j = 0; j < k.size(); j++) t.parent[k[j]] = now[o[i]];
    }
    return t;
  }
  // The leaves that are close to one of two leaves: for each of them, the smallest group with at least `local` leaves
  std::vector<char> vicinity(const Tree &X, int tip1, int tip2) const {
    std::vector<int> o, size(X.v.size(), 1), at(X.v.size(), 0);
    postorder(X, X.root, o);
    std::vector<char> in(owner.size(), 0);
    for (size_t i = 0; i < o.size(); i++) { at[o[i]] = (int)i; if (X.v[o[i]].left >= 0) size[o[i]] += size[X.v[o[i]].left] + size[X.v[o[i]].right]; }
    for (size_t i = 0; i < o.size(); i++) if (X.v[o[i]].tip >= 0 && (X.v[o[i]].tip == tip1 || X.v[o[i]].tip == tip2)) {
      int v = o[i];
      while (v != X.root && size[v] + 1 < 2 * local) v = X.v[v].parent;
      for (int k = at[v] - size[v] + 1; k <= at[v]; k++) if (X.v[o[k]].tip >= 0) in[X.v[o[k]].tip] = 1;
    }
    return in;
  }
  // The tree of these leaves alone
  static Tree part_of(const Tree &X, const std::vector<char> &in) {
    std::vector<int> o, now(X.v.size(), -1);
    postorder(X, X.root, o);
    Tree N;
    for (size_t i = 0; i < o.size(); i++) {
      const Node &x = X.v[o[i]];
      if (x.left < 0) { if (!in[x.tip]) continue; now[o[i]] = (int)N.v.size(); N.v.push_back(Node{-1, -1, -1, x.tip, x.length}); continue; }
      const int l = now[x.left], r = now[x.right];
      if (l >= 0 && r >= 0) { N.v[l].parent = N.v[r].parent = now[o[i]] = (int)N.v.size(); N.v.push_back(Node{l, r, -1, -1, x.length}); }
      else if (l >= 0 || r >= 0) { now[o[i]] = std::max(l, r); N.v[now[o[i]]].length += x.length; }
    }
    N.root = (int)N.v.size() - 1;
    return N;
  }
  // Divides the alleles of several polyploids at one locus between two lineages each, on tree X with
  // the present genomes: one species after the other, with the exact probabilities as long as the
  // alleles of the later ones are ignored. (Of a species with many alleles, `block` at a
  // time.) The rest of the tree, far away from both lineages, says little about this, and is left out. (The result is
  // only a proposal, so this changes how often it is accepted, and nothing else. It depends on X alone, which is the same for
  // both directions.) With `draw`, z changes; without, it stays. Returns the logarithm of the probability
  // of z in this procedure, or NaN if there are too few other alleles.
  double divide(const Tree &X, const std::vector<std::pair<int, int>> &two, const Locus &L, std::vector<int> &z, bool draw) const {
    const RawTree &tree = L.trees[L.now];
    const int F = (int)owner.size(), n = (int)tree.group.size();
    std::vector<int> when(n, -1);                                   // leaf -> species in `two`, or -1
    for (int i = 0; i < n; i++) for (size_t j = 0; j < two.size(); j++) {
      const int a = tree.group[i], s = owner[two[j].first];
      if (L.sp[a] == s && (z[a] == two[j].first - sp[s].slot || z[a] == two[j].second - sp[s].slot)) when[i] = (int)j;
    }
    if (std::count(when.begin(), when.end(), -1) < 2) return NA_REAL;
    std::vector<char> placed(n, 0);
    double q = 0;
    for (size_t j = 0; j < two.size(); j++) {
      const int s = owner[two[j].first], side[2] = {two[j].first - sp[s].slot, two[j].second - sp[s].slot};
      std::vector<int> mine;
      for (int i = 0; i < n; i++) if (when[i] == (int)j) mine.push_back(i);
      if (mine.empty()) continue;
      std::vector<char> in = vicinity(X, two[j].first, two[j].second);
      int others = 0;
      for (int i = 0; i < n; i++) others += when[i] < 0 && in[sp[L.sp[tree.group[i]]].slot + z[tree.group[i]]];
      if (others < 2) in.assign(owner.size(), 1);                   // (too few alleles at this locus)
      Tree Y = part_of(X, in);
      for (size_t v = 0; v < Y.v.size(); v++) if (Y.v[v].tip == two[j].first) Y.v[v].tip = -2; else if (Y.v[v].tip == two[j].second) Y.v[v].tip = -3;
      Y.genomes.assign(1, genomes[s][side[0]]); Y.genomes.push_back(genomes[s][side[1]]); Y.distinct = true;
      std::vector<int> cap(2);
      for (int k = 0; k < 2; k++) cap[k] = Y.genomes[k] * sp[s].per;
      const Flat x = flat(Y);
      const std::vector<double> &t = x.length;
      for (size_t from = 0; from < mine.size(); from += block) {
        const size_t to = std::min(mine.size(), from + (size_t)block);
        std::vector<char> drop(n, 0);
        RawTree r = tree;
        std::vector<std::vector<int>> fixed(2);
        for (int i = 0; i < n; i++) {
          const int a = tree.group[i];
          r.group[i] = sp[L.sp[a]].slot + z[a];
          if ((when[i] >= 0 && !placed[i]) || !in[r.group[i]]) drop[i] = 1;
          if (when[i] == (int)j && placed[i]) {
            const int k = z[a] == side[1];
            r.group[i] = F + k;
            if ((int)fixed[k].size() <= L.acc[a]) fixed[k].resize(L.acc[a] + 1, 0);
            fixed[k][L.acc[a]]++;
          }
        }
        for (size_t i = from; i < to; i++) { drop[mine[i]] = 0; r.group[mine[i]] = -1 - L.acc[tree.group[mine[i]]]; }
        std::vector<int> kept;
        const RawTree g = without(r, drop, kept);
        const std::unique_ptr<Data> D = make_data(std::vector<RawTree>(1, g), F + 2, set[COARSE]);
        D->fixed = fixed; D->first = F;
        if (sp[s].kind == HYBRID) D->share.assign(2, 0.5);          // (see blend())
        const std::unique_ptr<Compiled> C = D->compile(x, cap);
        const double all = C->eval(t, 0, 0);
        std::vector<std::vector<int>> d(1);
        if (draw) {
          C->draw(t, d, uniform);
          for (size_t i = from; i < to; i++) z[tree.group[mine[i]]] = side[d[0][i - from]];
        } else for (size_t i = from; i < to; i++) d[0].push_back(z[tree.group[mine[i]]] == side[1]);
        q += C->part(t, 0, d[0]) - all;
        for (size_t i = from; i < to; i++) placed[mine[i]] = 1;
      }
    }
    return q;
  }
  // With related polyploids, whole groups of alleles can be in the wrong one of two lineages at a locus, for several
  // species at once. So the alleles below two branches of the tree are dealt out again: one species after
  // the other, the lowest ploidy first. The choice of the branches depends only on the tree. Branches that are
  // close to each other are chosen more often, and so are those with many species below both.
  struct Deal { std::vector<std::pair<int, int>> two; double weight; };
  std::vector<Deal> deals() const {
    const int V = (int)T.v.size();
    std::vector<int> o;
    postorder(T, T.root, o);
    std::vector<std::vector<std::pair<int, int>>> below(V);         // species, slot (sorted; of polyploids with several sources)
    std::vector<int> size(V, 1);
    std::vector<double> depth(V, 0.0);                              // of the upper end of the branch
    std::vector<int> at(V, 0);
    for (size_t i = 0; i < o.size(); i++) {
      const int v = o[i];
      at[v] = (int)i;
      if (T.v[v].left < 0) {
        const int s = owner[T.v[v].tip];
        if (sp[s].kind == POLYPLOID && std::count_if(genomes[s].begin(), genomes[s].end(), [](int g) { return g > 0; }) > 1) below[v].push_back(std::make_pair(s, T.v[v].tip));
      } else {
        const std::vector<std::pair<int, int>> &a = below[T.v[v].left], &b = below[T.v[v].right];
        std::merge(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(below[v]));
        size[v] += size[T.v[v].left] + size[T.v[v].right];
      }
    }
    for (size_t i = o.size(); i-- > 0;) { const int p = T.v[o[i]].parent; if (p >= 0) depth[o[i]] = T.v[p].parent < 0 ? 0 : depth[p] + std::min(T.v[p].length, longest); }
    std::vector<Deal> out;
    std::set<std::vector<std::pair<int, int>>> known;
    for (size_t i = 0; i < o.size(); i++) if (!below[o[i]].empty()) for (size_t j = 0; j + size[o[i]] <= i; j++) {      // (j is not below i)
      const std::vector<std::pair<int, int>> &a = below[o[i]], &b = below[o[j]];
      if (b.empty()) continue;
      Deal d;
      for (size_t x = 0, y = 0; x < a.size() && y < b.size();) {
        if (a[x].first < b[y].first) x++; else if (b[y].first < a[x].first) y++;
        else {
          const int s = a[x].first;
          size_t x1 = x, y1 = y;
          while (x1 < a.size() && a[x1].first == s) x1++;
          while (y1 < b.size() && b[y1].first == s) y1++;
          if (x1 - x == 1 && y1 - y == 1) d.two.push_back(std::make_pair(std::min(a[x].second, b[y].second), std::max(a[x].second, b[y].second)));
          x = x1; y = y1;
        }
      }
      if (d.two.empty() || !known.insert(d.two).second) continue;
      int up = T.v[o[i]].parent;                                    // the last common ancestor
      while (at[o[j]] <= at[up] - size[up]) up = T.v[up].parent;
      const double top = T.v[up].parent < 0 ? 0 : depth[up] + std::min(T.v[up].length, longest);
      d.weight = d.two.size() * std::exp(-0.5 * (depth[o[i]] + depth[o[j]] - 2 * top));
      std::stable_sort(d.two.begin(), d.two.end(), [this](const std::pair<int, int> &x, const std::pair<int, int> &y) { return sp[owner[x.first]].ploidy < sp[owner[y.first]].ploidy; });
      out.push_back(d);
    }
    return out;
  }
  void deal(int times_) {
    if (prior_only || each[last].empty() || ISNAN(total())) return;
    const std::vector<Deal> known = deals();
    if (known.empty()) return;
    std::vector<double> w;
    double all = 0;
    for (size_t i = 0; i < known.size(); i++) all += known[i].weight;
    for (size_t i = 0; i < known.size(); i++) w.push_back(known[i].weight / all);
    std::pair<double, double> &m = moves["deal"];
    for (int i = 0; i < times_; i++) {
      check_interrupt();
      const int l = pick((int)loci.size());
      Locus &L = loci[l];
      const std::vector<std::pair<int, int>> &x = known[choose_by(w)].two;
      std::vector<int> z = L.z;
      double d = 0;
      m.first++;
      if (!possible([&] { d = divide(T, x, L, L.z, false); if (!ISNAN(d)) d -= divide(T, x, L, z, true); })) continue;
      if (ISNAN(d) || z == L.z) continue;
      d += assignment(L, z) - assignment(L, L.z);
      std::swap(z, L.z);
      if (accept_locus(l, d)) m.second++; else std::swap(z, L.z);
    }
  }
  // The probability of every place in `e` for a second clade with the same species as the clade `slots`: the
  // mean of the places that their alleles suggest, each for itself. If there are already two clades,
  // `slots` are the lineages of both, and X is the tree without the second one. So the result
  // is the same before and after `copy`, `merge` and `move`: it does not depend on the way in
  // which the alleles are divided between the two.
  std::vector<double> homes(const Tree &X, const std::vector<int> &slots, const std::vector<int> &e, double many) {
    const size_t F = owner.size(), n = e.size();
    std::vector<double> w(n, 0.0), one;
    std::vector<char> ours(F, 0);
    for (size_t k = 0; k < slots.size(); k++) ours[slots[k]] = 1;
    double alleles = 0;
    if (!prior_only) {
      std::vector<double> D = lineage_distances(assignments());
      for (size_t i = 0; i < F; i++) for (size_t j = 0; j < F; j++) if (ours[i] || ours[j]) D[i * F + j] = -1;
      const Shape s = shape(X, D);
      for (size_t l = 0; l < loci.size(); l++) {
        const std::vector<float> &x = distances((int)l);
        const size_t A = loci[l].z.size();
        std::vector<int> slot(A);
        for (size_t a = 0; a < A; a++) slot[a] = sp[loci[l].sp[a]].slot + loci[l].z[a];
        for (size_t a = 0; a < A; a++) if (ours[slot[a]]) {
          std::vector<double> d(F, 0.0), m(F, 0.0);
          for (size_t b = 0; b < A; b++) if (!ours[slot[b]]) { d[slot[b]] += x[a * A + b]; m[slot[b]]++; }
          for (size_t j = 0; j < F; j++) d[j] = m[j] ? d[j] / m[j] : -1;
          suggest(X, s, d, e, many, one);
          for (size_t i = 0; i < n; i++) w[i] += one[i];
          alleles++;
        }
      }
    }
    for (size_t i = 0; i < n; i++) w[i] = alleles ? 0.9 * w[i] / alleles + 0.1 / n : 1.0 / n;
    return w;
  }
  static size_t where(const std::vector<int> &e, int v) { return std::find(e.begin(), e.end(), v) - e.begin(); }
  // The logarithm of prior(tree with the copy) / prior(tree without) * probability of `merge` / probability of
  // `copy`, without the likelihood, the assignment, Relations and the probability of the place. X, g: the tree and the
  // genomes without the copy; Y: with it.
  double copy_ratio(const Tree &X, const std::vector<std::vector<int>> &g, const Clade &c, double te, const Tree &Y, size_t choices) const {
    double q = 0;
    for (size_t k = 0; k < c.slots.size(); k++) {
      const int s = owner[c.slots[k]], G = sp[s].genomes, K = (int)std::count_if(g[s].begin(), g[s].end(), [](int x) { return x > 0; });
      q += lchoose_int(G - 1, K - 1) - lchoose_int(G - 1, K) + std::log((double)(K + 1) * (g[s][c.slots[k] - sp[s].slot] - 1));
    }
    const double all = (double)places(X).size();                    // 2 * leaves - 1
    for (size_t k = 0; k < c.slots.size(); k++) q -= std::log(all + 2.0 * k);
    return q + std::log(te) + std::log((double)choices) - std::log((double)twins(Y).size());
  }
  // N, g, z (and h): the new state
  void accept_clade(Tree &N, std::vector<std::vector<int>> &g, std::vector<std::vector<int>> &z, double d, std::pair<double, double> &m, std::vector<std::vector<double>> *h = 0) {
    if (!std::isfinite(d)) return;
    for (size_t l = 0; l < loci.size(); l++) d -= assignment(loci[l], loci[l].z);
    const std::vector<double> e[2] = {each[0], each[1]};
    std::vector<std::unique_ptr<Data>> kept[2];
    const double b = prior(N);
    d += b - Lb;
    renumber(N);
    const auto trade = [&] { std::swap(T, N); std::swap(genomes, g); if (h) std::swap(share, *h); for (size_t l = 0; l < loci.size(); l++) std::swap(loci[l].z, z[l]); };
    trade();
    for (size_t l = 0; l < loci.size(); l++) d += assignment(loci[l], loci[l].z);
    for (int k = 0; k < 2; k++) for (size_t l = 0; l < loci.size(); l++) kept[k].push_back(std::move(loci[l].all[k]));
    count(-1, EXAMINED)++;
    const Flat x = flat(T);
    const int good = !(d > R_NegInf) ? 0 : decide(d, last, e, each, [&](int k, size_t l) {
      loci[l].all[k] = data(k, loci[l], loci[l].now, -1);
      return value(*loci[l].all[k], x, std::vector<int>());
    });
    if (good < 0) count(-1, REFUSED)++;
    if (good > 0) { Lb = b; m.second++; return; }
    trade();
    for (int k = 0; k < 2; k++) { each[k] = e[k]; for (size_t l = 0; l < loci.size(); l++) loci[l].all[k] = std::move(kept[k][l]); }
  }
  // The species one after another, and not in the order of the leaves: that depends on the way to this tree
  void in_order(std::vector<std::pair<int, int>> &x) const {
    std::sort(x.begin(), x.end(), [&](const std::pair<int, int> &a, const std::pair<int, int> &b) { return owner[a.first] < owner[b.first]; });
  }
  void together() {
    const double u = u01();
    Tree N = T;
    std::vector<std::vector<int>> g = genomes, z;
    for (size_t l = 0; l < loci.size(); l++) z.push_back(loci[l].z);
    std::vector<std::pair<int, int>> two;                           // lineages that divide their alleles
    double q = 0;
    const auto divide_all = [&](const Tree &X, std::vector<std::vector<int>> &y, bool draw) {
      double x = 0;
      for (size_t l = 0; l < loci.size() && !ISNAN(x); l++) x += divide(X, two, loci[l], y[l], draw);
      return x;
    };
    try {
      if (u < 0.35) {
        std::pair<double, double> &m = moves["copy"];
        m.first++;
        const std::vector<Clade> c = to_copy(T);
        if (c.empty()) return;
        const Clade &x = c[pick((int)c.size())];
        const std::vector<int> species = species_of(x);
        std::vector<int> slot(species.size());
        for (size_t k = 0; k < x.slots.size(); k++) {
          const int s = owner[x.slots[k]], a = x.slots[k] - sp[s].slot;
          std::vector<int> free_;
          for (size_t i = 0; i < g[s].size(); i++) if (!g[s][i]) free_.push_back((int)i);
          const int b = any(free_), n = 1 + pick(g[s][a] - 1);
          g[s][a] -= n; g[s][b] = n;
          slot[std::lower_bound(species.begin(), species.end(), s) - species.begin()] = sp[s].slot + b;
          two.push_back(std::make_pair(x.slots[k], sp[s].slot + b));
        }
        in_order(two);
        const std::vector<int> e = places_outside(N, x.node);
        const std::vector<double> w = homes(T, x.slots, e, how_many());
        const size_t to = choose_by(w);
        Form old;
        form_of(T, x.node, species, old);
        const Form f = similar(old);
        const double te = put_clade(N, e[to], f, slot);
        q = copy_ratio(T, genomes, x, te, N, c.size()) - std::log(w[to]) - similar(old, f);
        std::swap(genomes, g);
        try { q -= divide_all(N, z, true); } catch (...) { std::swap(genomes, g); throw; }
        std::swap(genomes, g);
        accept_clade(N, g, z, q, m);
      } else {
        const bool back = u > 0.7;
        std::pair<double, double> &m = moves[back ? "move" : "merge"];
        m.first++;
        const std::vector<std::pair<Clade, Clade>> c = twins(T);
        if (c.empty()) return;
        const std::pair<Clade, Clade> &x = c[pick((int)c.size())];
        const std::vector<int> species = species_of(x.first);
        std::vector<int> slot(species.size());
        Form old, second;
        form_of(T, x.first.node, species, old);
        form_of(T, x.second.node, species, second);
        for (size_t k = 0; k < x.first.slots.size(); k++) for (size_t j = 0; j < x.second.slots.size(); j++) if (owner[x.first.slots[k]] == owner[x.second.slots[j]]) {
          const int s = owner[x.first.slots[k]], a = x.first.slots[k] - sp[s].slot, b = x.second.slots[j] - sp[s].slot;
          two.push_back(std::make_pair(x.first.slots[k], x.second.slots[j]));
          slot[std::lower_bound(species.begin(), species.end(), s) - species.begin()] = x.second.slots[j];
          if (back) continue;
          g[s][a] += g[s][b]; g[s][b] = 0;
          for (size_t l = 0; l < loci.size(); l++) for (size_t i = 0; i < z[l].size(); i++) if (loci[l].sp[i] == s && z[l][i] == b) z[l][i] = a;
        }
        in_order(two);
        std::vector<std::vector<int>> now;
        for (size_t l = 0; l < loci.size(); l++) now.push_back(loci[l].z);
        q = divide_all(T, now, false);
        const int place = sibling(N, x.second.node);
        const double te = take_clade(N, x.second.node);
        const std::vector<int> e = places_outside(N, x.first.node);
        std::vector<int> both = x.first.slots;
        both.insert(both.end(), x.second.slots.begin(), x.second.slots.end());
        const std::vector<double> w = homes(N, both, e, how_many());
        q += std::log(w[where(e, place)]) + similar(old, second);
        if (!back) {
          std::swap(genomes, g);
          const size_t choices = to_copy(N).size();
          std::swap(genomes, g);
          accept_clade(N, g, z, q - copy_ratio(N, g, x.first, te, T, choices), m);
          return;
        }
        const Form f = similar(old);
        const size_t i = choose_by(w);
        const double to = put_clade(N, e[i], f, slot);
        q -= std::log(w[i]) + similar(old, f) + divide_all(N, z, true);
        accept_clade(N, g, z, q + std::log(to / te) + std::log((double)c.size() / twins(N).size()), m);
      }
    } catch (std::runtime_error &e) {                               // (an assignment that cannot be calculated, see possible())
      if (!std::strstr(e.what(), "too many states") && !std::strstr(e.what(), "impossible")) throw;
    }
  }
  // ---- the parents get a lineage where their descendants already have one ----
  // A 4x with two different lineages has descendants with both. If they are related, one of the two groups of lineages is
  // often complete, but in the other one some species are missing, and all their alleles are in the first one. This
  // holds the two groups together, and one species alone cannot change it. So all missing species get a lineage in the second
  // group at the same time (`complete`), one after the other, mostly at the same place as in the first
  // group. The way back is `reduce`.
  struct Pair { int first, second; };                               // clades: all species of the second one are in the first one, too
  struct Group { std::vector<int> species; int size; };             // size: nodes below, or 0: not a clade of polyploids with every species once
  std::vector<Group> groups(const Tree &X, std::vector<int> &o) const {
    postorder(X, X.root, o);
    std::vector<Group> g(X.v.size());
    for (size_t i = 0; i < o.size(); i++) {
      const Node &n = X.v[o[i]];
      Group &x = g[o[i]];
      x.size = 0;
      if (n.left < 0) { if (sp[owner[n.tip]].kind == POLYPLOID) { x.species.assign(1, owner[n.tip]); x.size = 1; } continue; }
      const Group &l = g[n.left], &r = g[n.right];
      if (!l.size || !r.size || o[i] == X.root) continue;
      std::merge(l.species.begin(), l.species.end(), r.species.begin(), r.species.end(), std::back_inserter(x.species));
      if (std::adjacent_find(x.species.begin(), x.species.end()) == x.species.end()) x.size = l.size + r.size + 1; else x.species.clear();
    }
    return g;
  }
  // All pairs that can be completed (with the genomes g), or, with `equal`, all pairs with the same two or more species
  std::vector<Pair> couples_of_groups(const Tree &X, const std::vector<std::vector<int>> &g, bool equal) const {
    std::vector<int> o;
    const std::vector<Group> x = groups(X, o);
    std::vector<int> slot(sp.size());
    std::vector<Pair> out;
    for (size_t i = 0; i < o.size(); i++) {
      const Group &a = x[o[i]];
      if (a.size < 3) continue;
      for (int k = (int)i - a.size + 1; k <= (int)i; k++) if (X.v[o[k]].left < 0) slot[owner[X.v[o[k]].tip]] = X.v[o[k]].tip;
      for (size_t j = 0; j < o.size(); j++) {
        const Group &b = x[o[j]];
        if (!b.size || (equal ? b.species.size() != a.species.size() : b.species.size() >= a.species.size())) continue;
        if (((int)j > (int)i - a.size && j <= i) || ((int)i > (int)j - b.size && i <= j)) continue;              // (one is a part of the other)
        if (!std::includes(a.species.begin(), a.species.end(), b.species.begin(), b.species.end())) continue;
        bool good = true;
        if (!equal) for (size_t k = 0; k < a.species.size() && good; k++) {
          const int s = a.species[k];
          if (!std::binary_search(b.species.begin(), b.species.end(), s)) good = g[s][slot[s] - sp[s].slot] > 1;
        }
        if (good) out.push_back(Pair{o[i], o[j]});
      }
    }
    return out;
  }
  // The species that leave the second group in `reduce`: all with a low ploidy (mostly the parents), or any. With
  // `chosen`: the probability of this choice. (Some always stay.)
  std::vector<int> leaving(const std::vector<int> &species) const {
    const int n = (int)species.size();
    std::vector<int> x = species, out;
    std::vector<int> level;
    for (int k = 0; k < n; k++) level.push_back(sp[species[k]].ploidy);
    std::sort(level.begin(), level.end());
    level.erase(std::unique(level.begin(), level.end()), level.end());
    if (level.size() > 1 && u01() < 0.5) {
      const int most = level[pick((int)level.size() - 1)];
      for (int k = 0; k < n; k++) if (sp[species[k]].ploidy <= most) out.push_back(species[k]);
      return out;
    }
    const int m = 1 + pick(n - 1);
    for (int k = 0; k < m; k++) std::swap(x[k], x[k + pick(n - k)]);
    out.assign(x.begin(), x.begin() + m);
    std::sort(out.begin(), out.end());
    return out;
  }
  double leaving(const std::vector<int> &species, const std::vector<int> &chosen) const {
    const int n = (int)species.size(), m = (int)chosen.size();
    const double any_ = std::exp(-lchoose_int(n, m)) / (n - 1);
    std::set<int> level;
    int most = 0, below = 0;
    for (int k = 0; k < n; k++) level.insert(sp[species[k]].ploidy);
    for (int k = 0; k < m; k++) most = std::max(most, sp[chosen[k]].ploidy);
    for (int k = 0; k < n; k++) below += sp[species[k]].ploidy <= most;
    if (level.size() < 2) return std::log(any_);
    return std::log(0.5 * any_ + (below == m ? 0.5 / (level.size() - 1) : 0));
  }
  // Leaves of a clade, by species
  std::map<int, int> leaves_of(const Tree &X, int v) const {
    std::vector<int> o;
    std::map<int, int> x;
    postorder(X, v, o);
    for (size_t i = 0; i < o.size(); i++) if (X.v[o[i]].left < 0) x[owner[X.v[o[i]].tip]] = o[i];
    return x;
  }
  // The branches of the clade with the leaves `in` (with the one above it): where species s goes if its place is like that
  // in the clade with the leaves `from` (first), and all
  std::vector<int> places_like(const Tree &X, const std::map<int, int> &from, const std::map<int, int> &in, int s) const {
    std::vector<int> o, same;
    for (int v = from.at(s); same.empty(); v = X.v[v].parent) {
      o.clear();
      postorder(X, sibling(X, v), o);
      for (size_t i = 0; i < o.size(); i++) if (X.v[o[i]].left < 0) { const std::map<int, int>::const_iterator k = in.find(owner[X.v[o[i]].tip]); if (k != in.end()) same.push_back(k->second); }
    }
    const auto ancestor = [&X](const std::vector<int> &x) {
      std::vector<int> path;
      for (int v = x[0]; v >= 0; v = X.v[v].parent) path.push_back(v);
      size_t top = 0;
      for (size_t i = 1; i < x.size(); i++) for (int v = x[i]; v >= 0; v = X.v[v].parent) {
        const size_t k = std::find(path.begin(), path.end(), v) - path.begin();
        if (k < path.size()) { top = std::max(top, k); break; }
      }
      return path[top];
    };
    std::vector<int> all, out(1, ancestor(same));
    for (std::map<int, int>::const_iterator k = in.begin(); k != in.end(); ++k) all.push_back(k->second);
    o.clear();
    postorder(X, ancestor(all), o);
    out.insert(out.end(), o.begin(), o.end());
    return out;
  }
  static double place_like(const std::vector<int> &e, int v) {      // probability of the branch v
    return (e[0] == v ? 1 - other_place : 0) + other_place / (e.size() - 1.0);
  }
  static int top_of(const Tree &X, const std::map<int, int> &in) {
    int v = in.begin()->second;
    std::vector<int> o;
    for (;; v = X.v[v].parent) { o.clear(); postorder(X, v, o); if (o.size() >= 2 * in.size() - 1) return v; }
  }
  void complete() {
    const bool add = u01() < 0.5;
    std::pair<double, double> &m = moves[add ? "complete" : "reduce"];
    m.first++;
    const std::vector<Pair> c = couples_of_groups(T, genomes, !add);
    if (c.empty()) return;
    const Pair x = c[pick((int)c.size())];
    Tree N = T;
    std::vector<std::vector<int>> g = genomes, z = assignments();
    const std::map<int, int> from = leaves_of(T, x.first);
    std::map<int, int> in = leaves_of(T, x.second);
    std::vector<int> all, some;                                     // species of the first group, and those that come or go
    for (std::map<int, int>::const_iterator k = from.begin(); k != from.end(); ++k) { all.push_back(k->first); if (add && !in.count(k->first)) some.push_back(k->first); }
    if (!add) some = leaving(all);
    const bool stretch = u01() < 0.5;                               // a new length of the branch above the complete second group (from the prior)
    std::vector<std::pair<int, int>> two;
    double q = leaving(all, some) * (add ? 1 : -1);
    // the prior of the numbers of genomes, and the choice of these numbers; few: without the new lineages
    const auto numbers = [&](const std::vector<std::vector<int>> &few, int s, int a) {
      const int G = sp[s].genomes, K = (int)std::count_if(few[s].begin(), few[s].end(), [](int y) { return y > 0; });
      return lchoose_int(G - 1, K - 1) - lchoose_int(G - 1, K) + std::log((double)(K + 1) * (few[s][a] - 1));
    };
    const auto divide_all = [&](const Tree &X, std::vector<std::vector<int>> &y, bool draw) {
      double d = 0;
      for (size_t l = 0; l < loci.size() && !ISNAN(d); l++) d += divide(X, two, loci[l], y[l], draw);
      return d;
    };
    try {
      if (add) {
        for (size_t k = 0; k < some.size(); k++) {
          const int s = some[k], a = T.v[from.at(s)].tip - sp[s].slot;
          std::vector<int> free_;
          for (size_t i = 0; i < g[s].size(); i++) if (!g[s][i]) free_.push_back((int)i);
          const int b = any(free_), n = 1 + pick(g[s][a] - 1);
          q += numbers(genomes, s, a) - std::log((double)places(N).size());
          g[s][a] -= n; g[s][b] = n;
          two.push_back(std::make_pair(sp[s].slot + a, sp[s].slot + b));
          const std::vector<int> e = places_like(N, from, in, s);
          const int v = u01() < other_place ? e[1 + pick((int)e.size() - 1)] : e[0];
          const double len = new_length(), te = put(N, v, sp[s].slot + b, len);
          q += std::log(te / place_like(e, v)) - extra(len);
          in[s] = leaf(N, sp[s].slot + b);
        }
        if (stretch) N.v[top_of(N, in)].length = exp_rand();
        q += std::log((double)c.size()) - std::log((double)couples_of_groups(N, g, true).size());
        std::swap(genomes, g);
        try { q -= divide_all(N, z, true); } catch (...) { std::swap(genomes, g); throw; }
        std::swap(genomes, g);
      } else {
        for (size_t k = 0; k < some.size(); k++) two.push_back(std::make_pair(T.v[from.at(some[k])].tip, T.v[in.at(some[k])].tip));
        std::vector<std::vector<int>> now = z;
        q += divide_all(T, now, false);
        if (stretch) N.v[top_of(N, in)].length = exp_rand();
        for (size_t k = some.size(); k-- > 0;) {                    // (backwards, so that the places are the same)
          const int s = some[k], a = two[k].first - sp[s].slot, b = two[k].second - sp[s].slot, l = in.at(s), v = sibling(N, l);
          const double len = N.v[l].length, te = take(N, l);
          in.erase(s);
          g[s][a] += g[s][b]; g[s][b] = 0;
          for (size_t i = 0; i < loci.size(); i++) for (size_t j = 0; j < z[i].size(); j++) if (loci[i].sp[j] == s && z[i][j] == b) z[i][j] = a;
          q += extra(len) - std::log(te / place_like(places_like(N, from, in, s), v)) + std::log((double)places(N).size());
        }
        for (size_t k = 0; k < some.size(); k++) q -= numbers(g, some[k], two[k].first - sp[some[k]].slot);
        q += std::log((double)c.size()) - std::log((double)couples_of_groups(N, g, false).size());
      }
    } catch (std::runtime_error &e) {
      if (!std::strstr(e.what(), "too many states") && !std::strstr(e.what(), "impossible")) throw;
      return;
    }
    accept_clade(N, g, z, q + (add ? daring : 0), m);
  }
  // As long as some alleles of a hybrid keep their source, it can hardly get or lose its second lineage. So here all of
  // them are divided anew at the same time, with the probabilities of divide() for equal shares. The shares are not
  // part of this: given the division, their distribution is known (beta), so the probability of a division is the
  // mean over all shares, and new ones are drawn afterwards.
  void blend(int s, int n) {
    if (n < 1 || each[last].size() != loci.size() || ISNAN(total())) return;
    f = s; two.assign(1, 0); two.push_back(1);
    if (!prior_only) look();                                        // (the tree without the two lineages stays the same)
    for (int i = 0; i < n && !ISNAN(total()); i++) { check_interrupt(); blend(s); }
    two.clear(); aim.rows.clear();
  }
  struct Mixed { Tree T; std::vector<std::vector<int>> g, z; std::vector<std::vector<double>> h; double q; std::string what; };     // tree, genomes, sources, shares
  void blend(int s) {
    Mixed x;
    const bool good = remix(s, 1, x);
    std::pair<double, double> &m = moves[x.what];
    m.first++;
    if (good) accept_clade(x.T, x.g, x.z, x.q, m, &x.h);
  }
  // Such a change of hybrid s (after look()), and q for accept_clade(); false: it cannot be calculated
  bool remix(int s, double most, Mixed &r) {
    const std::vector<std::pair<int, int>> sides(1, std::make_pair(sp[s].slot, sp[s].slot + 1));
    std::vector<std::vector<int>> &g = r.g, &z = r.z;
    std::vector<std::vector<double>> &h = r.h;
    g = genomes; z = assignments(); h = share;
    // the alleles of both lineages
    const auto numbers = [&](const std::vector<std::vector<int>> &y) {
      std::vector<int> n(2, 0);
      for (size_t l = 0; l < loci.size(); l++) for (size_t i = 0; i < y[l].size(); i++) if (loci[l].sp[i] == s) n[y[l][i]]++;
      return n;
    };
    // the probability of a division in this procedure; with `draw`, y changes
    const auto divide_all = [&](const Tree &X, std::vector<std::vector<int>> &y, bool draw) {
      double x = 0;
      for (size_t l = 0; l < loci.size(); l++) {
        const double q = divide(X, sides, loci[l], y[l], draw);
        if (!ISNAN(q)) { x += q; continue; }
        for (size_t i = 0; i < y[l].size(); i++) if (loci[l].sp[i] == s) { if (draw) y[l][i] = pick(2); x -= M_LN2; }   // (no other alleles)
      }
      return x;
    };
    // the mean over all shares, divided by the probability with the shares p (which accept_clade() uses)
    const auto mean = [&](const std::vector<int> &n, const std::vector<double> &p) {
      double x = std::lgamma(n[0] + 1.0) + std::lgamma(n[1] + 1.0) - std::lgamma(n[0] + n[1] + 2.0);
      for (int k = 0; k < 2; k++) if (n[k]) x -= n[k] * std::log(p[k]);
      return x;
    };
    Offer x = offer(T, genomes[s][0] > 0, genomes[s][1] > 0, most);
    r.what = std::string(x.what) + ", all alleles";
    try {
      if (genomes[s][0] && genomes[s][1]) x.q += divide_all(T, z, false) - mean(numbers(z), share[s]);
      for (int k = 0; k < 2; k++) { g[s][k] = x.in[k]; h[s][k] = x.in[k]; }
      if (x.in[0] && x.in[1]) {
        std::swap(genomes, g);
        try { x.q -= divide_all(x.T, z, true); } catch (...) { std::swap(genomes, g); throw; }
        std::swap(genomes, g);
        const std::vector<int> n = numbers(z);
        const double a = gamma_int(1 + n[0]), b = gamma_int(1 + n[1]);
        h[s][0] = a / (a + b); h[s][1] = b / (a + b);
        x.q += mean(n, h[s]);
      } else for (size_t l = 0; l < loci.size(); l++) for (size_t i = 0; i < z[l].size(); i++) if (loci[l].sp[i] == s) z[l][i] = x.in[0] ? 0 : 1;
    } catch (std::runtime_error &y) {
      if (!std::strstr(y.what(), "too many states") && !std::strstr(y.what(), "impossible")) throw;
      return false;
    }
    r.T = x.T; r.q = x.q;
    renumber(r.T);
    return true;
  }
  // Two close relatives, and the wrong one is the hybrid: neither of them can change alone. So the hybrid loses its second
  // lineage, and then its relative gets one, with a single decision for both. The way back goes through
  // the same tree in between, in which none of the two is a hybrid; there, close relatives are chosen more often.
  std::vector<double> kin(const Tree &X, int s, const std::vector<int> &others) const {
    std::vector<double> up(X.v.size(), -1.0), w;                    // distance of the ancestors
    double d = 0, all = 0;
    for (int v = leaf(X, only(s)); v >= 0; v = X.v[v].parent) { up[v] = d; d += std::min(X.v[v].length, longest); }
    for (size_t i = 0; i < others.size(); i++) {
      double x = 0;
      int v = leaf(X, only(others[i]));
      while (up[v] < 0) { x += std::min(X.v[v].length, longest); v = X.v[v].parent; }
      w.push_back(std::exp(-(x + up[v])));
      all += w.back();
    }
    for (size_t i = 0; i < w.size(); i++) w[i] /= all;
    return w;
  }
  int only(int s) const { return sp[s].slot + (genomes[s][0] ? 0 : 1); }
  void exchange_roles() {
    if (!prior_only && (each[last].size() != loci.size() || ISNAN(total()))) return;
    std::vector<int> mixed, pure;
    for (size_t s = 0; s < sp.size(); s++) if (sp[s].kind == HYBRID) (genomes[s][0] && genomes[s][1] ? mixed : pure).push_back((int)s);
    if (mixed.empty() || pure.empty()) return;
    std::pair<double, double> &m = moves["another hybrid"];
    m.first++;
    const int a = any(mixed);
    const auto swap_in = [&](Mixed &x) { std::swap(T, x.T); std::swap(genomes, x.g); std::swap(share, x.h); for (size_t l = 0; l < loci.size(); l++) std::swap(loci[l].z, x.z[l]); };
    const auto advised = [&](int s, Mixed &x) { f = s; two.assign(1, 0); two.push_back(1); if (!prior_only) look(); const bool good = remix(s, 0.7, x); two.clear(); aim.rows.clear(); return good; };
    Mixed x, y;
    if (!advised(a, x)) return;
    swap_in(x);                                                     // (x: now the state before)
    bool good = false;
    double q = x.q;
    try {
      const std::vector<double> w = kin(T, a, pure);
      const int b = pure[choose_by(w)];
      std::vector<int> back;                                        // from b, a is chosen among these
      size_t k = 0;
      for (size_t i = 0; i < pure.size(); i++) if (pure[i] != b) back.push_back(pure[i]); else k = i;
      back.push_back(a);
      q += std::log(kin(T, b, back).back() / w[k]);
      good = advised(b, y);
    } catch (...) { swap_in(x); two.clear(); aim.rows.clear(); throw; }
    swap_in(x);
    if (good) accept_clade(y.T, y.g, y.z, q + y.q + daring, m, &y.h);
  }
  // ---- a descendant changes its parent ----
  // A descendant has a lineage next to every lineage of its parent. To change to another parent (often a close
  // relative of the first one), all of them have to move at the same time: in between, it would have no polyploid
  // parent, or only a part of it. So all lineages of polyploid c are taken out of the tree here, and some of them
  // come back at other places. With `with`, a lineage of c takes along the lineages of these species
  // that are in the same clade. The rest of the tree (X) stays as it is, and the way back starts from the same X.
  struct Unit { int node, at, slot; double share; };                // a clade; on the branch of X above `at`, with this share of the branch below it
  struct Rest {
    Tree X;
    std::vector<int> o, size, depth;                               // nodes, leaves below them, steps from the root
    std::vector<double> height;                                    // distance from the root
    std::vector<std::vector<int>> name;                            // species below, if all are polyploids and none is there twice
    std::vector<int> e;                                            // possible places (not above a clade of `with` alone: it would become a part of the unit)
  };
  bool take_units(int c, const std::vector<char> &with, std::vector<Unit> &units, Rest &r) const {
    std::vector<int> o;
    postorder(T, T.root, o);
    std::vector<char> inside(T.v.size(), 0), alone;
    std::vector<int> first(T.v.size(), -1);                        // the first slot of c below
    for (size_t i = 0; i < o.size(); i++) {
      const Node &x = T.v[o[i]];
      if (x.left < 0) { const int s = owner[x.tip]; inside[o[i]] = s == c || with[s]; if (s == c) first[o[i]] = x.tip; continue; }
      inside[o[i]] = inside[x.left] && inside[x.right];
      const int a = first[x.left], b = first[x.right];
      first[o[i]] = a < 0 ? b : b < 0 ? a : std::min(a, b);
    }
    std::vector<char> gone(T.v.size(), 0), unit(T.v.size(), 0);
    units.clear();
    for (size_t i = 0; i < o.size(); i++) {
      const int v = o[i], p = T.v[v].parent;
      if (v != T.root && inside[v] && first[v] >= 0 && !inside[p]) { units.push_back(Unit{v, -1, first[v], 0}); unit[v] = 1; gone[p] = 1; }
    }
    std::sort(units.begin(), units.end(), [](const Unit &a, const Unit &b) { return a.slot < b.slot; });
    r.X = T;
    for (size_t k = 0; k < units.size(); k++) {
      Unit &u = units[k];
      u.at = sibling(T, u.node);
      while (gone[u.at]) u.at = unit[T.v[u.at].left] ? T.v[u.at].right : T.v[u.at].left;
      for (int v = u.at; v != T.v[u.node].parent; v = T.v[v].parent) u.share += T.v[v].length;
      const int p = r.X.v[u.node].parent;
      remove_leaf(r.X, u.node);
      r.X.v[u.node].parent = p;                                    // (for put_units())
    }
    for (size_t k = 0; k < units.size(); k++) {
      if (!place(r.X, units[k].at)) return false;
      units[k].share /= r.X.v[units[k].at].length;
    }
    const size_t n = r.X.v.size();
    r.o.clear(); r.e.clear();
    postorder(r.X, r.X.root, r.o);
    r.size.assign(n, 0); r.depth.assign(n, 0); r.height.assign(n, 0.0); r.name.assign(n, std::vector<int>());
    for (size_t i = r.o.size(); i-- > 0;) if (r.o[i] != r.X.root) { const int v = r.o[i], p = r.X.v[v].parent; r.depth[v] = r.depth[p] + 1; r.height[v] = r.height[p] + r.X.v[v].length; }
    alone.assign(n, 0);
    for (size_t i = 0; i < r.o.size(); i++) {
      const int v = r.o[i];
      const Node &x = r.X.v[v];
      alone[v] = x.left < 0 ? inside[v] : alone[x.left] && alone[x.right];
      if (place(r.X, v) && !alone[v]) r.e.push_back(v);
      if (x.left < 0) { r.size[v] = 1; if (sp[owner[x.tip]].kind == POLYPLOID) r.name[v].push_back(owner[x.tip]); continue; }
      r.size[v] = r.size[x.left] + r.size[x.right];
      const std::vector<int> &a = r.name[x.left], &b = r.name[x.right];
      if (a.empty() || b.empty()) continue;
      std::merge(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(r.name[v]));
      if (std::adjacent_find(r.name[v].begin(), r.name[v].end()) != r.name[v].end()) r.name[v].clear();
    }
    return true;
  }
  static Tree put_units(const Rest &r, std::vector<Unit> units) {
    Tree N = r.X;
    std::sort(units.begin(), units.end(), [](const Unit &a, const Unit &b) { return a.at != b.at ? a.at < b.at : a.share < b.share; });
    for (size_t i = 0; i < units.size();) {
      const int at = units[i].at, q = r.X.v[at].parent;
      const double t = r.X.v[at].length;
      int now = at;
      double below = 0;
      for (; i < units.size() && units[i].at == at; i++) {
        const int u = units[i].node, p = r.X.v[u].parent;
        N.v[now].length = (units[i].share - below) * t; N.v[now].parent = p;
        N.v[p].left = now; N.v[p].right = u; N.v[p].tip = -1;
        now = p; below = units[i].share;
      }
      N.v[now].length = (1 - below) * t; N.v[now].parent = q;
      if (N.v[q].left == at) N.v[q].left = now; else N.v[q].right = now;
    }
    return N;
  }
  // How far are two branches from each other? Leaves below their last common ancestor, then the length of the way
  static std::pair<int, double> way(const Rest &r, int a, int b) {
    int x = a, y = b;
    while (x != y) if (r.depth[x] >= r.depth[y]) x = r.X.v[x].parent; else y = r.X.v[y].parent;
    return std::make_pair(r.size[x], (r.height[a] - r.height[x]) + (r.height[b] - r.height[x]));
  }
  static int steps(const Rest &r, int a, int b) {
    int x = a, y = b, n = 0;
    for (; x != y; n++) if (r.depth[x] >= r.depth[y]) x = r.X.v[x].parent; else y = r.X.v[y].parent;
    return n;
  }
  // Pairs of a's and b's: always the two that are closest to each other. -1: nothing left. (The same with a and b exchanged.)
  static std::vector<int> partners(const Rest &r, const std::vector<int> &a, const std::vector<int> &b) {
    std::vector<int> out(a.size(), -1);
    std::vector<char> used(b.size(), 0);
    std::vector<std::vector<std::pair<int, double>>> d(a.size());
    for (size_t i = 0; i < a.size(); i++) for (size_t j = 0; j < b.size(); j++) d[i].push_back(way(r, a[i], b[j]));
    for (size_t k = 0; k < std::min(a.size(), b.size()); k++) {
      int x = -1, y = -1;
      for (size_t i = 0; i < a.size(); i++) if (out[i] < 0) for (size_t j = 0; j < b.size(); j++) if (!used[j] && (x < 0 || d[i][j] < d[x][y])) { x = (int)i; y = (int)j; }
      out[x] = y; used[y] = 1;
    }
    return out;
  }
  // The relatives to which some units (`m`: yes or no for each) can move from their places next to `name`: to every one of
  // these places belongs one next to the relative. `to`: these places; weight: close relatives are better.
  struct Relative { std::vector<int> name, to; double weight; };
  std::vector<Relative> relatives(const Rest &r, const std::map<std::vector<int>, std::vector<int>> &nodes, const std::vector<Unit> &units, const std::vector<char> &m,
                                  const std::vector<int> &name, const std::vector<char> &with) const {
    std::vector<Relative> out;
    const std::vector<int> &a = nodes.at(name);
    for (std::map<std::vector<int>, std::vector<int>>::const_iterator x = nodes.begin(); x != nodes.end(); ++x) {
      if (x->first == name) continue;
      bool good = false;
      for (size_t k = 0; k < x->first.size(); k++) if (!with[x->first[k]]) good = true;    // (otherwise it would become a part of the unit)
      for (size_t k = 0; k < units.size() && good; k++) if (!m[k] && r.name[units[k].at] == x->first) good = false;
      if (!good) continue;
      const std::vector<int> p = partners(r, a, x->second);
      Relative y;
      y.name = x->first; y.weight = 0;
      int n = 0;
      for (size_t k = 0; k < units.size() && good; k++) if (m[k]) {
        const int i = p[std::find(a.begin(), a.end(), units[k].at) - a.begin()];
        if (i < 0) { good = false; break; }
        y.to.push_back(x->second[i]);
        y.weight += way(r, units[k].at, x->second[i]).first; n++;
      }
      if (!good) continue;
      y.weight = std::pow(y.weight / n, -2.0);
      out.push_back(y);
    }
    return out;
  }
  // From one parent (or group of relatives) to another one, with all lineages that are next to it
  void follow(int c, const std::vector<char> &with) {
    std::pair<double, double> &m = moves["another parent"];
    m.first++;
    std::vector<Unit> units;
    Rest r;
    if (!take_units(c, with, units, r)) return;
    const std::vector<int> old = r.name[units[pick((int)units.size())].at];
    if (old.empty()) return;
    std::map<std::vector<int>, std::vector<int>> nodes;
    for (size_t i = 0; i < r.o.size(); i++) if (!r.name[r.o[i]].empty()) nodes[r.name[r.o[i]]].push_back(r.o[i]);
    std::vector<char> now;
    for (size_t k = 0; k < units.size(); k++) now.push_back(r.name[units[k].at] == old);
    const std::vector<Relative> x = relatives(r, nodes, units, now, old, with);
    if (x.empty()) return;
    std::vector<double> w;
    double all = 0, back = 0, q = 0;
    for (size_t k = 0; k < x.size(); k++) { w.push_back(x[k].weight); all += x[k].weight; }
    for (size_t k = 0; k < w.size(); k++) w[k] /= all;
    const Relative &to = x[choose_by(w)];
    for (size_t k = 0, i = 0; k < units.size(); k++) if (now[k]) { q += std::log(r.X.v[to.to[i]].length / r.X.v[units[k].at].length); units[k].at = to.to[i++]; }
    const std::vector<Relative> y = relatives(r, nodes, units, now, to.name, with);
    bool found = false;
    for (size_t k = 0; k < y.size(); k++) { back += y[k].weight; if (y[k].name == old) found = true; }
    if (!found) return;
    Tree N = put_units(r, units);
    m.first--;                                                     // (accept_free() counts, too)
    accept_free(N, q + std::log(all / back), "another parent", true);
  }
  // The probability of every place for a lineage that leaves the branch j: it stays there, or it goes to another one, mostly near
  static std::vector<double> departures(const Rest &r, int j) {
    std::vector<double> w;
    double sum = 0;
    for (size_t i = 0; i < r.e.size(); i++) { w.push_back(r.e[i] == j ? 0 : std::pow(3.0, -steps(r, r.e[i], j))); sum += w[i]; }
    for (size_t i = 0; i < w.size(); i++) w[i] = r.e[i] == j ? 0.4 : 0.5 * w[i] / sum + 0.1 / (w.size() - 1);
    return w;
  }
  // If c is a descendant of t, some of its lineages leave it. If not, the closest ones go to the lineages of t.
  void adopt(int c, const std::vector<char> &with, int t) {
    static const char *const join = "to a parent", *const leave = "from a parent";
    std::vector<Unit> units;
    Rest r;
    if (!take_units(c, with, units, r) || r.e.size() < 2) return;
    std::vector<int> to;                                           // the lineages of t
    for (int k = 0; k < sp[t].slots; k++) for (size_t i = 0; i < r.o.size(); i++) if (r.X.v[r.o[i]].tip == sp[t].slot + k) to.push_back(r.o[i]);
    const auto there = [&](int j) { std::vector<int> k; for (size_t i = 0; i < units.size(); i++) if (units[i].at == j) k.push_back((int)i); return k; };
    const auto child = [&]() { for (size_t j = 0; j < to.size(); j++) if (there(to[j]).empty()) return false; return true; };
    const auto closest = [&]() { std::vector<int> at; for (size_t i = 0; i < units.size(); i++) at.push_back(units[i].at); return partners(r, to, at); };
    const bool before = child();
    moves[before ? leave : join].first++;
    if (units.size() < to.size()) return;
    double q = 0;
    if (!before) {
      const std::vector<int> k = closest();
      for (size_t j = 0; j < to.size(); j++) {
        Unit &u = units[k[j]];
        q += std::log(departures(r, to[j])[where(r.e, u.at)]);
        if (u.at == to[j]) continue;
        q += std::log(r.X.v[to[j]].length / r.X.v[u.at].length);
        u.at = to[j]; u.share = u01();
      }
      for (size_t j = 0; j < to.size(); j++) q -= std::log((double)there(to[j]).size());
    } else {
      std::vector<int> k;
      for (size_t j = 0; j < to.size(); j++) { const std::vector<int> x = there(to[j]); k.push_back(any(x)); q += std::log((double)x.size()); }
      for (size_t j = 0; j < to.size(); j++) {
        const std::vector<double> w = departures(r, to[j]);
        const size_t i = choose_by(w);
        q -= std::log(w[i]);
        if (r.e[i] == to[j]) continue;
        Unit &u = units[k[j]];
        q += std::log(r.X.v[r.e[i]].length / r.X.v[u.at].length);
        u.at = r.e[i]; u.share = u01();
      }
      if (child() || closest() != k) return;                       // (there would be no way back)
    }
    Tree N = put_units(r, units);
    moves[before ? leave : join].first--;                          // (accept_free() counts, too)
    accept_free(N, q, before ? leave : join, true);
  }
  // All lineages of c go to the parents of one cross at once: every lineage of the parents gets at least one. Or they
  // leave these places. (One after the other, this would need many steps, most of them through trees that are much
  // less probable than both ends.) The parents are chosen at random, with the same probability in both directions: two polyploids, one
  // polyploid, or one polyploid and a place anywhere in the tree (a diploid, or a relative of some of them).
  // `far`: the lineages go to any place in the tree. Otherwise, mostly near.
  void one_origin(int c, const std::vector<char> &with) {
    static const char *const join = "to one cross", *const leave = "from one cross";
    std::vector<Unit> units;
    Rest r;
    if (!take_units(c, with, units, r) || r.e.size() < 3) return;
    const int n = (int)units.size();
    std::vector<std::vector<int>> tips(sp.size());
    double sum = 0;
    for (size_t i = 0; i < r.o.size(); i++) if (r.X.v[r.o[i]].tip >= 0) { const int s = owner[r.X.v[r.o[i]].tip]; if (!with[s] && possible_parent(s, c)) tips[s].push_back(r.o[i]); }
    for (size_t i = 0; i < r.e.size(); i++) sum += r.X.v[r.e[i]].length;
    std::vector<std::pair<int, int>> pairs;                        // (-1: any place)
    for (int a = 0; a < (int)sp.size(); a++) if (!tips[a].empty()) {
      if (one_cross(sp[a].ploidy, 2, sp[c].ploidy) && (int)tips[a].size() + 1 <= n) pairs.push_back(std::make_pair(a, -1));
      for (int b = a; b < (int)sp.size(); b++) if (!tips[b].empty() && one_cross(sp[a].ploidy, sp[b].ploidy, sp[c].ploidy) && (int)(tips[a].size() + (a == b ? 0 : tips[b].size())) <= n) pairs.push_back(std::make_pair(a, b));
    }
    if (pairs.empty()) return;
    const std::pair<int, int> both = pairs[pick((int)pairs.size())];
    const bool far = pick(2) == 1, open = both.second < 0;
    std::vector<int> to = tips[both.first];
    if (!open && both.second != both.first) to.insert(to.end(), tips[both.second].begin(), tips[both.second].end());
    // Is every lineage at one of these places (`open`: or at one other), and none of them free? -2: no, otherwise the other place, or -1
    const auto there = [&]() {
      std::vector<int> used(to.size(), 0);
      int other = -1;
      for (int k = 0; k < n; k++) {
        const size_t j = std::find(to.begin(), to.end(), units[k].at) - to.begin();
        if (j < to.size()) { used[j]++; continue; }
        if (!open || (other >= 0 && other != units[k].at)) return -2;
        other = units[k].at;
      }
      return (open && other < 0) || std::count(used.begin(), used.end(), 0) ? -2 : other;
    };
    // the other place: often one where some lineages already are
    const auto others = [&]() {
      std::vector<double> w(r.e.size(), 0.0);
      double all = 0;
      for (size_t i = 0; i < r.e.size(); i++) if (std::find(to.begin(), to.end(), r.e[i]) == to.end()) {
        w[i] = r.X.v[r.e[i]].length / sum;
        for (int k = 0; k < n; k++) if (units[k].at == r.e[i]) w[i] += 1.0 / n;
        all += w[i];
      }
      for (size_t i = 0; i < w.size(); i++) w[i] /= all;
      return w;
    };
    // Which lineage goes to which place? One after the other, near places more often. Returns the logarithm of the
    // probability; `now`: draw it, or the probability of this one
    const auto divide = [&](const std::vector<int> &places, std::vector<int> &now, bool draw) {
      std::vector<char> used(places.size(), 0);
      int free = (int)places.size();
      double x = 0;
      if (draw) now.assign(n, 0);
      for (int k = 0; k < n; k++) {
        const bool must = n - k == free;
        std::vector<double> w(places.size(), 0.0);
        double all = 0;
        for (size_t j = 0; j < places.size(); j++) if (!must || !used[j]) { w[j] = far ? 1 : std::pow(3.0, -steps(r, units[k].at, places[j])); all += w[j]; }
        for (size_t j = 0; j < w.size(); j++) w[j] /= all;
        if (draw) now[k] = (int)choose_by(w);
        x += std::log(w[now[k]]);
        if (!used[now[k]]) { used[now[k]] = 1; free--; }
      }
      return x;
    };
    const auto away = [&](int j) {
      if (!far) return departures(r, j);
      std::vector<double> w;
      for (size_t i = 0; i < r.e.size(); i++) w.push_back(r.X.v[r.e[i]].length / sum);
      return w;
    };
    int other = there();
    const bool before = other != -2;
    const char *const what = before ? leave : join;
    moves[what].first++;
    double q = 0;
    std::vector<int> now;
    if (!before) {
      if (open) { const std::vector<double> w = others(); const size_t i = choose_by(w); other = r.e[i]; q -= std::log(w[i]); to.push_back(other); }
      q -= divide(to, now, true);
      for (int k = 0; k < n; k++) {
        Unit &u = units[k];
        const int j = to[now[k]];
        q += std::log(away(j)[where(r.e, u.at)]) + std::log(r.X.v[j].length / r.X.v[u.at].length);
        if (far || u.at != j) u.share = u01();
        u.at = j;
      }
    } else {
      std::vector<int> places = to;
      if (open) places.push_back(other);
      for (int k = 0; k < n; k++) {
        Unit &u = units[k];
        now.push_back((int)(std::find(places.begin(), places.end(), u.at) - places.begin()));
        const std::vector<double> w = away(u.at);
        const size_t i = choose_by(w);
        q += std::log(r.X.v[r.e[i]].length / r.X.v[u.at].length) - std::log(w[i]);
        if (far || u.at != r.e[i]) u.share = u01();
        u.at = r.e[i];
      }
      if (there() != -2) return;                                   // (still one cross)
      if (open) q += std::log(others()[where(r.e, other)]);
      q += divide(places, now, false);
    }
    Tree N = put_units(r, units);
    moves[what].first--;                                           // (accept_free() counts, too)
    accept_free(N, q, what, true);
  }
  void change_parent(int c, int n) {
    std::vector<int> others;
    for (size_t s = 0; s < sp.size(); s++) if (sp[s].kind == POLYPLOID && (int)s != c) others.push_back((int)s);
    if (others.empty() || sp[c].kind != POLYPLOID) return;
    for (int i = 0; i < n; i++) {
      if (i % 16 == 0) check_interrupt();
      std::vector<char> with(sp.size(), 0);
      const int kind = pick(3);                                    // alone, with possible descendants, or with all that are not lower
      with[c] = 1;
      for (size_t k = 0; k < others.size(); k++) if (kind && (may_descend(sp[c].ploidy, sp[others[k]].ploidy) || (kind == 2 && sp[others[k]].ploidy >= sp[c].ploidy))) with[others[k]] = 1;
      if (relations.has_single(c) && u01() < 0.3) { one_origin(c, with); continue; }
      if (u01() < 0.5) { follow(c, with); continue; }
      std::vector<int> t;
      for (size_t k = 0; k < others.size(); k++) if (!with[others[k]] && may_descend(sp[others[k]].ploidy, sp[c].ploidy)) t.push_back(others[k]);
      if (!t.empty()) adopt(c, with, any(t));
    }
  }
  void ready() {                                                    // after a change of the assignment
    for (int k = 0; k <= last; k++) {
      if (!prior_only) for (size_t l = 0; l < loci.size(); l++) loci[l].all[k] = data(k, loci[l], loci[l].now, -1);
      each[k] = free_value(k, T);
    }
  }
  void free(int n) {
    count(-1, TRIED)++;
    if (!possible([&] { if (each[last].empty() || ISNAN(total())) ready(); })) { count(-1, WAITED)++; each[last].assign(loci.size(), NA_REAL); return; }
    for (int i = 0; i < n; i++) {
      if (i % 16 == 0) check_interrupt();
      const double u = u01();
      if (u < 0.55) length(); else if (u < 0.75) exchange(); else prune(!prior_only && u < 0.95);
    }
    if (!prior_only) for (size_t l = 0; l < loci.size(); l++) if (loci[l].trees.size() > 1) for (int i = 0; i < 3; i++) other_gene_tree((int)l);
    swap_sources();
  }
  void cycle(int focal_moves, int free_moves) {
    std::vector<int> o;
    for (size_t s = 0; s < sp.size(); s++) if (sp[s].kind != PLAIN) o.push_back((int)s);
    for (size_t i = o.size(); i > 1; i--) std::swap(o[i - 1], o[pick((int)i)]);
    Lb = prior(T);
    each[COARSE].clear(); each[FINE].clear();                       // (the state may come from another chain)
    if (!focal_moves) {                                             // (without any change of the assignment)
      free(free_moves);
      for (size_t i = 0; i < o.size() && !ISNAN(total()); i++) change_parent(o[i], new_parents);
      return;
    }
    if (!possible([&] { ready(); })) each[last].assign(loci.size(), NA_REAL);
    for (size_t i = 0; i < o.size(); i++) {
      const bool hybrid_ = sp[o[i]].kind == HYBRID, slow = !hybrid_ || visits >= 1 || u01() < visits;
      focus(o[i], focal_moves);
      if (slow) couples(o[i], pairs, 6);
      if (slow && hybrid_) blend(o[i], blends);
      revise(o[i], times);
      if (slow) deal(new_deals);
      free(free_moves);
      if (!ISNAN(total())) change_parent(o[i], new_parents);
    }
    if (!ISNAN(total())) for (int i = 0; i < joint_moves; i++) { check_interrupt(); together(); }
    if (!ISNAN(total())) for (int i = 0; i < group_moves; i++) { check_interrupt(); complete(); }
    if (!ISNAN(total())) for (int i = 0; i < role_moves; i++) { check_interrupt(); exchange_roles(); }
  }
  // The log-likelihoods of the loci that this chain would calculate for the state of another one
  std::vector<double> of_state(const Chain &o) const {
    std::vector<double> x(loci.size(), 0.0);
    if (prior_only) return x;
    const Flat t = flat(o.T);
    for (size_t l = 0; l < loci.size(); l++) {
      const RawTree r = o.raw(o.loci[l], o.loci[l].now, -1, std::vector<int>());
      x[l] = make_data(std::vector<RawTree>(1, r), (int)owner.size(), set[last], &(*loci[l].store[last])[o.loci[l].now])->compile(t, std::vector<int>())->eval(t.length, 0, 0);
    }
    return x;
  }
  void trade(Chain &o) {                                            // the states
    std::swap(T, o.T); std::swap(genomes, o.genomes); std::swap(share, o.share);
    for (size_t l = 0; l < loci.size(); l++) { std::swap(loci[l].now, o.loci[l].now); std::swap(loci[l].z, o.loci[l].z); }
  }
  // ---- the first tree ----
  // With many polyploids, a chain that starts with a bad tree needs very long: such trees have by far
  // the most states. Therefore the tree grows in steps: the diploids alone, then the polyploids,
  // the lowest ploidies first, so that others can be placed next to their lineages. This is only
  // the start, and all of it can change later.
  void forget() {
    for (size_t l = 0; l < loci.size(); l++) for (int k = 0; k < 2; k++) {
      loci[l].all[k].reset();
      loci[l].store[k] = std::make_shared<std::vector<StorePtr>>(loci[l].trees.size());
      each[k].clear();
    }
  }
  bool can_grow() const {                                           // enough alleles of diploids at every locus?
    if (prior_only || loci.empty()) return false;
    for (size_t l = 0; l < loci.size(); l++) {
      int n = 0;
      for (size_t a = 0; a < loci[l].sp.size(); a++) n += sp[loci[l].sp[a]].kind != POLYPLOID;
      if (n < 3) return false;
    }
    return true;
  }
  // The logarithm of the posterior probability, but for a constant and a part of Relations (see growing())
  double posterior() {
    if (each[last].empty() || ISNAN(total())) return R_NegInf;
    double x = total() + (absent.empty() ? 0 : Lb);
    for (size_t l = 0; l < loci.size(); l++) x += assignment(loci[l], loci[l].z);
    for (size_t v = 0; v < T.v.size(); v++) if ((int)v != T.root) x -= T.v[v].length;
    for (size_t s = 0; s < sp.size(); s++) if (sp[s].kind == POLYPLOID && (absent.empty() || !absent[s])) {
      const int K = (int)std::count_if(genomes[s].begin(), genomes[s].end(), [](int g) { return g > 0; });
      x -= lchoose_int(sp[s].genomes - 1, K - 1);
      for (int k = 0; k < K; k++) x -= std::log(2.0 * T.v.size() / 2);  // (about the number of places)
    }
    return x;
  }
  // Places a polyploid that is not in the tree, and lets the tree adapt
  // (`cross`: at first with the lineages of one simple cross, if the ploidies allow this)
  void add(int s, double cost, bool cross) {
    std::vector<double> weight;                                     // of the loci: every attempt is another one
    for (size_t l = 0; l < loci.size(); l++) weight.push_back(0.3 + 0.7 * exp_rand());
    absent[s] = 1;
    settle(s, weight, (std::log((double)places(T).size()) + 1) * cost, cross);
    absent[s] = 0;
    Lb = prior(T);
    for (int k = 0; k < 2; k++) each[k].clear();
    size_t n = 1;
    for (size_t l = 0; l < loci.size(); l++) n = std::max(n, (size_t)std::count(loci[l].sp.begin(), loci[l].sp.end(), s));
    // so often that nearly every allele can change its source twice or more
    const int rounds = 2 + (int)(2 * n / std::max(1, block));
    for (int j = 0; j < rounds; j++) { free(20); focus(s, 4); couples(s, 3, 6); if (j % 5 == 0) revise(s, 1); deal(new_deals); }
  }
  // The present level of posterior(), without the largest random fluctuations
  double height() {
    double x = 0;
    for (int i = 0; i < 5; i++) { free(20); x += posterior() / 5; }
    return x;
  }
  // A tree with the assignment of all alleles
  struct Sketch { Tree T; std::vector<std::vector<int>> genomes, z; double height; };
  Sketch sketch() const { Sketch x; x.T = T; x.genomes = genomes; x.z = assignments(); x.height = 0; return x; }
  void restore(const Sketch &x) {
    T = x.T; genomes = x.genomes;
    for (size_t l = 0; l < loci.size(); l++) loci[l].z = x.z[l];
    for (int k = 0; k < 2; k++) each[k].clear();
  }
  void grow(int moves_of_diploids, int attempts, int keep) {
    const int level = last;
    last = COARSE;
    absent.assign(sp.size(), 0);
    std::vector<std::pair<std::pair<int, int>, int>> order;         // ploidy; species, then accession
    std::vector<int> rank;
    for (size_t s = 0; s < sp.size(); s++) rank.push_back((int)s);
    for (size_t i = rank.size(); i > 1; i--) std::swap(rank[i - 1], rank[pick((int)i)]);
    for (size_t s = 0; s < sp.size(); s++) if (sp[s].kind == POLYPLOID) {
      order.push_back(std::make_pair(std::make_pair(sp[s].ploidy, rank[sp[s].taxon]), (int)s));
      absent[s] = 1;
      take(T, leaf(T, sp[s].slot));
    }
    renumber(T);
    std::sort(order.begin(), order.end());
    forget(); Lb = 0;
    free(moves_of_diploids);
    // A wrong place at the beginning can hardly be corrected later, when others depend on it. Often
    // it only shows when the next ones are added. So the `keep` best trees grow side by side.
    std::vector<Sketch> best(1, sketch());
    for (size_t i = 0; i < order.size(); i++) {
      const int s = order[i].second;
      absent[s] = 0;
      forget();                                                     // (the leaves of the gene trees have changed)
      std::vector<Sketch> next;
      const int n = std::max(attempts, (keep + (int)best.size() - 1) / (int)best.size());
      for (size_t b = 0; b < best.size(); b++) for (int k = 0; k < n; k++) {
        check_interrupt();
        restore(best[b]);
        // (when all others have adapted to other places of its lineages, a chain hardly ever finds a cross)
        bool both = false;                                          // (is there a possible parent yet?)
        if (relations.has_single(s)) for (size_t a = 0; a < sp.size() && !both; a++) both = !absent[a] && possible_parent((int)a, s);
        add(s, k > both ? std::exp(0.5 * norm_rand()) : 1, both && k % 2 == 0);
        const double x = height();
        next.push_back(sketch());
        next.back().height = x;
      }
      std::stable_sort(next.begin(), next.end(), [](const Sketch &x, const Sketch &y) { return x.height > y.height; });
      if (next.size() > (size_t)keep) next.resize(keep);
      best.swap(next);
    }
    restore(best[0]);
    absent.clear();
    forget();
    last = level;
    Lb = prior(T);
  }
  // Can polyploid a be a parent of polyploid s? (not another accession of the same species)
  bool possible_parent(int a, int s) const { return sp[a].kind == POLYPLOID && sp[a].taxon != sp[s].taxon && may_descend(sp[a].ploidy, sp[s].ploidy); }
  // The genomes of polyploid s at every place (e: nodes of the tree) for the simple cross with the best `value`. Empty: no cross is possible
  template <class F> std::vector<int> best_cross(int s, const std::vector<int> &e, F value) const {
    std::vector<std::vector<int>> at(sp.size());
    for (size_t k = 0; k < e.size(); k++) if (T.v[e[k]].left < 0) at[owner[T.v[e[k]].tip]].push_back((int)k);
    std::vector<int> best_to, best_n, n;
    double most = R_NegInf;
    const auto look = [&](const std::vector<int> &to) {
      if (to.size() > genomes[s].size() || (int)to.size() > sp[s].genomes) return;
      check_interrupt();
      const double d = value(to, n);
      if (d > most) { most = d; best_to = to; best_n = n; }
    };
    for (size_t a = 0; a < sp.size(); a++) if (!absent[a] && possible_parent((int)a, s)) {
      if (one_cross(sp[a].ploidy, 2, sp[s].ploidy)) for (size_t k = 0; k < e.size(); k++) if (std::find(at[a].begin(), at[a].end(), (int)k) == at[a].end()) {
        std::vector<int> to = at[a];
        to.push_back((int)k);
        look(to);
      }
      for (size_t b = a; b < sp.size(); b++) if (!absent[b] && possible_parent((int)b, s) && one_cross(sp[a].ploidy, sp[b].ploidy, sp[s].ploidy)) {
        std::vector<int> to = at[a];
        if (b != a) to.insert(to.end(), at[b].begin(), at[b].end());
        look(to);
      }
    }
    std::vector<int> out(best_to.empty() ? 0 : e.size(), 0);
    for (size_t j = 0; j < best_to.size(); j++) out[best_to[j]] = best_n[j];
    return out;
  }
  // Finds the sources of a polyploid. For every allele alone, all places in the tree are compared at once
  // (as if the allele came from any of them with the same probability). Then the genomes of the
  // polyploid are divided between the places so that all alleles are as probable as
  // possible. Every place with a genome costs `cost`: one more needs a reason.
  // `cross`: only the places that are given by one simple cross (see one_cross()), the best of all.
  void settle(int s, const std::vector<double> &weight, double cost, bool cross) {
    const std::vector<int> e = places(T);
    const int K = (int)e.size(), G = sp[s].genomes;
    Tree X = T;
    for (int k = 0; k < K; k++) insert_leaf(X, e[k], -2 - k, 0.5);
    X.genomes.assign(K, 1); X.distinct = true;
    const Flat x = flat(X);
    const std::vector<double> &t = x.length;
    struct Row { int locus, allele; std::vector<double> p; };
    std::vector<Row> rows;
    for (size_t l = 0; l < loci.size(); l++) {
      const Locus &L = loci[l];
      const RawTree &tree = L.trees[L.now];
      for (size_t i = 0; i < tree.group.size(); i++) if (L.sp[tree.group[i]] == s) {
        check_interrupt();
        RawTree r = tree;
        std::vector<char> drop;
        std::vector<int> kept;
        for (size_t j = 0; j < r.group.size(); j++) {
          const int a = tree.group[j];
          drop.push_back(j != i && absent[L.sp[a]]);
          r.group[j] = j == i ? -1 : sp[L.sp[a]].slot + L.z[a];
        }
        const std::unique_ptr<Data> D = make_data(std::vector<RawTree>(1, without(r, drop, kept)), (int)owner.size(), set[COARSE]);
        D->share.assign(K, 1.0 / K);
        std::vector<std::vector<double>> p;
        std::vector<double> w;
        D->compile(x, std::vector<int>(K, 1))->assign(t, p, w);
        for (int k = 0; k < K; k++) p[0][k] = std::isfinite(p[0][k]) ? p[0][k] + 1e-4 : 1.0 / K;
        rows.push_back(Row{(int)l, tree.group[i], p[0]});
      }
    }
    // The alleles of one source at one locus have mostly the same history, so together they count
    // as one observation.
    std::vector<double> w(rows.size()), size(loci.size(), 0.0);
    for (size_t i = 0; i < rows.size(); i++) size[rows[i].locus]++;
    for (size_t i = 0; i < rows.size(); i++) w[i] = weight[rows[i].locus] / std::max(1.0, size[rows[i].locus] / G);
    // n[k]: genomes from place k; y: probabilities of the alleles, times G
    std::vector<int> n_(K, 0);
    std::vector<double> y(rows.size(), 0.0);
    const auto change = [&](int from, int to, int m) {              // of the logarithm of the probability
      double d = 0;
      for (size_t i = 0; i < rows.size(); i++) {
        const std::vector<double> &p = rows[i].p;
        d += w[i] * std::log(std::max(1e-12, y[i] + m * (p[to] - (from < 0 ? 0 : p[from]))) / (y[i] > 0 ? y[i] : 1));
      }
      return d - cost * ((n_[to] == 0) - (from >= 0 && n_[from] == m));
    };
    const auto take_ = [&](int from, int to, int m) {
      for (size_t i = 0; i < rows.size(); i++) y[i] = std::max(1e-12, y[i] + m * (rows[i].p[to] - (from < 0 ? 0 : rows[i].p[from])));
      n_[to] += m;
      if (from >= 0) n_[from] -= m;
    };
    const std::vector<int> one = cross ? best_cross(s, e, [&](const std::vector<int> &to, std::vector<int> &n) {
      // one genome for every place, the others where they fit best
      std::vector<double> z(rows.size(), 0.0);
      for (size_t j = 0; j < to.size(); j++) for (size_t i = 0; i < rows.size(); i++) z[i] += rows[i].p[to[j]];
      n.assign(to.size(), 1);
      for (int left = G - (int)to.size(); left > 0; left--) {
        size_t best = 0;
        double most = R_NegInf;
        for (size_t j = 0; j < to.size(); j++) {
          double d = 0;
          for (size_t i = 0; i < rows.size(); i++) d += w[i] * std::log((z[i] + rows[i].p[to[j]]) / z[i]);
          if (d > most) { most = d; best = j; }
        }
        for (size_t i = 0; i < rows.size(); i++) z[i] += rows[i].p[to[best]];
        n[best]++;
      }
      double d = 0;
      for (size_t i = 0; i < rows.size(); i++) d += w[i] * std::log(z[i]);
      return d;
    }) : std::vector<int>();
    for (size_t k = 0; k < one.size(); k++) n_[k] = one[k];
    for (int i = 0; i < G && one.empty(); i++) {                    // one genome after the other
      int best = 0;
      double most = R_NegInf;
      for (int k = 0; k < K; k++) { const double d = change(-1, k, 1); if (d > most) { most = d; best = k; } }
      take_(-1, best, 1);
    }
    for (int round = 0; round < 200 && one.empty(); round++) {      // one genome, or all of a place, to another place
      check_interrupt();
      double most = 1e-6;
      int from = -1, to = -1, m = 0;
      for (int a = 0; a < K; a++) if (n_[a]) for (int k = 0; k < K; k++) if (k != a) for (int all = 0; all < (n_[a] > 1 ? 2 : 1); all++) {
        const double d = change(a, k, all ? n_[a] : 1);
        if (d > most) { most = d; from = a; to = k; m = all ? n_[a] : 1; }
      }
      if (from < 0) break;
      take_(from, to, m);
    }
    std::vector<int> chosen, g;
    for (int k = 0; k < K; k++) if (n_[k]) { chosen.push_back(k); g.push_back(n_[k]); }
    const int n = (int)chosen.size();
    std::fill(genomes[s].begin(), genomes[s].end(), 0);
    for (int j = 0; j < n; j++) { genomes[s][j] = g[j]; insert_leaf(T, e[chosen[j]], sp[s].slot + j, 0.5); }
    renumber(T);
    // the clearest alleles first, each to the best source that has room
    std::vector<std::pair<double, int>> order;
    for (size_t i = 0; i < rows.size(); i++) {
      double most = 0, all = 0;
      for (int j = 0; j < n; j++) { const double y = rows[i].p[chosen[j]]; most = std::max(most, y); all += y; }
      order.push_back(std::make_pair(-most / all, (int)i));
    }
    std::sort(order.begin(), order.end());
    std::map<std::pair<int, int>, std::vector<int>> used;           // locus and accession: places in every source
    for (size_t i = 0; i < order.size(); i++) {
      const Row &r = rows[order[i].second];
      std::vector<int> &u = used[std::make_pair(r.locus, loci[r.locus].acc[r.allele])];
      u.resize(n, 0);
      int k = -1;
      for (int j = 0; j < n; j++) if (u[j] < g[j] * sp[s].per && (k < 0 || r.p[chosen[j]] > r.p[chosen[k]])) k = j;
      if (k < 0) throw std::runtime_error("more alleles of the polyploid than genomes");
      u[k]++;
      loci[r.locus].z[r.allele] = k;
    }
  }
  // Another start: the sources of the polyploids at random places
  void shake() {
    for (size_t s = 0; s < sp.size(); s++) if (sp[s].kind == POLYPLOID) {
      const int l = leaf(T, sp[s].slot);
      take(T, l);
      const std::vector<int> e = places(T);
      put(T, e[pick((int)e.size())], sp[s].slot, 0.5);
      renumber(T);
    }
  }
};

// Several chains that exchange their states (Metropolis-coupled MCMC). Only the first one is
// used for the result. The second one has the same target, but with the coarse calculation. In the
// others, all branches are shorter, so that many more trees have a reasonable probability.
// They explore, and the exchange has the ratio that keeps the target of every
// chain, whatever it is. The steps between the lengths are adjusted in the first
// quarter of the first run.
class Ladder {
 public:
  std::vector<std::unique_ptr<Chain>> rung;
  std::vector<double> step;                            // logarithm of the ratio of the lengths, for the third chain, ...
  std::vector<double> tried, taken;                    // exchanges with the next one
  double quick_eps;                                    // if above 0: the helpers examine a change first with these settings
  size_t quick_states;
  Ladder() : quick_eps(0), quick_states(0) {}
  void prepare() {
    const size_t n = rung.size();
    for (size_t i = 1; i < n; i++) {
      Chain &a = *rung[0], &b = *rung[i];
      b.last = quick_eps > 0 ? Chain::FINE : Chain::COARSE;
      if (quick_eps > 0) {                                          // (their second calculation is the first one of the first chain)
        b.set[Chain::FINE] = a.set[Chain::COARSE];
        b.set[Chain::COARSE].eps = quick_eps; b.set[Chain::COARSE].cap = quick_states;
      }
      for (size_t l = 0; l < a.loci.size(); l++) {
        b.loci[l].store[b.last] = a.loci[l].store[Chain::COARSE];
        if (quick_eps > 0) b.loci[l].store[Chain::COARSE] = rung[1]->loci[l].store[Chain::COARSE];
        else b.loci[l].store[Chain::FINE] = a.loci[l].store[Chain::FINE];
      }
    }
    if (step.empty()) step.assign(n > 2 ? n - 2 : 0, 0.25);
    tried.assign(n, 0.0); taken.assign(n, 0.0);
  }
  void lengths(double all) {
    double x = all;
    for (size_t i = 0; i < rung.size(); i++) { if (i > 1) x *= std::exp(-step[i - 2]); rung[i]->scale = x; }
  }
  // `learn`: how much the steps change (0: not at all)
  void exchange(double learn) {
    for (size_t i = rung.size() - 1; i >= 1; i--) {
      Chain &a = *rung[i - 1], &b = *rung[i];
      if (a.each[a.last].empty() || b.each[b.last].empty()) continue;
      const double now = a.total() + b.total();
      if (!std::isfinite(now)) continue;
      const std::vector<double> x = a.of_state(b), y = b.of_state(a);
      const double d = Chain::sum(x) + Chain::sum(y) - now, p = std::isfinite(d) ? std::min(1.0, std::exp(d)) : 0;
      tried[i - 1]++; taken[i - 1] += p;
      if (unif_rand() < p) { a.trade(b); a.each[a.last] = x; b.each[b.last] = y; std::swap(a.Lb, b.Lb); }
      if (learn > 0 && i > 1) step[i - 2] = std::min(2.0, std::max(0.01, step[i - 2] * std::exp(learn * (p - 0.3))));
    }
  }
};

// ---- a sample as a table ----
struct Lines {
  std::vector<int> sample, species, source;
  std::vector<double> amount, own, other;              // genomes or share; length of the branches to the closest species
  std::vector<std::string> diploids, any;              // the closest leaves (slots) of different kinds
  std::vector<std::string> direct;                     // polyploids (taxa) that it comes from
  std::vector<int> whole, size;                        // [sample][relation]
  std::vector<double> part;                            // the same
};
std::string join(const std::vector<int> &x) { std::string s; for (size_t i = 0; i < x.size(); i++) s += (i ? "+" : "") + std::to_string(x[i]); return s; }

void describe(const Chain &C, int number, Lines &out) {
  const Tree &T = C.T;
  std::vector<int> o;
  postorder(T, T.root, o);
  std::vector<std::vector<int>> below(T.v.size());     // slots
  for (size_t i = 0; i < o.size(); i++) {
    const Node &x = T.v[o[i]];
    if (x.left < 0) below[o[i]].push_back(x.tip);
    else { below[o[i]] = below[x.left]; below[o[i]].insert(below[o[i]].end(), below[x.right].begin(), below[x.right].end()); }
  }
  std::vector<int> whole, size;
  std::vector<double> part;
  C.relations.answer(T, whole, size, &part);
  out.part.insert(out.part.end(), part.begin(), part.end());
  out.whole.insert(out.whole.end(), whole.begin(), whole.end()); out.size.insert(out.size.end(), size.begin(), size.end());
  const std::vector<std::vector<int>> direct = C.relations.direct(T, whole);
  for (size_t v = 0; v < T.v.size(); v++) {
    const int slot = T.v[v].tip;
    if (slot < 0) continue;
    const int s = C.owner[slot], k = slot - C.sp[s].slot;
    if (C.sp[s].kind == PLAIN) continue;
    out.sample.push_back(number); out.species.push_back(s); out.source.push_back(k);
    out.amount.push_back(C.sp[s].kind == POLYPLOID ? C.genomes[s][k] : C.share[s][k]);
    out.direct.push_back(join(direct[v]));
    for (int what = 0; what < 2; what++) {              // diploids; all other species
      std::vector<int> c;
      int p = (int)v;
      while (c.empty() && T.v[p].parent >= 0) {
        p = T.v[p].parent;
        for (size_t i = 0; i < below[p].size(); i++) {
          const int t = C.owner[below[p][i]];
          if (t == s) continue;
          if (C.sp[t].kind != POLYPLOID || (what == 1 && C.sp[t].taxon != C.sp[s].taxon)) c.push_back(below[p][i]);
        }
      }
      std::sort(c.begin(), c.end());
      if (what == 0) {
        std::vector<int> d;
        for (size_t i = 0; i < c.size(); i++) d.push_back(C.owner[c[i]]);
        d.erase(std::unique(d.begin(), d.end()), d.end());
        out.diploids.push_back(join(d));
        double up = 0, down = NA_REAL;
        for (int q = (int)v; q != p; q = T.v[q].parent) up += T.v[q].length;
        if (d.size() == 1) for (size_t w = 0; w < T.v.size(); w++) if (T.v[w].tip >= 0 && C.owner[T.v[w].tip] == d[0]) {
          double x = 0;
          int q = (int)w;
          while (q != p && q != T.root) { x += T.v[q].length; q = T.v[q].parent; }
          if (q == p && !(x > down)) down = x;           // (also if down is still NA)
        }
        out.own.push_back(up); out.other.push_back(down);
      } else out.any.push_back(join(c));
    }
  }
}
void newick(const Tree &T, int v, std::string &s) {
  const Node &x = T.v[v];
  if (x.left >= 0) { s += "("; newick(T, x.left, s); s += ","; newick(T, x.right, s); s += ")"; } else s += std::to_string(x.tip);
  if (v != T.root) { char b[32]; std::snprintf(b, sizeof(b), ":%.4g", x.length); s += b; }
}
// The tree of the diploids that are no hybrids, without lengths
std::string backbone(const Chain &C) {
  Tree N = C.T;
  N.genomes.clear();
  for (int v = 0; v < (int)N.v.size(); v++) if (N.v[v].tip >= 0 && N.v[v].parent != -2) {
    const int s = C.owner[N.v[v].tip];
    if (C.sp[s].kind == POLYPLOID || (C.sp[s].kind == HYBRID && C.genomes[s][0] && C.genomes[s][1])) remove_leaf(N, v);
    else N.v[v].tip = C.sp[s].slot;                    // (a hybrid may have either number)
  }
  return Flat(N).name();
}

SEXP text(const std::vector<std::string> &x) { SEXP s = Rf_allocVector(STRSXP, x.size()); PROTECT(s); for (size_t i = 0; i < x.size(); i++) SET_STRING_ELT(s, i, Rf_mkChar(x[i].c_str())); UNPROTECT(1); return s; }
SEXP numbers(const std::vector<double> &x) { SEXP s = Rf_allocVector(REALSXP, x.size()); std::copy(x.begin(), x.end(), REAL(s)); return s; }
SEXP integers(const std::vector<int> &x) { SEXP s = Rf_allocVector(INTSXP, x.size()); std::copy(x.begin(), x.end(), INTEGER(s)); return s; }

// The state of a chain, so that it can continue later: list(left, right, slot, length of the
// nodes, sources: genomes and shares of all slots, gene trees in use, sources of all alleles)
SEXP state_of(const Chain &C) {
  Tree X = C.T;
  renumber(X);
  std::vector<int> left, right, tip, genomes, now, z;
  std::vector<double> length, share;
  for (size_t v = 0; v < X.v.size(); v++) { left.push_back(X.v[v].left); right.push_back(X.v[v].right); tip.push_back(X.v[v].tip); length.push_back(X.v[v].length); }
  for (size_t s = 0; s < C.sp.size(); s++) for (int k = 0; k < C.sp[s].slots; k++) {
    genomes.push_back(C.sp[s].kind == PLAIN ? 1 : C.genomes[s][k]);
    share.push_back(C.sp[s].kind == HYBRID ? C.share[s][k] : 0);
  }
  for (size_t l = 0; l < C.loci.size(); l++) { now.push_back(C.loci[l].now); z.insert(z.end(), C.loci[l].z.begin(), C.loci[l].z.end()); }
  SEXP a = PROTECT(Rf_allocVector(VECSXP, 8));
  SET_VECTOR_ELT(a, 0, integers(left)); SET_VECTOR_ELT(a, 1, integers(right)); SET_VECTOR_ELT(a, 2, integers(tip)); SET_VECTOR_ELT(a, 3, numbers(length));
  SET_VECTOR_ELT(a, 4, integers(genomes)); SET_VECTOR_ELT(a, 5, numbers(share)); SET_VECTOR_ELT(a, 6, integers(now)); SET_VECTOR_ELT(a, 7, integers(z));
  UNPROTECT(1);
  return a;
}
void set_state(Chain &C, SEXP a) {
  const auto wrong = [] { throw std::runtime_error("the state of a chain does not fit the data"); };
  if (Rf_length(a) != 8) wrong();
  const int V = Rf_length(VECTOR_ELT(a, 0)), G = Rf_length(VECTOR_ELT(a, 4));
  if (V < 3 || Rf_length(VECTOR_ELT(a, 1)) != V || Rf_length(VECTOR_ELT(a, 2)) != V || Rf_length(VECTOR_ELT(a, 3)) != V) wrong();
  if (G != (int)C.owner.size() || Rf_length(VECTOR_ELT(a, 5)) != G || Rf_length(VECTOR_ELT(a, 6)) != (int)C.loci.size()) wrong();
  std::vector<int> seen(G, 0), above(V, -1);
  const int *genomes = INTEGER(VECTOR_ELT(a, 4));
  Tree T;
  T.v.resize(V);
  for (int v = 0; v < V; v++) {
    Node &x = T.v[v];
    x.left = INTEGER(VECTOR_ELT(a, 0))[v]; x.right = INTEGER(VECTOR_ELT(a, 1))[v]; x.tip = INTEGER(VECTOR_ELT(a, 2))[v]; x.length = REAL(VECTOR_ELT(a, 3))[v];
    x.parent = -1;
    if (!(x.length >= 0) || x.left >= v || x.right >= v || (x.left < 0) != (x.right < 0)) wrong();
    if (x.left < 0) { if (x.tip < 0 || x.tip >= G || seen[x.tip]++) wrong(); }
    else { if (x.left == x.right || above[x.left] >= 0 || above[x.right] >= 0) wrong(); above[x.left] = above[x.right] = v; }
  }
  for (int v = 0; v < V; v++) { T.v[v].parent = above[v]; if (above[v] < 0 && v != V - 1) wrong(); }
  T.root = V - 1;
  for (size_t s = 0; s < C.sp.size(); s++) {
    int sum = 0;
    for (int k = 0; k < C.sp[s].slots; k++) {
      const int slot = C.sp[s].slot + k, g = genomes[slot];
      if (g < 0 || (g > 0) != (seen[slot] > 0)) wrong();
      sum += g;
      if (C.sp[s].kind != PLAIN) C.genomes[s][k] = g;
      if (C.sp[s].kind == HYBRID) C.share[s][k] = REAL(VECTOR_ELT(a, 5))[slot];
    }
    if (C.sp[s].kind == POLYPLOID ? sum != C.sp[s].genomes : sum < 1 || sum > C.sp[s].slots) wrong();
  }
  const Node &r = T.v[V - 1];
  if (T.v[r.left].tip != C.outgroup && T.v[r.right].tip != C.outgroup) wrong();
  C.T = T;
  size_t i = 0;
  for (size_t l = 0; l < C.loci.size(); l++) {
    Locus &L = C.loci[l];
    L.now = INTEGER(VECTOR_ELT(a, 6))[l];
    if (L.now < 0 || L.now >= (int)L.trees.size() || i + L.z.size() > (size_t)Rf_length(VECTOR_ELT(a, 7))) wrong();
    for (size_t k = 0; k < L.z.size(); k++) {
      const int s = L.sp[k], z = INTEGER(VECTOR_ELT(a, 7))[i++];
      if (z < 0 || z >= C.sp[s].slots || !seen[C.sp[s].slot + z]) wrong();
      L.z[k] = z;
    }
  }
}

void read_chain(Chain &C, SEXP loci, SEXP species, SEXP start, SEXP control) {
  const double *c = REAL(control);
  C.outgroup = (int)c[0]; C.longest = c[3]; C.hybrid = c[4]; C.prior_only = c[5] != 0;
  if (Rf_length(control) < 12 || c[11] < 1) throw std::runtime_error("wrong control values");
  if (Rf_length(control) > 12 && (Rf_length(control) < 14 || !(c[12] >= 0) || !(c[13] > 0 && c[13] <= 1))) throw std::runtime_error("wrong control values");
  C.block = (int)c[11];
  const int S = Rf_length(VECTOR_ELT(species, 0)), nl = Rf_length(loci);
  for (int k = 0; k < 2; k++) {
    Settings &x = C.set[k];
    const bool given = Rf_length(control) > 17;
    if (Rf_length(control) > 18) C.joint_moves = (int)c[18];
    if (Rf_length(control) > 22) C.times = c[22];
    if (Rf_length(control) > 25) C.pairs = (int)c[25];
    if (Rf_length(control) > 26) C.new_deals = (int)c[26];
    if (Rf_length(control) > 27) C.most_two = std::max(2, (int)c[27]);
    if (Rf_length(control) > 28) C.blends = (int)c[28];
    if (Rf_length(control) > 29) C.new_parents = (int)c[29];
    if (Rf_length(control) > 30) C.visits = c[30];
    if (Rf_length(control) > 31) C.group_moves = (int)c[31];
    if (Rf_length(control) > 32) C.daring = c[32];
    if (Rf_length(control) > 33) C.role_moves = (int)c[33];
    if (Rf_length(control) > 34) C.local = std::max(2, (int)c[34]);
    x.eps = k == Chain::FINE ? c[1] : std::max(c[1], given ? c[16] : 0.5);
    x.cap = k == Chain::FINE ? (size_t)c[2] : std::min((size_t)c[2], given ? (size_t)c[17] : (size_t)50);
    x.max_states = 5000000;
    x.memory = (k == Chain::FINE ? 300e6 : 60e6) / std::max(1, nl);
  }
  for (int s = 0; s < S; s++) {
    Species x;
    x.kind = INTEGER(VECTOR_ELT(species, 0))[s]; x.genomes = INTEGER(VECTOR_ELT(species, 1))[s];
    x.ploidy = INTEGER(VECTOR_ELT(species, 2))[s]; x.per = INTEGER(VECTOR_ELT(species, 3))[s];
    x.taxon = Rf_length(species) > 4 ? INTEGER(VECTOR_ELT(species, 4))[s] : s;
    x.slot = (int)C.owner.size(); x.slots = x.kind == POLYPLOID ? x.genomes : x.kind == HYBRID ? 2 : 1;
    if (x.slots < 1) throw std::runtime_error("a species without genomes");
    C.owner.insert(C.owner.end(), x.slots, s);
    C.sp.push_back(x);
    C.genomes.push_back(std::vector<int>(x.kind == PLAIN ? 0 : x.slots, 0));
    C.share.push_back(std::vector<double>(x.kind == HYBRID ? 2 : 0, 0.0));
    if (x.kind != PLAIN) C.genomes[s][0] = x.kind == POLYPLOID ? x.genomes : 1;
    if (x.kind == HYBRID) C.share[s][0] = 1;
  }
  if (C.outgroup < 0 || C.outgroup >= S || C.sp[C.outgroup].kind != PLAIN) throw std::runtime_error("the outgroup must be a diploid species");
  C.outgroup = C.sp[C.outgroup].slot;
  if (Rf_length(species) > 5) {                                  // relations
    SEXP r = VECTOR_ELT(species, 5), of = VECTOR_ELT(r, 2);
    for (int i = 0; i < Rf_length(of); i++) {
      Relation x;
      x.kind = INTEGER(VECTOR_ELT(r, 0))[i]; x.child = INTEGER(VECTOR_ELT(r, 1))[i];
      SEXP y = VECTOR_ELT(of, i);
      x.of.assign(INTEGER(y), INTEGER(y) + Rf_length(y));
      bool good = x.child >= 0 && x.child < S && C.sp[x.child].kind == POLYPLOID && !x.of.empty();
      for (size_t k = 0; k < x.of.size(); k++) if (x.of[k] < 0 || x.of[k] >= S || x.of[k] == x.child || C.sp[x.of[k]].kind != POLYPLOID) good = false;
      if (!good) throw std::runtime_error("a wrong relation between polyploids");
      x.taxon = C.sp[x.of[0]].taxon;
      C.relations.list.push_back(x);
    }
  }
  if (Rf_length(species) > 6 && Rf_length(VECTOR_ELT(species, 6)) >= 2) {   // factors of the prior
    SEXP number = VECTOR_ELT(VECTOR_ELT(species, 6), 0), tab = VECTOR_ELT(VECTOR_ELT(species, 6), 1);
    if (Rf_length(number) != S || (size_t)Rf_length(tab) != C.relations.list.size()) throw std::runtime_error("wrong factors of the prior");
    for (int s = 0; s < S; s++) {
      SEXP x = VECTOR_ELT(number, s);
      if ((Rf_length(x) > 0) != (C.sp[s].kind == POLYPLOID)) throw std::runtime_error("wrong factors of the prior");
      C.relations.number.push_back(std::vector<double>(REAL(x), REAL(x) + Rf_length(x)));
    }
    if (Rf_length(VECTOR_ELT(species, 6)) == 4) {                          // the wanted probabilities: find the factors
      SEXP a = VECTOR_ELT(VECTOR_ELT(species, 6), 2), b = VECTOR_ELT(VECTOR_ELT(species, 6), 3);
      if (!C.prior_only || Rf_length(a) != S || Rf_length(b) != Rf_length(tab)) throw std::runtime_error("wrong factors of the prior");
      for (int s = 0; s < S; s++) {
        SEXP x = VECTOR_ELT(a, s);
        if (Rf_length(x) != (int)C.relations.number[s].size()) throw std::runtime_error("wrong factors of the prior");
        C.relations.aims.push_back(std::vector<double>(REAL(x), REAL(x) + Rf_length(x)));
      }
      C.relations.aim.assign(REAL(b), REAL(b) + Rf_length(b));
    }
    for (int i = 0; i < Rf_length(tab); i++) {
      const int n = Rf_length(VECTOR_ELT(tab, i)) / 2;                       // (0: no factors)
      const double *x = REAL(VECTOR_ELT(tab, i));
      C.relations.list[i].no.assign(x, x + n); C.relations.list[i].yes.assign(x + n, x + 2 * n);
    }
  }
  C.relations.prepare(C.owner, C.sp);
  C.limits.assign(4 * (S + 1), 0.0);
  for (int l = 0; l < nl; l++) {
    SEXP x = VECTOR_ELT(loci, l), tr = VECTOR_ELT(x, 2);
    Locus L;
    const int n = Rf_length(VECTOR_ELT(x, 0));
    L.sp.assign(INTEGER(VECTOR_ELT(x, 0)), INTEGER(VECTOR_ELT(x, 0)) + n);
    L.acc.assign(INTEGER(VECTOR_ELT(x, 1)), INTEGER(VECTOR_ELT(x, 1)) + n);
    for (int a = 0; a < n; a++) if (L.sp[a] < 0 || L.sp[a] >= S || L.acc[a] < 0) throw std::runtime_error("an allele without species");
    for (int t = 0; t < Rf_length(tr); t++) {
      SEXP p = VECTOR_ELT(VECTOR_ELT(tr, t), 0), g = VECTOR_ELT(VECTOR_ELT(tr, t), 1);
      RawTree r;
      r.parent.assign(INTEGER(p), INTEGER(p) + Rf_length(p));
      r.group.assign(INTEGER(g), INTEGER(g) + Rf_length(g));
      if ((int)r.group.size() != n || r.parent.size() <= r.group.size()) throw std::runtime_error("a gene tree does not fit its alleles");
      for (int i = 0; i < n; i++) if (r.group[i] < 0 || r.group[i] >= n) throw std::runtime_error("a gene tree does not fit its alleles");
      for (size_t v = 0; v < r.parent.size(); v++) if (r.parent[v] >= (int)r.parent.size() || (r.parent[v] >= 0 && r.parent[v] < n)) throw std::runtime_error("a gene tree has a wrong node");
      r.locus = 0; r.weight = 1; r.locus_weight = 1;
      L.trees.push_back(r);
      L.weight.push_back(REAL(VECTOR_ELT(x, 3))[t]);
    }
    if (L.trees.empty()) throw std::runtime_error("a locus without gene trees");
    L.of = -1;
    L.now = (int)(std::max_element(L.weight.begin(), L.weight.end()) - L.weight.begin());
    L.z.assign(n, 0);
    for (int k = 0; k < 2; k++) L.store[k] = std::make_shared<std::vector<StorePtr>>(L.trees.size());
    C.loci.push_back(std::move(L));
  }
  const int V = Rf_length(VECTOR_ELT(start, 0));
  std::vector<int> seen(S, 0);
  C.T.v.resize(V);
  for (int v = 0; v < V; v++) {
    Node &x = C.T.v[v];
    x.left = INTEGER(VECTOR_ELT(start, 0))[v]; x.right = INTEGER(VECTOR_ELT(start, 1))[v]; x.tip = INTEGER(VECTOR_ELT(start, 2))[v];
    x.length = std::min(std::max(REAL(VECTOR_ELT(start, 3))[v], 0.05), 5.0); x.parent = -1;
    if (x.left >= v || x.right >= v || (x.left < 0 && (x.tip < 0 || x.tip >= S || seen[x.tip]++))) throw std::runtime_error("the first species tree is not valid");
    if (x.left < 0) x.tip = C.sp[x.tip].slot; else x.tip = -1;
  }
  for (int v = 0; v < V; v++) if (C.T.v[v].left >= 0) { C.T.v[C.T.v[v].left].parent = v; C.T.v[C.T.v[v].right].parent = v; }
  C.T.root = V - 1;
  const Node &r = C.T.v[V - 1];
  if (V != 2 * S - 1 || (C.T.v[r.left].tip != C.outgroup && C.T.v[r.right].tip != C.outgroup)) throw std::runtime_error("the first species tree is not rooted at the outgroup");
}

}  // namespace

extern "C" {

// loci: list(species, accession of the alleles; gene trees as list(parent of
//   every node, allele of every leaf); weights of the gene trees)
// species: list(kind, genomes, ploidy, sequences per genome, taxon, relations, factors); the
//   last three can be missing. relations: list(kind, child, list of other polyploids); kind: see struct Relation.
//   factors of the prior, as logarithms: NULL or list(for every species the values for 1, 2, ...
//   different parents; for every relation numeric() or a matrix with a row for each
//   number of lineages of the other polyploid and the columns "no" and "yes"). With two more
//   elements, the probabilities that are wanted (for every species a vector; for every
//   relation a number, or -1), the chain improves these factors and returns them.
// start: list(left, right, tip, length) in postorder, one leaf per species
// control: outgroup, eps, max_states, longest, hybrid, prior_only, cycles, every,
//   focal moves, free moves, shake, block; can be missing: cycles of the warm-up, first
//   weight of the gene trees in the warm-up (above 0, at most 1), helping chains, part of the
//   moves for the first chain, eps and max_states of the coarse calculation, common moves per
//   cycle, moves of the diploids for a first tree that is built step by step (0: none), eps and
//   max_states of a third calculation for the helpers (0: none), chances of every allele
//   to change its source alone, attempts per polyploid and tree, the number of
//   trees that grow side by side, pairs of sources per cycle and polyploid with many alleles,
//   new deals of the alleles below two branches, at one locus, per cycle and polyploid, and the
//   most alleles that are summed at a locus for a pair of sources, and changes of the
//   second lineage of a possible hybrid with all its alleles, per cycle, and changes of the parent of
//   a polyploid with all its lineages, per cycle and polyploid
// Returns a list with a table of the sources of every sample, the trees, the
// log-likelihoods, and `limits` (see class Chain; four numbers per species).
SEXP C_coal_mcmc(SEXP loci, SEXP species, SEXP start, SEXP control) {
  static const char *const nm[] = {"sample", "species", "source", "amount", "own", "other", "diploids", "direct", "any",
                                   "tree", "backbone", "loglik", "move", "proposed", "accepted", "origin", "whole", "size", "factors", "limits",
                                   "state", "step", "scales", "exchanged", "part", "density"};
  char errmsg[256] = "";
  SEXP ans = PROTECT(Rf_allocVector(VECSXP, 26));
  GetRNGstate();
  try {
    const double *c = REAL(control);
    const int nc = Rf_length(control);
    // several chains: `start` may have more elements, the present lengths and the states of all
    const int more = nc > 14 ? (int)c[14] : 0;
    const bool go_on = Rf_length(start) > 4;
    Ladder H;
    for (int i = 0; i <= more; i++) {
      H.rung.push_back(std::unique_ptr<Chain>(new Chain()));
      read_chain(*H.rung[i], loci, species, start, control);
    }
    Chain &C = *H.rung[0];
    if (go_on) {
      SEXP x = VECTOR_ELT(start, 4), y = VECTOR_ELT(start, 5);
      if (Rf_length(y) != more + 1 || Rf_length(x) != std::max(0, more - 1)) throw std::runtime_error("the state of a chain does not fit the data");
      H.step.assign(REAL(x), REAL(x) + Rf_length(x));
      for (int i = 0; i <= more; i++) set_state(*H.rung[i], VECTOR_ELT(y, i));
    }
    if (nc > 21) { H.quick_eps = c[20]; H.quick_states = (size_t)c[21]; }
    const bool grown = !go_on && nc > 19 && c[19] > 0 && C.can_grow();
    if (grown) {
      C.grow((int)c[19], nc > 23 ? std::max(1, (int)c[23]) : 1, nc > 24 ? std::max(1, (int)c[24]) : 1);
      const SEXP now = PROTECT(state_of(C));
      for (int i = 1; i <= more; i++) set_state(*H.rung[i], now);
      UNPROTECT(1);
    } else if (c[10] != 0 && !go_on) for (int i = 0; i <= more; i++) H.rung[i]->shake();
    H.prepare();
    const int cycles = (int)c[6], every = std::max(1, (int)c[7]), focal = (int)c[8], loose = (int)c[9];
    const double part = nc > 15 ? c[15] : 1;                       // of the moves, for the first chain
    Lines out;
    std::vector<std::string> trees, back;
    std::vector<double> lik, density;
    std::vector<int> origin;                                      // source of every allele, except for plain diploids
    // Warm-up: with many loci, a chain can stay for a long time in a tree that is better than
    // all similar trees, but much worse than the best ones. In the first cycles, the gene trees
    // have a low weight, which then grows to 1. These cycles are never part of the result.
    const int warm = nc > 13 && !go_on && !grown ? std::min((int)c[12], cycles / 4) : 0;
    for (int i = 1; i <= cycles; i++) {
      const bool ready = i > warm;
      H.lengths(ready ? 1 : std::pow(c[13], 1 - (i - 1.0) / warm));
      C.last = ready || !more ? Chain::FINE : Chain::COARSE;
      for (int k = 0; k <= more; k++) {
        const double x = k || !more || !ready ? 1 : part;
        H.rung[k]->cycle((int)std::ceil(x * focal), (int)std::ceil(x * loose));
      }
      if (more) H.exchange(!go_on && 4 * i <= cycles ? std::min(0.5, 10.0 / i) : 0);
      if (!go_on && i == cycles / 4) C.limits.assign(C.limits.size(), 0.0);  // (the first trees are often bad)
      if (!C.relations.aims.empty()) C.relations.learn(C.T, i, cycles);
      if (i % every) continue;
      describe(C, i / every, out);
      std::string s;
      newick(C.T, C.T.root, s);
      trees.push_back(s + ";"); back.push_back(backbone(C)); lik.push_back(C.total()); density.push_back(C.density());
      for (size_t l = 0; l < C.loci.size(); l++) for (size_t a = 0; a < C.loci[l].sp.size(); a++) if (C.sp[C.loci[l].sp[a]].kind != PLAIN) origin.push_back(C.loci[l].z[a]);
    }
    std::vector<std::string> what;
    std::vector<double> tried, taken;
    for (std::map<std::string, std::pair<double, double>>::const_iterator m = C.moves.begin(); m != C.moves.end(); ++m) {
      what.push_back(m->first); tried.push_back(m->second.first); taken.push_back(m->second.second);
    }
    SET_VECTOR_ELT(ans, 0, integers(out.sample)); SET_VECTOR_ELT(ans, 1, integers(out.species)); SET_VECTOR_ELT(ans, 2, integers(out.source));
    SET_VECTOR_ELT(ans, 3, numbers(out.amount)); SET_VECTOR_ELT(ans, 4, numbers(out.own)); SET_VECTOR_ELT(ans, 5, numbers(out.other));
    SET_VECTOR_ELT(ans, 6, text(out.diploids)); SET_VECTOR_ELT(ans, 7, text(out.direct)); SET_VECTOR_ELT(ans, 8, text(out.any));
    SET_VECTOR_ELT(ans, 9, text(trees)); SET_VECTOR_ELT(ans, 10, text(back)); SET_VECTOR_ELT(ans, 11, numbers(lik));
    SET_VECTOR_ELT(ans, 12, text(what)); SET_VECTOR_ELT(ans, 13, numbers(tried)); SET_VECTOR_ELT(ans, 14, numbers(taken)); SET_VECTOR_ELT(ans, 15, integers(origin));
    SET_VECTOR_ELT(ans, 16, integers(out.whole)); SET_VECTOR_ELT(ans, 17, integers(out.size));
    if (!C.relations.aims.empty()) SET_VECTOR_ELT(ans, 18, numbers(C.relations.learned()));
    SET_VECTOR_ELT(ans, 19, numbers(C.limits));
    SEXP st = Rf_allocVector(VECSXP, H.rung.size());
    SET_VECTOR_ELT(ans, 20, st);
    for (size_t i = 0; i < H.rung.size(); i++) SET_VECTOR_ELT(st, i, state_of(*H.rung[i]));
    std::vector<double> scales, rate;
    for (size_t i = 0; i < H.rung.size(); i++) { scales.push_back(H.rung[i]->scale); if (i) rate.push_back(H.taken[i - 1] / std::max(1.0, H.tried[i - 1])); }
    SET_VECTOR_ELT(ans, 21, numbers(H.step)); SET_VECTOR_ELT(ans, 22, numbers(scales)); SET_VECTOR_ELT(ans, 23, numbers(rate));
    SET_VECTOR_ELT(ans, 24, numbers(out.part)); SET_VECTOR_ELT(ans, 25, numbers(density));
    named(ans, nm);
  } catch (std::exception &e) { std::snprintf(errmsg, sizeof(errmsg), "%s", e.what()); }
  PutRNGstate();
  UNPROTECT(1);
  if (errmsg[0]) Rf_error("%s", errmsg);
  return ans;
}

// The log-likelihoods of all loci for given states (see state_of), one row for every state and
// both calculations: [locus + loci * (0: coarse, 1: fine), state]. The arguments are those of C_coal_mcmc.
SEXP C_coal_values(SEXP loci, SEXP species, SEXP start, SEXP control, SEXP states) {
  char errmsg[256] = "";
  const int n = Rf_length(states), L = Rf_length(loci);
  SEXP ans = PROTECT(Rf_allocMatrix(REALSXP, 2 * L, n));
  try {
    Chain C;
    read_chain(C, loci, species, start, control);
    for (int i = 0; i < n; i++) {
      set_state(C, VECTOR_ELT(states, i));
      C.ready();
      for (int k = 0; k < 2; k++) for (int l = 0; l < L; l++) REAL(ans)[2 * L * (size_t)i + k * L + l] = C.each[k][l];
    }
  } catch (std::exception &e) { std::snprintf(errmsg, sizeof(errmsg), "%s", e.what()); }
  UNPROTECT(1);
  if (errmsg[0]) Rf_error("%s", errmsg);
  return ans;
}

}
