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
// factors for every polyploid (Relations): for its number of different parents, and for
// being a descendant of another polyploid. R chooses them.
#include "coal.h"
#include "mdc.h"
#include <R_ext/Random.h>
#include <R_ext/Utils.h>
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
  int now;                                             // gene tree in use
  std::vector<int> z;                                  // allele -> source
  std::unique_ptr<Data> all;                           // with all alleles assigned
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
struct Relation {
  int kind, child, taxon;
  std::vector<int> of;                                 // accessions
  std::vector<double> no, yes;                         // factors of the prior (logarithms), by the number of lineages
  std::vector<uint64_t> among, same;                   // leaves that matter; those of the species
};
enum { PARENT = 0, ORIGIN = 1, ANY = 2 };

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
    taxon.clear();
    for (size_t s = 0; s < sp.size(); s++) taxon.push_back(sp[s].taxon);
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
  void answer(const Tree &T, std::vector<int> &whole, std::vector<int> &size) const {
    std::vector<int> o;
    std::vector<uint64_t> below;
    leaves_below(T, o, below);
    answer(T, o, below, whole, size);
  }
  // For every lineage (node) of a polyploid: the polyploid (taxon) that it comes from, if that is a
  // parent as a whole. If the other lineages come from a relative of several polyploids: all of
  // these. `whole`: the result of answer().
  std::vector<std::vector<int>> direct(const Tree &T, const std::vector<int> &whole) const {
    std::vector<std::vector<int>> out(T.v.size());
    std::vector<int> o;
    std::vector<uint64_t> below;
    leaves_below(T, o, below);
    const uint64_t *all = &below[T.root * W];
    Bits c;
    for (size_t i = 0; i < list.size(); i++) if (list[i].kind == PARENT && whole[i]) for (size_t k = 0; k < o.size(); k++) if (of_species(T, o[k], list[i].child)) {
      closest(T, below, o[k], list[i].among, c);
      if (!outside(c, list[i].same)) out[o[k]].assign(1, list[i].taxon);
    }
    for (size_t i = 0; i < list.size(); i++) if (list[i].kind == ANY && whole[i]) {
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
      for (size_t k = 0; k < nodes.size(); k++) out[nodes[k]] = taxa;
    }
    return out;
  }
  double prior(const Tree &T) const {
    if (number.empty()) return 0;
    std::vector<int> n, whole, size;
    state(T, n, whole, size);
    double x = 0;
    for (size_t s = 0; s < number.size(); s++) if (!number[s].empty()) x += number[s][n[s] - 1];
    for (size_t i = 0; i < list.size(); i++) if (!list[i].no.empty()) {
      const std::vector<double> &t = whole[i] ? list[i].yes : list[i].no;
      x += t[cell(i, size)];
    }
    return x;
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
      seen.resize(number.size());
      for (size_t s = 0; s < number.size(); s++) seen[s].assign(number[s].size(), 0);
      mean.assign(factors().size(), 0.0);
      added = 0;
    }
    const double most = 25;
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
      const size_t z = cell(i, size);
      double &x = list[i].yes[z];
      x = std::min(most, std::max(-most, x + gain(++visits[i][z]) * (aim[i] - whole[i])));
    }
    if (2 * now <= cycles) return;
    const std::vector<double> f = factors();
    for (size_t i = 0; i < f.size(); i++) mean[i] += f[i];
    added++;
  }
  std::vector<double> learned() const { std::vector<double> x = mean; for (size_t i = 0; i < x.size(); i++) x[i] /= added; return x; }

 private:
  int W;
  std::vector<int> owner, twice, taxon;                // species of a leaf; possible hybrids; taxon of a species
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
  std::vector<std::vector<int>> visits, seen;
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
    std::vector<int> o;
    std::vector<uint64_t> below;
    leaves_below(T, o, below);
    std::vector<std::vector<Bits>> parents(leaves.size());
    for (size_t i = 0; i < o.size(); i++) if (T.v[o[i]].left < 0) {
      const int s = owner[T.v[o[i]].tip];
      if (number[s].empty()) continue;
      Bits d;
      closest(T, below, o[i], dip, d);
      for (size_t h = 0; h < twice.size(); h++) if (common(d, leaves[twice[h]])) add(d, leaves[twice[h]]);
      if (std::find(parents[s].begin(), parents[s].end(), d) == parents[s].end()) parents[s].push_back(d);
    }
    n.assign(leaves.size(), 0);
    for (size_t s = 0; s < n.size(); s++) n[s] = (int)std::min(parents[s].size(), number[s].size());
    answer(T, o, below, whole, size);
  }
  void answer(const Tree &T, const std::vector<int> &o, const std::vector<uint64_t> &below, std::vector<int> &whole, std::vector<int> &size) const {
    whole.assign(list.size(), 0); size.assign(list.size(), 1);
    if (list.empty()) return;
    const uint64_t *all = &below[T.root * W];
    std::vector<std::vector<int>> at(leaves.size());   // nodes of the lineages of a polyploid
    for (size_t i = 0; i < o.size(); i++) if (T.v[o[i]].left < 0) at[owner[T.v[o[i]].tip]].push_back(o[i]);
    Bits c, have;
    for (size_t i = 0; i < list.size(); i++) {
      const Relation &r = list[i];
      const std::vector<int> &mine = at[r.child];
      int fewest = 0;
      bool alone = true;
      if (r.kind == ORIGIN) for (size_t k = 0; k < mine.size() && alone; k++) {
        closest(T, below, mine[k], r.among, c);
        for (int w = 0; w < W; w++) if (c[w] & ~r.same[w]) alone = false;
      }
      for (size_t a = 0; a < r.of.size(); a++) {
        const Bits &other = leaves[r.of[a]];
        int n = 0;
        for (int w = 0; w < W; w++) n += count_bits(all[w] & other[w]);
        if (!fewest || n < fewest) fewest = n;
        if (!alone || whole[i]) continue;
        have.assign(W, 0);
        for (size_t k = 0; k < mine.size(); k++) {
          const int p = closest(T, below, mine[k], other, c);
          bool only = p >= 0;
          for (int w = 0; w < W && only; w++) if (below[p * W + w] & r.among[w] & ~r.same[w]) only = false;
          if (only) add(have, c);
        }
        whole[i] = 1;
        for (int w = 0; w < W; w++) if (have[w] != (all[w] & other[w])) whole[i] = 0;
      }
      size[i] = std::max(fewest, 1);
    }
  }
};

class Chain {
 public:
  std::vector<Species> sp;
  std::vector<Locus> loci;
  std::vector<int> owner;                              // slot -> species
  Settings set;
  double longest, hybrid;                              // branches are not longer in the calculation; prior
  int outgroup;                                        // slot of the species at the root
  bool prior_only;
  double ref_free, ref_focal;
  Relations relations;
  double Lb;                                           // its value for the present tree
  Tree T;
  std::vector<std::vector<int>> genomes;               // [species][source]
  std::vector<std::vector<double>> share;
  // focal species
  int f;
  std::vector<std::unique_ptr<Data>> part;             // its alleles are not assigned (or only some of them)
  std::vector<std::vector<int>> summed;                // [locus]: these alleles
  int block;                                           // at most so many at a locus
  bool some_fixed;                                     // there are others
  std::vector<int> quick, slow;                        // loci, by the number of states
  double Lq, Ls;                                       // their log-likelihoods
  std::vector<double> each;                            // log-likelihoods of the loci with all alleles assigned
  std::vector<int> half[2];                            // loci with fewer and with more alleles
  double total() const { double x = 0; for (size_t l = 0; l < each.size(); l++) x += each[l]; return x; }
  // For every species, and in the last row for the moves of the whole tree: how often all its
  // moves were tried, and had to wait because the present tree was too large to calculate;
  // single changes that were examined, and refused because the new tree was too large.
  enum { TRIED, WAITED, EXAMINED, REFUSED };
  std::vector<double> limits;
  double &count(int s, int what) { return limits[4 * (s < 0 ? sp.size() : (size_t)s) + what]; }
  double heat;                                         // weight of the gene trees: below 1 only in the first cycles
  std::map<std::string, std::pair<double, double>> moves;  // proposed, accepted

  Chain() : longest(8), hybrid(0.1), outgroup(0), prior_only(false), ref_free(-1), ref_focal(-1), Lb(0), f(-1), block(5), some_fixed(false), Lq(0), Ls(0), heat(1) {}

  // A species tree on which a gene tree has very many states is a very bad one.
  // It is not examined any further, and counts as impossible: false.
  template <class F> static bool possible(F calculate) {
    try { calculate(); return true; }
    catch (std::runtime_error &e) { if (!std::strstr(e.what(), "too many states")) throw; return false; }
  }

  // ---- likelihood ----
  double value(Data &D, const Tree &X, const std::vector<int> &cap) const {
    const Flat x(X);
    const double b = D.compile(x, cap)->eval(clipped(x), 0, 0);
    // The states are kept for similar trees. A single tree can need more memory than its share,
    // which is no problem as long as this does not happen at many loci.
    if (D.bytes() > set.memory && bytes() > most_bytes) D.forget();
    return b;
  }
  static constexpr double most_bytes = 6e8;
  double bytes() const {
    double x = 0;
    for (size_t l = 0; l < part.size(); l++) if (part[l]) x += part[l]->bytes();
    for (size_t l = 0; l < loci.size(); l++) if (loci[l].all) x += loci[l].all->bytes();
    return x;
  }
  std::vector<double> clipped(const Flat &x) const {
    std::vector<double> t = x.length;
    for (size_t i = 0; i < t.size(); i++) t[i] = std::min(std::max(t[i], 1e-6), longest);
    return t;
  }
  RawTree raw(const Locus &l, int tree, int focal, const std::vector<int> &open) const {
    RawTree r = l.trees[tree];
    for (size_t i = 0; i < r.group.size(); i++) {
      const int a = r.group[i], s = l.sp[a];
      r.group[i] = s == focal && std::find(open.begin(), open.end(), a) != open.end() ? -1 - l.acc[a] : sp[s].slot + l.z[a];
    }
    return r;
  }
  std::unique_ptr<Data> data(const Locus &l, int tree, int focal, const std::vector<int> &open = std::vector<int>()) const {
    Settings s = set;
    if (focal < 0) s.ref = ref_free; else s.ref = ref_focal;
    return make_data(std::vector<RawTree>(1, raw(l, tree, focal, open)), (int)owner.size(), s);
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
    for (size_t l = 0; l < part.size(); l++) for (size_t k = 0; k < c.size(); k++) for (size_t a = 0; a < part[l]->fixed[k].size(); a++) {
      const int n = part[l]->fixed[k][a];
      if (sp[f].kind == POLYPLOID ? n > c[k] : n > 0 && !c[k]) return false;
    }
    return true;
  }
  double focal_value(const State &S, const std::vector<int> &which) {
    if (prior_only) return 0;
    const Tree X = focal_tree(S);
    const std::vector<int> cap = capacity(S);
    double sum = 0;
    for (size_t i = 0; i < which.size(); i++) {
      part[which[i]]->share = S.share;
      sum += value(*part[which[i]], X, cap);
    }
    return sum;
  }

  // ---- moves ----
  static double u01() { return unif_rand(); }
  bool place(const Tree &X, int v) const { return v != X.root && X.v[v].parent != -2 && X.v[v].tip != outgroup; }
  std::vector<int> places(const Tree &X) const { std::vector<int> e; for (int v = 0; v < (int)X.v.size(); v++) if (place(X, v)) e.push_back(v); return e; }
  static int leaf(const Tree &X, int slot) { for (int v = 0; v < (int)X.v.size(); v++) if (X.v[v].tip == slot) return v; return -1; }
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

  bool accept_focal(State &S, State &N, double logq, const char *what) {
    std::pair<double, double> &m = moves[what];
    m.first++;
    if (!std::isfinite(logq) || !room(N)) return false;
    renumber(N.T);
    // Two steps (delayed acceptance): loci with many states are only
    // calculated if the others agree.
    double q = 0, s = 0;
    const double b = relations.prior(N.T);
    count(f, EXAMINED)++;
    if (!possible([&] { q = focal_value(N, quick); })) { count(f, REFUSED)++; return false; }
    if (!(std::log(u01()) < heat * (q - Lq) + logq + b - Lb)) return false;
    if (!possible([&] { s = focal_value(N, slow); })) { count(f, REFUSED)++; return false; }
    if (!slow.empty() && !(std::log(u01()) < heat * (s - Ls))) return false;
    S = N; Lq = q; Ls = s; Lb = b;
    m.second++;
    return true;
  }
  void regraft(State &S) {
    State N = S;
    const int slot = sp[f].slot + any(S.sources()), l = leaf(N.T, slot);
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
    const int slot = sp[f].slot + any(S.sources()), l = leaf(N.T, slot), s = sibling(N.T, l);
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
    accept_focal(S, N, 0, "transfer");
  }
  void focal_length(State &S) {                                     // of a source, or of a branch next to it
    State N = S;
    const int l = leaf(N.T, sp[f].slot + any(S.sources()));
    int v = l;
    const double u = u01();
    if (u > 0.4) v = u > 0.7 ? N.T.v[l].parent : sibling(N.T, l);
    if (v == N.T.root) return;
    const double z = (u01() - 0.5) * 2, o = N.T.v[v].length, n = o * std::exp(z);
    N.T.v[v].length = n;
    accept_focal(S, N, z - (n - o), "length of a source");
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
      const double te = put(N.T, any(e), first + b, exp_rand());
      N.genomes[a] -= n; N.genomes[b] = n;
      accept_focal(S, N, lchoose_int(G - 1, K - 1) - lchoose_int(G - 1, K) +
                   std::log((1 - more(K + 1)) / more(K) / K * s.size() * (g - 1) * te), "more sources");
    } else {
      const int M = K - 1, i = pick(K), b = k[i];
      k.erase(k.begin() + i);
      const int a = any(k);
      const double tm = take(N.T, leaf(N.T, first + b));
      N.genomes[a] += N.genomes[b]; N.genomes[b] = 0;
      const int g = N.genomes[a];
      int s = 0;
      for (int j = 0; j < M; j++) s += N.genomes[k[j]] > 1;
      accept_focal(S, N, lchoose_int(G - 1, K - 1) - lchoose_int(G - 1, M - 1) -
                   std::log((1 - more(K)) / more(M) / M * s * (g - 1) * tm), "fewer sources");
    }
  }

  // All moves for one species, and a new assignment of its alleles
  void focus(int species, int n) {
    f = species;
    State S;
    S.T = T; S.genomes = genomes[f]; S.share = share[f];
    if (!prior_only) {
      part.clear();
      choose_alleles();
      for (size_t l = 0; l < loci.size(); l++) {
        part.push_back(data(loci[l], loci[l].now, f, summed[l]));
        std::vector<std::vector<int>> &x = part[l]->fixed;
        x.assign(sp[f].slots, std::vector<int>());
        part[l]->first = sp[f].slot;
        for (size_t a = 0; a < loci[l].sp.size(); a++) if (loci[l].sp[a] == f && std::find(summed[l].begin(), summed[l].end(), (int)a) == summed[l].end()) {
          std::vector<int> &y = x[loci[l].z[a]];
          if ((int)y.size() <= loci[l].acc[a]) y.resize(loci[l].acc[a] + 1, 0);
          y[loci[l].acc[a]]++;
        }
      }
      std::vector<double> value1(loci.size());
      const Tree X = focal_tree(S);
      // (if the sum has too many states, this species has to wait for a better tree)
      count(f, TRIED)++;
      if (!possible([&] { for (size_t l = 0; l < loci.size(); l++) { part[l]->share = S.share; value1[l] = value(*part[l], X, capacity(S)); } })) { count(f, WAITED)++; return; }
      split_loci();
      Lq = Ls = 0;
      for (size_t i = 0; i < quick.size(); i++) Lq += value1[quick[i]];
      for (size_t i = 0; i < slow.size(); i++) Ls += value1[slow[i]];
    }
    for (int i = 0; i < n; i++) {
      check_interrupt();
      const double u = u01();
      // (the probability of a jump must not depend on the number of sources)
      if (u < (sp[f].kind == HYBRID ? 0.55 : 0.4)) jump(S); else if (u < 0.6) regraft(S); else if (u < 0.8) slide(S); else if (u < 0.88) transfer(S); else focal_length(S);
    }
    T = S.T; genomes[f] = S.genomes; share[f] = S.share;
    if (!prior_only) {
      const Tree X = focal_tree(S);
      const Flat x(X);
      const std::vector<int> cap = capacity(S);
      std::vector<std::vector<int>> z;
      int count[2] = {0, 0};
      for (size_t l = 0; l < loci.size(); l++) {
        part[l]->share = S.share;
        part[l]->compile(x, cap)->draw(clipped(x), z, uniform);
        const std::vector<int> &g = loci[l].trees[loci[l].now].group;
        int a = 0;
        for (size_t i = 0; i < g.size(); i++) if (loci[l].sp[g[i]] == f) {
          if (std::find(summed[l].begin(), summed[l].end(), g[i]) != summed[l].end()) loci[l].z[g[i]] = z[0][a++];
          if (sp[f].kind == HYBRID) count[loci[l].z[g[i]]]++;
        }
      }
      if (sp[f].kind == HYBRID && S.sources().size() == 2) {
        const double a = gamma_int(1 + count[0]), b = gamma_int(1 + count[1]);
        share[f][0] = a / (a + b); share[f][1] = b / (a + b);
      }
      part.clear();
    } else if (sp[f].kind == HYBRID && S.sources().size() == 2) { share[f][0] = u01(); share[f][1] = 1 - share[f][0]; }
  }
  static double gamma_int(int n) { double x = 0; for (int i = 0; i < n; i++) x += exp_rand(); return x; }
  // If a locus has many alleles of the species, only some of them are summed; the
  // others keep their source until the next time.
  void choose_alleles() {
    summed.assign(loci.size(), std::vector<int>());
    some_fixed = false;
    for (size_t l = 0; l < loci.size(); l++) {
      std::vector<int> &x = summed[l];
      for (size_t a = 0; a < loci[l].sp.size(); a++) if (loci[l].sp[a] == f) x.push_back((int)a);
      if ((int)x.size() <= block) continue;
      for (int i = 0; i < block; i++) std::swap(x[i], x[i + pick((int)x.size() - i)]);
      x.resize(block);
      some_fixed = true;
    }
  }
  // Loci with many alleles of the species take most of the time. They must not
  // depend on the present state, otherwise the two steps would not be allowed.
  void split_loci() {
    quick.clear(); slow.clear();
    std::vector<double> n;
    for (size_t l = 0; l < loci.size(); l++) n.push_back(std::pow(2.0, (double)summed[l].size()) * loci[l].sp.size());
    std::vector<double> s = n;
    std::sort(s.begin(), s.end());
    const double middle = s[(s.size() - 1) / 2];
    for (size_t l = 0; l < loci.size(); l++) (n[l] > 3 * middle ? slow : quick).push_back((int)l);
  }

  // ---- moves with all alleles assigned ----
  // The log-likelihoods of some loci (their numbers are in `which`)
  std::vector<double> free_value(const Tree &X, const std::vector<int> &which) {
    std::vector<double> x(which.size(), 0.0);
    if (!prior_only) for (size_t i = 0; i < which.size(); i++) x[i] = value(*loci[which[i]].all, X, std::vector<int>());
    return x;
  }
  // `steps`: first with the smaller half of the loci (delayed acceptance)
  void accept_free(Tree &N, double logq, const char *what, bool steps) {
    std::pair<double, double> &m = moves[what];
    m.first++;
    renumber(N);
    std::vector<double> l[2];
    const double b = steps ? relations.prior(N) : Lb;           // (without `steps`, only a length changed)
    double d = logq + b - Lb;
    count(-1, EXAMINED)++;
    for (int k = 0; k < 2; k++) {
      if (!possible([&] { l[k] = free_value(N, half[k]); })) { count(-1, REFUSED)++; return; }
      for (size_t i = 0; i < half[k].size(); i++) d += heat * (l[k][i] - each[half[k][i]]);
      if (steps || k == 1) { if (!(std::log(u01()) < d)) return; d = 0; }
    }
    for (int k = 0; k < 2; k++) for (size_t i = 0; i < half[k].size(); i++) each[half[k][i]] = l[k][i];
    T = N; Lb = b; m.second++;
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
  void prune() {                                                    // a subtree to any other place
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
    const int to = e[pick((int)e.size())], q = N.v[to].parent;
    const double te = N.v[to].length, a = u01() * te;
    N.v[p].left = to; N.v[p].right = v; N.v[p].parent = q; N.v[p].length = te - a;
    N.v[to].parent = p; N.v[to].length = a; N.v[v].parent = p;
    if (N.v[q].left == to) N.v[q].left = p; else N.v[q].right = p;
    accept_free(N, std::log(te / tm), "prune", true);
  }
  void other_gene_tree(int l) {                                     // of the same locus, by its weight
    double u = u01();
    int t = 0;
    while (t + 1 < (int)loci[l].weight.size() && (u -= loci[l].weight[t]) > 0) t++;
    if (t == loci[l].now) return;
    std::unique_ptr<Data> D = data(loci[l], t, -1);
    std::pair<double, double> &m = moves["gene tree"];
    m.first++;
    double b = 0;
    count(-1, EXAMINED)++;
    if (!possible([&] { b = value(*D, T, std::vector<int>()); })) { count(-1, REFUSED)++; return; }
    if (std::log(u01()) < heat * (b - each[l])) { loci[l].all = std::move(D); loci[l].now = t; each[l] = b; m.second++; }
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
    const std::vector<std::vector<int>> known = swaps(who);
    std::pair<double, double> &m = moves["swap"];
    for (size_t l = 0; l < loci.size(); l++) for (int i = 0; i < 4; i++) {
      Locus &L = loci[l];
      std::vector<int> z = L.z, p;
      if (!known.empty() && u01() < 0.75) p = known[pick((int)known.size())];
      else {                                                        // any sources
        for (size_t k = 0; k < owner.size(); k++) p.push_back((int)k);
        for (size_t j = 0; j < who.size(); j++) if (u01() < 0.5) {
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
      std::unique_ptr<Data> D;
      double b = 0;
      count(-1, EXAMINED)++;
      const bool good = possible([&] { D = data(L, L.now, -1); b = value(*D, T, std::vector<int>()); });
      if (!good) count(-1, REFUSED)++;
      if (good && std::log(u01()) < heat * (b - each[l]) + d) {
        L.all = std::move(D); each[l] = b; m.second++;
      } else std::swap(z, L.z);
    }
  }
  void ready() {                                                    // after a new assignment
    if (!prior_only) for (size_t l = 0; l < loci.size(); l++) loci[l].all = data(loci[l], loci[l].now, -1);
    if (half[0].empty() && half[1].empty()) {
      std::vector<std::pair<size_t, int>> o;
      for (size_t l = 0; l < loci.size(); l++) o.push_back(std::make_pair(loci[l].sp.size(), (int)l));
      std::sort(o.begin(), o.end());
      for (size_t i = 0; i < o.size(); i++) half[2 * i < o.size() ? 0 : 1].push_back(o[i].second);
    }
    each.assign(loci.size(), 0.0);
    for (int k = 0; k < 2; k++) { const std::vector<double> x = free_value(T, half[k]); for (size_t i = 0; i < x.size(); i++) each[half[k][i]] = x[i]; }
  }
  void free(int n) {
    count(-1, TRIED)++;
    if (!possible([&] { ready(); })) { count(-1, WAITED)++; each.assign(loci.size(), NA_REAL); return; }
    for (int i = 0; i < n; i++) {
      if (i % 16 == 0) check_interrupt();
      const double u = u01();
      if (u < 0.6) length(); else if (u < 0.85) exchange(); else prune();
    }
    if (!prior_only) for (size_t l = 0; l < loci.size(); l++) if (loci[l].trees.size() > 1) for (int i = 0; i < 3; i++) other_gene_tree((int)l);
    swap_sources();
  }
  void cycle(int focal_moves, int free_moves) {
    std::vector<int> o;
    for (size_t s = 0; s < sp.size(); s++) if (sp[s].kind != PLAIN) o.push_back((int)s);
    for (size_t i = o.size(); i > 1; i--) std::swap(o[i - 1], o[pick((int)i)]);
    Lb = relations.prior(T);
    for (size_t i = 0; i < o.size(); i++) { focus(o[i], focal_moves); free(free_moves); }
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

// ---- a sample as a table ----
struct Lines {
  std::vector<int> sample, species, source;
  std::vector<double> amount, own, other;              // genomes or share; length of the branches to the closest species
  std::vector<std::string> diploids, any;              // the closest leaves (slots) of different kinds
  std::vector<std::string> direct;                     // polyploids (taxa) that it comes from
  std::vector<int> whole, size;                        // [sample][relation]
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
  C.relations.answer(T, whole, size);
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
  return Flat(N).name.back();
}

SEXP text(const std::vector<std::string> &x) { SEXP s = Rf_allocVector(STRSXP, x.size()); PROTECT(s); for (size_t i = 0; i < x.size(); i++) SET_STRING_ELT(s, i, Rf_mkChar(x[i].c_str())); UNPROTECT(1); return s; }
SEXP numbers(const std::vector<double> &x) { SEXP s = Rf_allocVector(REALSXP, x.size()); std::copy(x.begin(), x.end(), REAL(s)); return s; }
SEXP integers(const std::vector<int> &x) { SEXP s = Rf_allocVector(INTSXP, x.size()); std::copy(x.begin(), x.end(), INTEGER(s)); return s; }

void read_chain(Chain &C, SEXP loci, SEXP species, SEXP start, SEXP control) {
  const double *c = REAL(control);
  C.outgroup = (int)c[0]; C.set.eps = c[1]; C.set.max_states = (size_t)c[2]; C.longest = c[3]; C.hybrid = c[4]; C.prior_only = c[5] != 0;
  if (Rf_length(control) < 12 || c[11] < 1) throw std::runtime_error("wrong control values");
  if (Rf_length(control) > 12 && (Rf_length(control) < 14 || !(c[12] >= 0) || !(c[13] > 0 && c[13] <= 1))) throw std::runtime_error("wrong control values");
  C.block = (int)c[11];
  const int S = Rf_length(VECTOR_ELT(species, 0)), nl = Rf_length(loci);
  C.set.memory = 400e6 / std::max(1, 2 * nl);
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
    L.now = (int)(std::max_element(L.weight.begin(), L.weight.end()) - L.weight.begin());
    L.z.assign(n, 0);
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
//   last three can be missing. relations: list(kind, child, list of other polyploids).
//   factors of the prior, as logarithms: NULL or list(for every species the values for 1, 2, ...
//   different parents; for every relation numeric() or a matrix with a row for each
//   number of lineages of the other polyploid and the columns "no" and "yes"). With two more
//   elements, the probabilities that are wanted (for every species a vector; for every
//   relation a number, or -1), the chain improves these factors and returns them.
// start: list(left, right, tip, length) in postorder, one leaf per species
// control: outgroup, eps, max_states, longest, hybrid, prior_only, cycles, every,
//   focal moves, free moves, shake, block; can be missing: cycles of the warm-up, first
//   weight of the gene trees in the warm-up (above 0, at most 1)
// Returns a list with a table of the sources of every sample, the trees, the
// log-likelihoods, and `limits` (see class Chain; four numbers per species).
SEXP C_coal_mcmc(SEXP loci, SEXP species, SEXP start, SEXP control) {
  static const char *const nm[] = {"sample", "species", "source", "amount", "own", "other", "diploids", "direct", "any",
                                   "tree", "backbone", "loglik", "move", "proposed", "accepted", "origin", "whole", "size", "factors", "limits"};
  char errmsg[256] = "";
  SEXP ans = PROTECT(Rf_allocVector(VECSXP, 20));
  GetRNGstate();
  try {
    Chain C;
    read_chain(C, loci, species, start, control);
    const double *c = REAL(control);
    const int cycles = (int)c[6], every = std::max(1, (int)c[7]), focal = (int)c[8], loose = (int)c[9];
    if (c[10] != 0) C.shake();
    Lines out;
    std::vector<std::string> trees, back;
    std::vector<double> lik;
    std::vector<int> origin;                                      // source of every allele, except for plain diploids
    // Warm-up: with many loci, a chain can stay for a long time in a tree that is better than
    // all similar trees, but much worse than the best ones. In the first cycles, the gene trees
    // have a low weight, which then grows to 1. These cycles are never part of the result.
    const int warm = Rf_length(control) > 13 ? std::min((int)c[12], cycles / 4) : 0;
    for (int i = 1; i <= cycles; i++) {
      C.heat = i <= warm ? std::pow(c[13], 1 - (i - 1.0) / warm) : 1;
      C.cycle(focal, loose);
      if (i == cycles / 4) C.limits.assign(C.limits.size(), 0.0);  // (the first trees are often bad)
      if (!C.relations.aims.empty()) C.relations.learn(C.T, i, cycles);
      if (i % every) continue;
      describe(C, i / every, out);
      std::string s;
      newick(C.T, C.T.root, s);
      trees.push_back(s + ";"); back.push_back(backbone(C)); lik.push_back(C.total());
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
    named(ans, nm);
  } catch (std::exception &e) { std::snprintf(errmsg, sizeof(errmsg), "%s", e.what()); }
  PutRNGstate();
  UNPROTECT(1);
  if (errmsg[0]) Rf_error("%s", errmsg);
  return ans;
}

}
