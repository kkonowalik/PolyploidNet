// Probability of gene-tree topologies under the multispecies coalescent, on a
// species tree in which a polyploid has one leaf ("source") for every parental
// lineage. The probability is summed over all assignments of the polyploid's
// alleles to the sources.
//
// Method: ancestral configurations (Wu 2012, Evolution 66: 763-775). A state is
// the set of gene-tree lineages that are present at one point of a species
// branch, together with the alleles of the polyploid that have entered so far.
// Lineages that wait below the same node of the gene tree are interchangeable,
// so a state only holds their number. A polytomy therefore costs less than a
// resolved node, and gets the sum of the probabilities of all its resolutions.
//
// Every accession of the polyploid has its own copy of each genome, so the
// alleles of one accession compete for places and those of others do not.
//
// Two things keep the number of states small:
// * alleles of the polyploid that are attached to the same node are
//   interchangeable as well;
// * `eps`: a state is left out if it is much less probable (at the length `ref`
//   of the branch) than another one with the same alleles that is at least as
//   close to the root of the gene tree. `ref` must not be much longer than the
//   branch: if several lineages enter a long branch it is improbable that none of
//   them coalesces, but on a short branch this is the most probable state.
//
// Branch lengths are in coalescent units (generations / 2N for diploids).
#ifndef POLYPLOIDNET_COAL_H
#define POLYPLOIDNET_COAL_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace coal {

typedef uint64_t u64;

inline int popcount(u64 x) { int n = 0; while (x) { x &= x - 1; n++; } return n; }
inline double choose(int n, int k) { double x = 1; for (int i = 1; i <= k; i++) x = x * (n - k + i) / i; return x; }
inline double falling(int n, int k) { double x = 1; for (int i = 0; i < k; i++) x *= n - i; return x; }

// One gene tree as it comes from R: nodes are numbered leaves first.
struct RawTree {
  std::vector<int> parent;   // node -> parent, -1 for the root
  std::vector<int> group;    // leaf -> diploid species, -1 - a for accession a of the polyploid
  int locus;
  double weight;             // weight of this tree among the trees of its locus
  double locus_weight;       // weight of the locus
};

// h of a polytomy (see DataW::finish), summed over all its resolutions, if h is 1 for its parts.
// parts: number of coalescences in a part -> number of such parts. (Only these numbers
// matter, so that parts with equal numbers do not have to be distinguished.) The
// first division separates the parts into two groups, with t1 and t2:
//   t = sum over the divisions t1 t2 / (2 * all coalescences).
inline double resolutions(const std::map<int, int> &parts) {
  static std::map<std::map<int, int>, double> known;
  if (parts.size() == 1 && parts.begin()->first == 0) return std::ldexp(falling(parts.begin()->second, parts.begin()->second), 1 - parts.begin()->second);
  const std::map<std::map<int, int>, double>::const_iterator old = known.find(parts);
  if (old != known.end()) return old->second;
  const int k = (int)parts.size();
  std::vector<int> events, most, step;
  int N = 1;
  for (std::map<int, int>::const_iterator i = parts.begin(); i != parts.end(); ++i) { events.push_back(i->first + 1); most.push_back(i->second); step.push_back(N); N *= i->second + 1; }
  std::vector<double> t(N, 0.0);
  std::vector<int> a(k, 0), b(k);
  for (int s = 1; s < N; s++) {
    for (int i = 0; i < k; i++) a[i] = s / step[i] % (most[i] + 1);
    int size = 0, all = -1;
    for (int i = 0; i < k; i++) { size += a[i]; all += a[i] * events[i]; }
    if (size == 1) { t[s] = 1; continue; }
    std::fill(b.begin(), b.end(), 0);
    double x = 0;
    int s1 = 0;
    for (;;) {                                     // all ways to take b of the a
      int i = 0;
      while (i < k && b[i] == a[i]) { s1 -= b[i] * step[i]; b[i++] = 0; }
      if (i == k) break;
      b[i]++; s1 += step[i];
      if (s1 == s) continue;
      double ways = t[s1] * t[s - s1];
      for (int q = 0; q < k; q++) ways *= choose(a[q], b[q]);
      x += ways;
    }
    t[s] = x / (2.0 * all);
  }
  if (known.size() > 100000) known.clear();
  return known[parts] = t[N - 1];
}

// Species tree. tip: >= 0 diploid species, -1 internal node, -2 - j source j.
struct Node { int left, right, parent, tip; double length; };
struct Tree {
  std::vector<Node> v;
  int root;
  std::vector<int> genomes;  // number of genomes of every source
  bool distinct;             // do sources with equal numbers of genomes differ? (see Data::fixed)
  Tree() : root(-1), distinct(false) {}
};

inline void postorder(const Tree &T, int v, std::vector<int> &out) {
  if (T.v[v].left >= 0) { postorder(T, T.v[v].left, out); postorder(T, T.v[v].right, out); }
  out.push_back(v);
}

// ---- changes of a tree ----
inline int insert_leaf(Tree &T, int edge, int tip, double length) {     // on the branch above `edge`
  const int leaf = (int)T.v.size(), q = leaf + 1, p = T.v[edge].parent;
  const double t = T.v[edge].length;
  T.v.push_back(Node{-1, -1, q, tip, length});
  T.v.push_back(Node{edge, leaf, p, -1, t / 2});
  T.v[edge].length = t / 2; T.v[edge].parent = q;
  if (p >= 0) { if (T.v[p].left == edge) T.v[p].left = q; else T.v[p].right = q; } else T.root = q;
  return leaf;
}
inline void remove_leaf(Tree &T, int leaf) {
  const int p = T.v[leaf].parent, s = T.v[p].left == leaf ? T.v[p].right : T.v[p].left, g = T.v[p].parent;
  T.v[s].length += T.v[p].length; T.v[s].parent = g;
  if (g >= 0) { if (T.v[g].left == p) T.v[g].left = s; else T.v[g].right = s; } else T.root = s;
  T.v[p].parent = T.v[leaf].parent = -2;                          // not in the tree any more
}
inline void renumber(Tree &T) {
  std::vector<int> o, id(T.v.size(), -1);
  postorder(T, T.root, o);
  Tree N;
  N.genomes = T.genomes; N.distinct = T.distinct;
  for (size_t i = 0; i < o.size(); i++) id[o[i]] = (int)i;
  for (size_t i = 0; i < o.size(); i++) {
    Node x = T.v[o[i]];
    x.left = x.left < 0 ? -1 : id[x.left]; x.right = x.right < 0 ? -1 : id[x.right];
    x.parent = o[i] == T.root ? -1 : id[x.parent];
    N.v.push_back(x);
  }
  N.root = (int)o.size() - 1;
  T = N;
}

struct Id {                                        // 128 bits, made from the contents
  u64 a, b;
  Id() : a(0), b(0) {}
  bool operator==(const Id &o) const { return a == o.a && b == o.b; }
  bool operator<(const Id &o) const { return a < o.a || (a == o.a && b < o.b); }
  void add(u64 x) {
    a = scramble(a ^ (x + 0x9E3779B97F4A7C15ULL)); b = scramble((b + x) * 0xD6E8FEB86659FD93ULL + 0xA0761D6478BD642FULL);
  }
  static u64 scramble(u64 h) { h ^= h >> 30; h *= 0xBF58476D1CE4E5B9ULL; h ^= h >> 27; h *= 0x94D049BB133111EBULL; return h ^ (h >> 31); }
};

// The same tree in postorder, with the two sides of every node in a fixed
// order, and a name for every subtree. Equal names mean equal subtrees.
// (The names are parts of one text, that of the whole tree: with a text for each subtree, making them
// took more time than the likelihood of a large tree.)
struct Flat {
  std::vector<int> left, right, tip, source, id;   // id: number of the node in the Tree
  std::vector<double> length;
  std::vector<Id> kind;                              // of the leaves: equal for leaves with equal names
  Flat(const Tree &T) {
    id.reserve(T.v.size());
    postorder(T, T.root, id);
    const int n = (int)id.size();
    std::vector<int> pos(T.v.size(), -1);
    std::vector<std::string> leaf(n);
    left.assign(n, -1); right.assign(n, -1); tip.resize(n); length.resize(n); from.resize(n); letters.resize(n); kind.resize(n);
    for (int i = 0; i < n; i++) {
      const Node &x = T.v[id[i]];
      pos[id[i]] = i;
      tip[i] = x.tip; length[i] = x.length;
      if (x.left >= 0) {
        int l = pos[x.left], r = pos[x.right];
        if (compare(leaf, r, l) < 0) std::swap(l, r);
        left[i] = l; right[i] = r;
        letters[i] = letters[l] + letters[r] + 3;
      } else {
        std::string &s = leaf[i];
        s = x.tip >= 0 ? std::to_string(x.tip) : "s" + std::to_string(T.genomes[-2 - x.tip]);
        if (x.tip <= -2 && T.distinct) s += "k" + std::to_string(-2 - x.tip);
        letters[i] = s.size();
        kind[i].add(x.tip >= 0 ? 0 : x.tip <= -2 && T.distinct ? 2 : 1); kind[i].add(x.tip >= 0 ? x.tip : T.genomes[-2 - x.tip]);
        if (x.tip <= -2 && T.distinct) kind[i].add(-2 - x.tip);
      }
    }
    whole.resize(letters[n - 1]);
    from[n - 1] = 0;
    for (int i = n - 1; i >= 0; i--) {                // (a node comes after those below it)
      const size_t f = from[i];
      if (left[i] < 0) { std::copy(leaf[i].begin(), leaf[i].end(), whole.begin() + f); continue; }
      const int l = left[i], r = right[i];
      whole[f] = '('; from[l] = f + 1;
      whole[f + 1 + letters[l]] = ','; from[r] = f + 2 + letters[l];
      whole[f + letters[i] - 1] = ')';
    }
  }
  std::string name(int i) const { return whole.substr(from[i], letters[i]); }
  const std::string &name() const { return whole; }     // of the whole tree
  int size() const { return (int)id.size(); }

 private:
  std::string whole;
  std::vector<size_t> from, letters;
  // The order of the names of two subtrees, without making them ('(' comes before all signs in the names of the leaves)
  int compare(const std::vector<std::string> &leaf, int a, int b) const {
    if (left[a] < 0) return left[b] < 0 ? leaf[a].compare(leaf[b]) : 1;
    if (left[b] < 0) return -1;
    const int x = compare(leaf, left[a], left[b]);
    return x ? x : compare(leaf, right[a], right[b]);
  }
};

// at(m, k): probability that m lineages have become k after time t. All terms
// are >= 0 (uniformisation), so there is no loss of precision.
struct Death {
  int M;
  std::vector<double> g, d;
  Death() : M(0) {}
  Death(int M_, double t) : M(M_) {
    const int N = M + 1;
    g.assign(N * N, 0.0); d.assign(N * N, 0.0);
    if (!(t < 1e8)) {
      for (int m = 0; m <= M; m++) g[m * N + (m ? 1 : 0)] = 1;
      return;
    }
    const double L = std::max(1.0, M * (M - 1) / 2.0);
    int halvings = 0;
    double h = t;
    while (L * h > 1) { h /= 2; halvings++; }
    std::vector<double> term(N * N, 0.0), next(N * N);
    for (int m = 0; m <= M; m++) term[m * N + m] = std::exp(-L * h);
    g = term;
    for (int n = 1; n <= 18; n++) {
      std::fill(next.begin(), next.end(), 0.0);
      for (int m = 0; m <= M; m++) for (int k = 0; k <= m; k++) {
        double x = term[m * N + k] * (1 - k * (k - 1) / 2.0 / L);
        if (k < m) x += term[m * N + k + 1] * ((k + 1) * k / 2.0 / L);
        next[m * N + k] = x * L * h / n;
      }
      term.swap(next);
      for (int i = 0; i < N * N; i++) g[i] += term[i];
    }
    for (; halvings > 0; halvings--) {
      std::fill(next.begin(), next.end(), 0.0);
      for (int m = 0; m <= M; m++) for (int j = 0; j <= m; j++) {
        const double x = g[m * N + j];
        if (x > 0) for (int k = 0; k <= j; k++) next[m * N + k] += x * g[j * N + k];
      }
      g.swap(next);
    }
    for (int m = 0; m <= M; m++) for (int k = 0; k <= m; k++) {
      d[m * N + k] = (k < m ? (k + 1) * k / 2.0 * g[m * N + k + 1] : 0) - k * (k - 1) / 2.0 * g[m * N + k];
    }
  }
  double at(int m, int k) const { return g[m * (M + 1) + k]; }
  double slope(int m, int k) const { return d[m * (M + 1) + k]; }     // derivative with respect to t
};

// The same tables are needed again and again: for all gene trees, and for the
// branches that a change of the tree leaves alone.
typedef std::shared_ptr<const Death> DeathPtr;
inline DeathPtr death_table(int M, double t) {
  struct Hash {
    size_t operator()(const std::pair<int, double> &k) const { return std::hash<double>()(k.second) * 31 + (size_t)k.first; }
  };
  static std::unordered_map<std::pair<int, double>, DeathPtr, Hash> known;
  static size_t numbers = 0;
  const std::pair<int, double> key(M, t);
  const auto f = known.find(key);
  if (f != known.end()) return f->second;
  if (numbers > 4000000) { known.clear(); numbers = 0; }
  numbers += 2 * (size_t)(M + 1) * (M + 1) + 20;
  return known[key] = std::make_shared<const Death>(M, t);
}

struct Settings {
  // See above. ref = 0: half the length of every branch. ref = -1: the same in
  // steps, so that the states can be used again for other trees. ref = -2: in
  // coarser steps.
  double eps, ref;
  size_t max_states;                               // more are an error, ...
  size_t cap;                                      // ... or only the best ones are kept (0: no). See DataW::best_of
  double memory;                                   // bytes for states that may be used again
  Settings() : eps(1e-4), ref(-1), max_states(3000000), cap(0), memory(250e6) {}
};

// The states and probabilities of subtrees without open alleles depend on nothing but the
// alleles in the subtree. A store keeps them for all species trees and assignments of the alleles
// that belong to the same gene tree and settings.
struct Store { virtual ~Store() {} virtual double bytes() const = 0; };
typedef std::shared_ptr<Store> StorePtr;
struct IdHash { size_t operator()(const Id &x) const { return (size_t)x.a; } };

// What a fit needs from the data, whatever the size of the gene trees
class Compiled {
 public:
  std::vector<int> free;     // branches whose length matters
  virtual ~Compiled() {}
  virtual double eval(const std::vector<double> &t, std::vector<double> *locus, std::vector<double> *grad) = 0;
  // posterior probability of every allele and source, for every gene tree:
  // [tree][allele * sources + source]; share[tree]: weight within its locus
  virtual void assign(const std::vector<double> &t, std::vector<std::vector<double>> &post, std::vector<double> &share) = 0;
  // The same with only those states that have a share of more than `eps` in the
  // probability at these lengths. Much faster, and right for similar lengths.
  virtual std::unique_ptr<Compiled> trim(const std::vector<double> &t, double eps) = 0;
  // One random assignment of the alleles, [tree][allele] -> source, with its
  // probability given the gene tree. `uniform` returns random numbers in (0, 1).
  virtual void draw(const std::vector<double> &t, std::vector<std::vector<int>> &z, double (*uniform)()) = 0;
  // The logarithm of the part of the probability of gene tree `i` that belongs to one assignment
  virtual double part(const std::vector<double> &t, size_t i, const std::vector<int> &z) = 0;
  virtual double size() const = 0;                 // number of states: a measure of the time
};
class Data {
 public:
  Settings set;
  // For a diploid of hybrid origin: every allele comes from source k with the
  // probability share[k], independently of the others. Empty: a polyploid, the
  // alleles of an accession compete for the places in its genomes.
  std::vector<double> share;
  // Alleles of the polyploid that have a source already: their numbers,
  // [source][accession], and the number of the "diploid species" that stands for
  // those of the first source in the gene trees (-1: there are none).
  std::vector<std::vector<int>> fixed;
  int first;
  // Sources that the other alleles cannot come from, although they may have room (empty: none)
  std::vector<char> closed;
  Data() : first(-1) {}
  virtual ~Data() {}
  virtual std::unique_ptr<Compiled> compile(const Flat &T, const std::vector<int> &cap) = 0;
  virtual void forget() = 0;                       // clears the memory of states
  virtual double bytes() const = 0;                // its size
};

// ---- implementation for gene trees whose states need W words ----
template <int W>
class DataW : public Data {
 public:
  struct Key {
    // `sum` is the sum of the lineages at the nodes, each times a random number for the node. It
    // changes with them at almost no cost, and is only used to find a state quickly.
    u64 w[W], sub, sum;
    Key() : sub(0), sum(0) { std::memset(w, 0, sizeof(w)); }
    bool operator==(const Key &o) const { return sum == o.sum && sub == o.sub && !std::memcmp(w, o.w, sizeof(w)); }
  };
  // Where is a state in a list of states? (Open addressing: much faster than
  // std::unordered_map, and this is where most of the time is spent.) The table is used again and again:
  // clearing it took longer than filling it, so every slot tells in which use (`turn`) it was filled. So there
  // must never be two of them at the same time.
  class Index {
    struct Slot { u64 mark, turn; int at; };
    struct Table { std::vector<Slot> slot, old; u64 turn; Table() : turn(0) {} };
    static Table &table() { static Table t; return t; }
    const std::vector<Key> &key;
    Table &t;
    size_t size, used;
    static u64 mark(const Key &k) {
      u64 h = k.sum + k.sub * 0x9E3779B97F4A7C15ULL;
      h ^= h >> 32; h *= 0xBF58476D1CE4E5B9ULL;
      return h ^ (h >> 29);
    }
    void begin(size_t n) { size = n; t.turn++; if (t.slot.size() < n) t.slot.resize(n, Slot{0, 0, -1}); }
   public:
    static size_t size_for(size_t n) { size_t x = 64; while (x < 8 * n && x < 65536) x *= 2; return x; }
    Index(const std::vector<Key> &k, size_t n) : key(k), t(table()), size(0), used(0) { begin(size_for(n)); }
    // the position of k, or -1. Then the caller appends k to the list, puts its
    // position in here, and calls added().
    int &find(const Key &k) {
      const u64 m = mark(k);
      const size_t mask = size - 1;
      size_t h = m & mask;
      for (; t.slot[h].turn == t.turn; h = (h + 1) & mask) if (t.slot[h].mark == m && key[t.slot[h].at] == k) return t.slot[h].at;
      t.slot[h] = Slot{m, t.turn, -1};
      return t.slot[h].at;
    }
    void added() {
      if (++used * 2 <= size) return;
      t.old.clear();
      for (size_t i = 0; i < size; i++) if (t.slot[i].turn == t.turn) t.old.push_back(t.slot[i]);
      begin(2 * size);
      const size_t mask = size - 1;
      for (size_t i = 0; i < t.old.size(); i++) {
        size_t h = t.old[i].mark & mask;
        while (t.slot[h].turn == t.turn) h = (h + 1) & mask;
        t.slot[h] = Slot{t.old[i].mark, t.turn, t.old[i].at};
      }
    }
  };

  struct Field { int word, shift; u64 mask, random; };
  struct GeneTree {
    int ni, np, locus;                             // internal nodes (0 = root), alleles of the polyploid
    double weight, locus_weight;
    std::vector<int> parent;                       // of the internal nodes
    std::vector<Field> field;
    u64 several[W];                                // bits that are set if a node has two or more lineages
    int at[W][64];                                 // bit -> node
    std::vector<Key> below;                        // fields of the internal nodes below a node
    std::vector<std::vector<int>> dip;             // diploid species -> parent nodes of its leaves
    std::vector<std::vector<int>> need;            // [node]: species with leaves below the node
    std::vector<int> ndip;                         // leaves per species
    std::vector<Id> leaf_id;                       // the same for species with the same leaves
    // alleles of the polyploid, grouped by the node that they are attached to
    std::vector<int> gnode, gsize, gacc;           // node, number of alleles, accession
    std::vector<int> npa;                          // alleles per accession
    std::vector<Field> gfield;                     // word is unused
    std::vector<u64> gbelow;                       // [node]: value of `sub` with all alleles below it
    std::vector<u64> gmask;                        // [node]: fields of `sub` that belong to it
    std::vector<int> allele_group;                 // allele -> group
    std::vector<std::vector<int>> kids;            // internal nodes below an internal node
    std::vector<int> order;                        // internal nodes, the root last
    int count(const Key &k, int p) const { return (int)((k.w[field[p].word] >> field[p].shift) & field[p].mask); }
    void add(Key &k, int p, int d) const { k.w[field[p].word] += (u64)(int64_t)d << field[p].shift; k.sum += (u64)(int64_t)d * field[p].random; }
    int alleles(u64 sub, int g) const { return (int)((sub >> gfield[g].shift) & gfield[g].mask); }
    int alleles(u64 sub) const { int n = 0; for (size_t g = 0; g < gsize.size(); g++) n += alleles(sub, (int)g); return n; }
  };
  struct Edge { int from, to; double w; };
  struct Join { int state, left, right; double w; };
  // The states of one species branch for one gene tree. They depend on the
  // topologies only, not on the branch lengths.
  struct Branch {
    int nb, maxm, work;                            // states 0 .. nb-1 can be at the bottom
    int lo;                                        // the lowest number of lineages at the bottom
    std::vector<int> m, off;                       // lineages of a state; its place in the work array
    std::vector<Key> key;
    std::vector<double> init;                      // bottom probabilities, for a leaf
    std::vector<Join> joins;                       // bottom states from the top states of the two branches below
    std::vector<Edge> edges;                       // coalescences, by falling number of lineages (none above the root)
    std::vector<double> top;                       // probabilities at the top, at the reference length
    std::vector<char> keep;                        // top states that are used further up
    // only for the branch above the root, which has no end: probability that a
    // state leads to the gene tree, in units of exp(unit)
    std::vector<double> end;
    double unit;
    u64 number;                                    // no two branches have the same
    // The work array has one number for every state and number of lineages at the bottom that can lead to it,
    // first(s) .. maxm. The number for m lineages is at(s, m).
    int first(size_t s) const { return std::max(m[s], lo); }
    int at(size_t s, int from) const { return off[s] + from - first(s); }
    int length(size_t s) const { return maxm - first(s) + 1; }
    void place() {
      lo = maxm; work = 0;
      for (int i = 0; i < nb; i++) lo = std::min(lo, m[i]);
      off.resize(m.size());
      for (size_t i = 0; i < m.size(); i++) { off[i] = work; work += length(i); }
    }
    static u64 next() { static u64 last = 0; return ++last; }
    Branch() : nb(0), maxm(0), work(0), lo(0), unit(0), number(next()) {}
    void clear() {
      nb = maxm = work = lo = 0; unit = 0;
      m.clear(); off.clear(); key.clear(); init.clear(); joins.clear(); edges.clear(); top.clear(); keep.clear(); end.clear();
    }
    size_t bytes() const {
      return m.capacity() * (sizeof(int) * 2 + sizeof(Key) + sizeof(double) + 1) + init.capacity() * sizeof(double) +
        joins.capacity() * sizeof(Join) + edges.capacity() * sizeof(Edge) + end.capacity() * sizeof(double);
    }
  };
  typedef std::shared_ptr<Branch> BranchPtr;

  std::vector<GeneTree> trees;
  std::vector<std::pair<int, int>> loci;           // first and last + 1 tree of a locus
  std::vector<std::unordered_map<Id, BranchPtr, IdHash>> memo;
  size_t stored;
  // Probabilities at the top of a branch, for the calculation of the likelihood
  // alone. After a small change of the species tree most of them are the same.
  struct Top { std::vector<double> up; double taken; };
  typedef std::shared_ptr<const Top> TopPtr;
  int taken_places(size_t k, int a) const { return k < fixed.size() && a < (int)fixed[k].size() ? fixed[k][a] : 0; }
  // Two generations: what was used lately, and what was used before. If there is too much of the
  // first, the second is forgotten.
  template <class K, class V, class H> struct Memory {
    std::unordered_map<K, V, H> young, old;
    double size, before;
    Memory() : size(0), before(0) {}
    template <class F> V find(const K &k, F bytes) {
      typename std::unordered_map<K, V, H>::const_iterator f = young.find(k);
      if (f != young.end()) return f->second;
      f = old.find(k);
      if (f == old.end()) return V();
      const V x = f->second;
      young[k] = x; size += bytes(x);
      return x;
    }
    void keep(const K &k, const V &x, double bytes, double most) {
      if (size > most / 2) { old.swap(young); young.clear(); before = size; size = 0; }
      young[k] = x; size += bytes;
    }
    void clear() { young.clear(); old.clear(); size = before = 0; }
  };
  struct Content : public Store {
    Memory<Id, BranchPtr, IdHash> branches;
    Memory<u64, TopPtr, std::hash<u64>> tops;
    double bytes() const { return branches.size + branches.before + tops.size + tops.before; }
  };
  std::shared_ptr<Content> store;
  bool lasting;                                    // is it used by others, too?
  static double bytes_of(const TopPtr &x) { return (double)(x->up.size() * sizeof(double) + 100); }
  static double bytes_of(const BranchPtr &x) { return (double)x->bytes() + 200; }
  TopPtr known(u64 key) { return store->tops.find(key, [](const TopPtr &x) { return bytes_of(x); }); }
  void keep(u64 key, const TopPtr &x) { store->tops.keep(key, x, bytes_of(x), set.memory / 2); }
  // (Nothing else tells the entries apart, so different ones must not get the same number. For the
  // same x, this never happens; otherwise it is as rare as for random numbers.)
  static u64 mix(u64 h, u64 x) { return Id::scramble(h * 0xD6E8FEB86659FD93ULL + Id::scramble(x + 0x9E3779B97F4A7C15ULL)); }
  static u64 mix(u64 h, double x) { u64 y; std::memcpy(&y, &x, sizeof(y)); return mix(h, y); }

  DataW(const std::vector<RawTree> &raw, int ndip, const Settings &s, StorePtr *shared) : stored(0), lasting(shared != 0) {
    set = s;
    if (shared && raw.size() != 1) throw std::runtime_error("a store belongs to one gene tree");
    if (shared && !*shared) shared->reset(new Content());
    store = shared ? std::static_pointer_cast<Content>(*shared) : std::make_shared<Content>();
    for (size_t i = 0; i < raw.size(); i++) {
      trees.push_back(convert(raw[i], ndip));
      if (!i || raw[i].locus != raw[i - 1].locus) loci.push_back(std::make_pair((int)i, (int)i + 1)); else loci.back().second = (int)i + 1;
    }
    memo.resize(trees.size());
  }
  double bytes() const { return (double)stored; }
  void forget() { for (size_t i = 0; i < memo.size(); i++) memo[i].clear(); stored = 0; if (!lasting) store->tops.clear(); }

  static GeneTree convert(const RawTree &r, int ndip) {
    GeneTree g;
    const int n = (int)r.group.size(), m = (int)r.parent.size();
    g.ni = m - n; g.locus = r.locus; g.weight = r.weight; g.locus_weight = r.locus_weight;
    std::vector<int> kids(g.ni, 0);
    g.parent.assign(g.ni, -1);
    for (int v = 0; v < m; v++) if (r.parent[v] >= 0) { kids[r.parent[v] - n]++; if (v >= n) g.parent[v - n] = r.parent[v] - n; }
    g.kids.assign(g.ni, std::vector<int>());
    for (int p = 0; p < g.ni; p++) if (g.parent[p] >= 0) g.kids[g.parent[p]].push_back(p); else g.order.push_back(p);
    for (size_t i = 0; i < g.order.size(); i++) for (size_t j = 0; j < g.kids[g.order[i]].size(); j++) g.order.push_back(g.kids[g.order[i]][j]);
    std::reverse(g.order.begin(), g.order.end());
    int word = 0, shift = 0;
    for (int w = 0; w < W; w++) { g.several[w] = 0; std::fill(g.at[w], g.at[w] + 64, 0); }
    for (int p = 0; p < g.ni; p++) {
      int b = 1;
      while ((1 << b) <= kids[p]) b++;
      if (shift + b > 64) { word++; shift = 0; }
      if (word >= W) throw std::runtime_error("a gene tree is too large");
      g.field.push_back(Field{word, shift, (u64(1) << b) - 1, Id::scramble((u64)p + 0x9E3779B97F4A7C15ULL)});
      for (int i = 1; i < b; i++) g.several[word] |= u64(1) << (shift + i);
      std::fill(g.at[word] + shift, g.at[word] + shift + b, p);
      shift += b;
    }
    g.below.assign(g.ni, Key());
    g.need.assign(g.ni, std::vector<int>());
    g.dip.assign(ndip, std::vector<int>());
    g.ndip.assign(ndip, 0);
    for (int p = 0; p < g.ni; p++) for (int q = g.parent[p]; q >= 0; q = g.parent[q]) {
      g.below[q].w[g.field[p].word] |= g.field[p].mask << g.field[p].shift;
    }
    std::map<std::pair<int, int>, int> pol, gid;   // (node, accession) -> alleles, group
    g.np = 0;
    for (int l = 0; l < n; l++) {
      const int p = r.parent[l] - n;
      if (r.group[l] >= 0) {
        g.dip[r.group[l]].push_back(p); g.ndip[r.group[l]]++;
        for (int q = p; q >= 0; q = g.parent[q]) g.need[q].push_back(r.group[l]);
      } else {
        const int a = -1 - r.group[l];
        pol[std::make_pair(p, a)]++; g.np++;
        if ((int)g.npa.size() <= a) g.npa.resize(a + 1, 0);
        g.npa[a]++;
      }
    }
    g.leaf_id.assign(ndip, Id());
    for (int s = 0; s < ndip; s++) {               // (leaves of the same node are interchangeable)
      std::sort(g.dip[s].begin(), g.dip[s].end());
      for (size_t i = 0; i < g.dip[s].size(); i++) g.leaf_id[s].add((u64)g.dip[s][i] + 1);
    }
    for (int p = 0; p < g.ni; p++) { std::sort(g.need[p].begin(), g.need[p].end()); g.need[p].erase(std::unique(g.need[p].begin(), g.need[p].end()), g.need[p].end()); }
    int bits = 0;
    for (std::map<std::pair<int, int>, int>::const_iterator q = pol.begin(); q != pol.end(); ++q) {
      int b = 1;
      while ((1 << b) <= q->second) b++;
      gid[q->first] = (int)g.gnode.size();
      g.gnode.push_back(q->first.first); g.gacc.push_back(q->first.second); g.gsize.push_back(q->second);
      g.gfield.push_back(Field{0, bits, (u64(1) << b) - 1, 0});
      bits += b;
    }
    if (bits > 64) throw std::runtime_error("too many alleles of the polyploid at a locus");
    g.gbelow.assign(g.ni, 0); g.gmask.assign(g.ni, 0);
    for (size_t j = 0; j < g.gnode.size(); j++) for (int q = g.gnode[j]; q >= 0; q = g.parent[q]) {
      g.gbelow[q] |= (u64)g.gsize[j] << g.gfield[j].shift;
      g.gmask[q] |= g.gfield[j].mask << g.gfield[j].shift;
    }
    for (int l = 0; l < n; l++) if (r.group[l] < 0) g.allele_group.push_back(gid[std::make_pair(r.parent[l] - n, -1 - r.group[l])]);
    return g;
  }

  // ---- states ----
  // Adds all states that can be reached by coalescence. `here`: leaves of every
  // diploid species that have entered below this branch.
  // f: probabilities of the bottom states. The coalescences are followed from
  // the states with most lineages to those with fewest.
  // `group`: states with the same alleles have the same number.
  void close(const GeneTree &g, Branch &b, const std::vector<char> &here, const std::vector<double> &f, std::vector<int> &group) {
    Scratch &S = scratch();
    b.maxm = 0;
    for (int i = 0; i < b.nb; i++) b.maxm = std::max(b.maxm, b.m[i]);
    if (b.maxm < 2) { b.place(); return; }
    Index idx(b.key, b.nb);
    std::vector<std::vector<int>> &level = S.level;
    if ((int)level.size() <= b.maxm) level.resize(b.maxm + 1);
    for (int m = 0; m <= b.maxm; m++) level[m].clear();
    for (int i = 0; i < b.nb; i++) {
      idx.find(b.key[i]) = i;
      idx.added();
      level[b.m[i]].push_back(i);
    }
    // nodes whose diploid leaves have all entered (2: not known yet)
    std::vector<char> &inside = S.inside;
    inside.assign(g.ni, 2);
    const auto all_here = [&](int p) {
      if (inside[p] == 2) { inside[p] = 1; for (size_t i = 0; i < g.need[p].size() && inside[p]; i++) inside[p] = here[g.need[p][i]]; }
      return inside[p] != 0;
    };
    std::vector<double> &way = S.way, &best = S.best;   // probability of all ways to a state
    way.assign(f.begin(), f.end());
    best.assign(groups(group), 0.0);
    for (int m = b.maxm; m >= 2; m--) {
     // ways that are much less probable than others with the same alleles and
     // number of lineages are not followed
     for (size_t a = 0; a < level[m].size(); a++) best[group[level[m][a]]] = 0;
     for (size_t a = 0; a < level[m].size(); a++) { double &x = best[group[level[m][a]]]; x = std::max(x, way[level[m][a]]); }
     double least = 0.1 * set.eps;
     if (set.cap && level[m].size() > set.cap) {
       std::vector<double> &w = S.w;
       w.resize(level[m].size());
       for (size_t a = 0; a < w.size(); a++) { const int i = level[m][a]; const double x = best[group[i]]; w[a] = x > 0 ? way[i] / x : 0; }
       least = std::max(least, least_worth(w, set.cap));
     }
     for (size_t a = 0; a < level[m].size(); a++) {
      const int i = level[m][a];
      if (set.eps > 0 && way[i] < least * best[group[i]]) continue;
      const Key k = b.key[i];
      for (int word = 0; word < W; word++) for (u64 more = k.w[word] & g.several[word]; more;) {
        const int p = g.at[word][__builtin_ctzll(more)];  // the next node with two or more lineages
        more &= ~(g.field[p].mask << g.field[p].shift);
        const int c = g.count(k, p);
        Key n = k;
        g.add(n, p, -1);
        if (c == 2 && all_here(p) && (k.sub & g.gmask[p]) == g.gbelow[p]) {
          bool done = true;                        // nothing is left below p: its lineage goes up to the parent
          for (int w = 0; w < W && done; w++) done = !(n.w[w] & g.below[p].w[w]);
          if (done) { g.add(n, p, -1); if (g.parent[p] >= 0) g.add(n, g.parent[p], 1); }
        }
        int &at = idx.find(n), j = at;
        if (j < 0) {
          at = j = (int)b.key.size();
          room(b.key.size());
          b.key.push_back(n); b.m.push_back(m - 1); way.push_back(0); group.push_back(group[i]); level[m - 1].push_back(j);
          idx.added();
        }
        const double w = c * (c - 1.0) / (m * (m - 1.0));
        b.edges.push_back(Edge{i, j, w});
        way[j] += w * way[i];
      }
     }
    }
    b.place();
  }
  // Above the root all lineages coalesce. How probable is it that they form the
  // gene tree? All orders of the coalescences are equally probable. Think of n
  // coalescences at random times between 0 and 1: `h` is the volume of all times
  // that are possible for the coalescences of a part of the gene tree, summed over
  // the resolutions of its polytomies. Two parts that have a and b coalescences
  // and then meet: h = h1 h2 / (a + b + 1).
  void finish(const GeneTree &g, Branch &b) const {
    std::vector<double> log_p(b.nb);
    std::vector<int> n(g.ni), part;                // coalescences in the part below a node, -1: it is complete
    std::vector<double> h(g.ni);
    b.unit = -1e300;
    b.work = b.nb;
    for (int s = 0; s < b.nb; s++) {
      const Key &k = b.key[s];
      b.off.push_back(s);
      b.maxm = std::max(b.maxm, b.m[s]);
      double scale = 0;                            // logarithm of what was taken out of h
      for (size_t i = 0; i < g.order.size(); i++) {
        const int p = g.order[i], c = g.count(k, p);
        int j = 0, sum = 0;
        part.clear();
        for (size_t q = 0; q < g.kids[p].size(); q++) if (n[g.kids[p][q]] >= 0) { part.push_back(g.kids[p][q]); j++; }
        const int r = c + j;
        if (r == 0) { n[p] = -1; h[p] = 1; continue; }   // it has gone up as one lineage (perhaps the root itself)
        for (int q = 0; q < j; q++) sum += n[part[q]];
        n[p] = sum + r - 1;
        if (r == 1) h[p] = j ? h[part[0]] : 1;
        else if (j == 0) { h[p] = 1; for (int x = 2; x <= c; x++) h[p] *= x / 2.0; }
        else if (r == 2) h[p] = h[part[0]] * (j == 2 ? h[part[1]] : 1) / n[p];
        else {                                     // a polytomy
          std::map<int, int> parts;
          if (c) parts[0] = c;
          double all = 1;
          for (int q = 0; q < j; q++) { parts[n[part[q]]]++; all *= h[part[q]]; if (all < 1e-100) { scale += std::log(all); all = 1; } }
          h[p] = all * resolutions(parts);
        }
        if (h[p] < 1e-100) { scale += std::log(h[p]); h[p] = 1; }
      }
      const int m = b.m[s];
      double x = std::log(h[g.order.back()]) + scale + (m - 1) * std::log(2.0);
      for (int i = 2; i <= m; i++) x -= std::log((double)i);
      log_p[s] = x;
      b.unit = std::max(b.unit, x);
    }
    for (int s = 0; s < b.nb; s++) b.end.push_back(std::exp(log_p[s] - b.unit));
  }
  static size_t groups(const std::vector<int> &group) { int n = 0; for (size_t i = 0; i < group.size(); i++) n = std::max(n, group[i] + 1); return (size_t)n; }
  void room(size_t n) const { if (n >= set.max_states) throw std::runtime_error("too many states"); }
  // Which states are worth following? For every state: its probability, divided by that of the best
  // state with the same alleles that is at least as close to the root of the gene tree.
  static const std::vector<double> &worth(const std::vector<int> &group, const std::vector<int> &m, const std::vector<double> &f) {
    static std::vector<double> best, w;
    const size_t n = f.size();
    size_t M = 0;
    for (size_t i = 0; i < n; i++) M = std::max(M, (size_t)m[i] + 1);
    best.assign(groups(group) * M, 0.0); w.resize(n);
    for (size_t i = 0; i < n; i++) { double &x = best[group[i] * M + m[i]]; x = std::max(x, f[i]); }
    for (size_t i = 1; i < best.size(); i++) if (i % M) best[i] = std::max(best[i], best[i - 1]);
    for (size_t i = 0; i < n; i++) { const double b = best[group[i] * M + m[i]]; w[i] = b > 0 ? f[i] / b : 0; }
    return w;
  }
  // The worth that a state needs so that not more than about `most` are followed. (With `cap`. The
  // probability becomes a little too small, but every tree has one, also a very bad one.)
  static double least_worth(const std::vector<double> &x, size_t most) {
    if (x.size() <= most) return 0;
    static std::vector<double> w;
    w.assign(x.begin(), x.end());
    std::nth_element(w.begin(), w.begin() + (w.size() - most), w.end());
    return std::min(1.0, w[w.size() - most]);
  }

  void unlikely(const Branch &b, const std::vector<double> &f, const std::vector<int> &group, std::vector<char> &keep) const {
    const int n = (int)f.size();
    keep.assign(n, 1);
    if (set.eps <= 0 || n < 2) return;
    const std::vector<double> &w = worth(group, b.m, f);
    const double least = std::max(set.eps, set.cap ? least_worth(w, set.cap) : 0.0);
    for (int i = 0; i < n; i++) keep[i] = w[i] >= least;
  }
  static void coalesce(const Branch &b, double *f) {
    for (size_t q = 0; q < b.edges.size(); q++) {
      const Edge &e = b.edges[q];
      const int c = b.length(e.from);
      const double *a = f + b.off[e.from];
      double *z = f + b.at(e.to, b.first(e.from));
      for (int i = 0; i < c; i++) z[i] += e.w * a[i];
    }
  }

  // Memory that build() uses again and again
  struct Scratch {
    Branch branch;
    std::vector<double> f, F, way, best, w;
    std::vector<int> group, ia, ic, na, nc, place;
    std::vector<std::pair<int, int>> ra, rc;
    std::vector<char> ok, inside;
    std::vector<std::vector<int>> level;
  };
  static Scratch &scratch() { static Scratch x; return x; }

  // `room`: places per accession, for a source
  BranchPtr build(const GeneTree &g, int tip, const std::vector<int> &room_, int need, const Branch *a, const Branch *c,
                  const std::vector<char> &here, double ref, bool last) {
    Scratch &S = scratch();
    // (The vectors grow in memory that is used again for the next branch. The finished branch is a copy with the
    // right size. With new memory for each of them, this took more time than the calculation.)
    Branch &b = S.branch;
    b.clear();
    std::vector<double> &f = S.f;
    std::vector<int> &group = S.group;             // see close()
    f.clear(); group.clear();
    if (tip >= 0) {
      Key k;
      for (size_t i = 0; i < g.dip[tip].size(); i++) g.add(k, g.dip[tip][i], 1);
      b.key.push_back(k); b.m.push_back(g.ndip[tip]); b.init.push_back(1);
      f = b.init;
      group.assign(1, 0);
    } else if (tip <= -2) {
      const int G = (int)g.gsize.size();
      std::vector<int> x(G, 0);
      Key base;                                    // alleles that must be here
      const std::vector<int> none, &own = first >= 0 ? g.dip[first - 2 - tip] : none;
      for (size_t i = 0; i < own.size(); i++) g.add(base, own[i], 1);
      for (;;) {                                   // all numbers of alleles from every group
        int n = 0;
        std::vector<int> na(g.npa.size(), 0);
        for (int i = 0; i < G; i++) { n += x[i]; na[g.gacc[i]] += x[i]; }
        double places = n >= need;
        if (share.empty()) for (size_t a = 0; a < na.size(); a++) places *= na[a] <= room_[a] ? falling(room_[a], na[a]) : 0;
        if (places > 0) {
          Key k = base;
          for (int i = 0; i < G; i++) if (x[i]) { k.sub |= (u64)x[i] << g.gfield[i].shift; g.add(k, g.gnode[i], x[i]); }
          room(b.key.size());
          group.push_back((int)b.key.size());
          b.key.push_back(k); b.m.push_back(n + (int)own.size()); b.init.push_back(places);
        }
        int i = 0;
        while (i < G && x[i] == g.gsize[i]) x[i++] = 0;
        if (i == G) break;
        x[i]++;
      }
      f = b.init;
    } else {
      std::vector<int> &ia = S.ia, &ic = S.ic;     // the states that are used, by alleles
      std::vector<std::pair<int, int>> &ra = S.ra, &rc = S.rc;
      by_alleles(*a, ia, ra); by_alleles(*c, ic, rc);
      if (set.cap) {                               // not more than 20 * cap pairs of states
        double pairs = 0;
        for (size_t i = 0; i < ra.size(); i++) for (size_t j = 0; j < rc.size(); j++) {
          if (!(g.alleles(a->key[ia[ra[i].first]].sub) + g.alleles(c->key[ic[rc[j].first]].sub) < need || !fit(g, a->key[ia[ra[i].first]].sub, c->key[ic[rc[j].first]].sub))) {
            pairs += (double)(ra[i].second - ra[i].first) * (rc[j].second - rc[j].first);
          }
        }
        if (pairs > 20.0 * set.cap) {
          const double part = std::sqrt(20.0 * set.cap / pairs);
          fewer(*a, ia, ra, part); fewer(*c, ic, rc, part);
        }
      }
      std::vector<int> &na = S.na, &nc = S.nc;
      na.clear(); nc.clear();
      for (size_t i = 0; i < ra.size(); i++) na.push_back(g.alleles(a->key[ia[ra[i].first]].sub));
      for (size_t i = 0; i < rc.size(); i++) nc.push_back(g.alleles(c->key[ic[rc[i].first]].sub));
      Index idx(b.key, std::min(ia.size() * ic.size(), ia.size() + ic.size()));
      std::unordered_map<u64, int> number;         // alleles -> number of the group
      for (size_t i = 0; i < ra.size(); i++) for (size_t j = 0; j < rc.size(); j++) {
        if (na[i] + nc[j] < need || na[i] + nc[j] > g.np) continue;
        const u64 sa = a->key[ia[ra[i].first]].sub, sc = c->key[ic[rc[j].first]].sub;
        double ways = 1;
        for (size_t q = 0; q < g.gsize.size() && ways > 0; q++) {
          const int x = g.alleles(sa, (int)q), y = g.alleles(sc, (int)q);
          if (x + y > g.gsize[q]) ways = 0; else if (x && y) ways *= choose(x + y, x);
        }
        if (ways == 0) continue;
        const int now = number.insert(std::make_pair(sa + sc, (int)number.size())).first->second;
        for (int p = ra[i].first; p < ra[i].second; p++) for (int r = rc[j].first; r < rc[j].second; r++) {
          const Key &ka = a->key[ia[p]], &kc = c->key[ic[r]];
          Key k;
          k.sub = sa + sc; k.sum = ka.sum + kc.sum;
          for (int w = 0; w < W; w++) k.w[w] = ka.w[w] + kc.w[w];
          int &at = idx.find(k), s = at;
          if (s < 0) {
            at = s = (int)b.key.size();
            room(b.key.size());
            b.key.push_back(k); b.m.push_back(a->m[ia[p]] + c->m[ic[r]]); f.push_back(0); group.push_back(now);
            idx.added();
          }
          f[s] += ways * a->top[ia[p]] * c->top[ic[r]];
          b.joins.push_back(Join{s, ia[p], ic[r], ways});
        }
      }
      std::vector<char> &ok = S.ok;
      unlikely(b, f, group, ok);
      std::vector<int> &place = S.place;
      place.assign(ok.size(), -1);
      int q = 0;
      for (size_t i = 0; i < ok.size(); i++) if (ok[i]) { place[i] = q; b.key[q] = b.key[i]; b.m[q] = b.m[i]; f[q] = f[i]; group[q] = group[i]; q++; }
      b.key.resize(q); b.m.resize(q); f.resize(q); group.resize(q);
      size_t z = 0;
      for (size_t i = 0; i < b.joins.size(); i++) if (place[b.joins[i].state] >= 0) { b.joins[z] = b.joins[i]; b.joins[z].state = place[b.joins[i].state]; z++; }
      b.joins.resize(z);
    }
    b.nb = (int)b.key.size();
    if (last) {
      finish(g, b);
      b.keep.assign(b.nb, 1);
      return copy(b);
    }
    close(g, b, here, f, group);
    std::vector<double> &F = S.F;
    F.assign(b.work, 0.0);
    for (int i = 0; i < b.nb; i++) F[b.off[i]] = f[i];
    coalesce(b, F.data());
    const DeathPtr table = death_table(b.maxm, ref);
    const Death &d = *table;
    b.top.assign(b.m.size(), 0.0);
    for (size_t i = 0; i < b.m.size(); i++) for (int m = b.first(i), j = b.off[i]; m <= b.maxm; m++) b.top[i] += d.at(m, b.m[i]) * F[j++];
    unlikely(b, b.top, group, b.keep);
    rescale(b.top);
    return copy(b);
  }
  static BranchPtr copy(const Branch &b) { const BranchPtr x = std::make_shared<Branch>(b); x->number = Branch::next(); return x; }
  // Keeps very small numbers away from the smallest that the computer knows.
  // Returns the factor that was taken out.
  static double rescale(std::vector<double> &x) {
    double most = 0;
    for (size_t i = 0; i < x.size(); i++) most = std::max(most, x[i]);
    if (!(most > 0) || most > 1e-50) return 1;
    for (size_t i = 0; i < x.size(); i++) x[i] /= most;
    return most;
  }
  // Do these numbers of alleles belong to different alleles?
  static bool fit(const GeneTree &g, u64 x, u64 y) {
    if (x && y) for (size_t q = 0; q < g.gsize.size(); q++) if (g.alleles(x, (int)q) + g.alleles(y, (int)q) > g.gsize[q]) return false;
    return true;
  }
  static void fewer(const Branch &b, std::vector<int> &idx, std::vector<std::pair<int, int>> &runs, double part) {
    std::vector<int> m(idx.size()), group(idx.size());
    std::vector<double> f(idx.size());
    for (size_t i = 0; i < runs.size(); i++) for (int j = runs[i].first; j < runs[i].second; j++) group[j] = (int)i;   // (the runs have different alleles)
    for (size_t i = 0; i < idx.size(); i++) { m[i] = b.m[idx[i]]; f[i] = b.top[idx[i]]; }
    const std::vector<double> &w = worth(group, m, f);
    const double least = least_worth(w, (size_t)std::max(1.0, idx.size() * part));
    size_t n = 0;
    for (size_t i = 0; i < idx.size(); i++) if (w[i] >= least) idx[n++] = idx[i];
    idx.resize(n);
    divide(b, idx, runs);
  }
  static void divide(const Branch &b, const std::vector<int> &idx, std::vector<std::pair<int, int>> &runs) {
    runs.clear();
    for (size_t i = 0; i < idx.size(); i++) {
      if (!i || b.key[idx[i]].sub != b.key[idx[i - 1]].sub) runs.push_back(std::make_pair((int)i, (int)i + 1)); else runs.back().second = (int)i + 1;
    }
  }
  static void by_alleles(const Branch &b, std::vector<int> &idx, std::vector<std::pair<int, int>> &runs) {
    idx.clear();
    for (size_t i = 0; i < b.key.size(); i++) if (b.keep[i]) idx.push_back((int)i);
    std::stable_sort(idx.begin(), idx.end(), [&b](int x, int y) { return b.key[x].sub < b.key[y].sub; });
    divide(b, idx, runs);
  }

  // ---- a species tree ----
  class CompiledW : public Compiled {
   public:
    DataW *D;
    Flat T;
    std::vector<int> cap;
    int total;
    std::vector<int> maxm;
    std::vector<std::vector<BranchPtr>> b;         // [tree][branch]
    std::vector<std::vector<double>> F, up, back;  // work space, per branch
    std::vector<DeathPtr> death;
    std::vector<double> factor;                    // taken out of `up`, per branch
    double taken;                                  // logarithm of all factors of the present tree
    bool trimmed;                                  // made by trim()
    std::vector<double> t_now;                     // the present lengths
    // The two branches below a node, in the order that the states of its branch use (see Content)
    std::vector<std::vector<char>> turned;         // [tree][branch]
    int first_of(size_t i, int v) const { return turned[i][v] ? T.right[v] : T.left[v]; }
    int second_of(size_t i, int v) const { return turned[i][v] ? T.left[v] : T.right[v]; }

    CompiledW(DataW *D_, const Flat &T_, const std::vector<int> &cap_) : D(D_), T(T_), cap(cap_), total(0), taken(0), trimmed(false) {
      const int V = T.size();
      for (size_t i = 0; i < cap.size(); i++) total += cap[i];
      maxm.assign(V, 0);
      b.resize(D->trees.size());
      if (D->stored > D->set.memory) D->forget();
      const bool memory = D->set.ref != 0;
      turned.assign(D->trees.size(), std::vector<char>(V, 0));
      std::vector<Id> content(V);
      std::vector<double> ref(V, D->set.ref);
      std::vector<char> steps(V, 0);
      std::vector<Id> name(V);                        // of the subtree with the steps of all its branches: equal names mean equal subtrees
      std::vector<int> sources(V, 0);                 // inside the subtree
      for (int v = 0; v < V; v++) sources[v] = T.tip[v] == -1 ? sources[T.left[v]] + sources[T.right[v]] : T.tip[v] <= -2;
      if (D->set.ref == 0) for (int v = 0; v < V; v++) ref[v] = std::max(0.02, 0.5 * std::min(T.length[v], 2.0));
      if (D->set.ref < 0) for (int v = 0; v < V; v++) {
        int k = 0;
        if (T.length[v] <= 0.02 && v < V - 1) {       // very short: up to 0.002, 0.02
          k = T.length[v] <= 0.002 ? 7 : 6;
          ref[v] = k == 7 ? 0.0002 : 0.002;
        } else if (D->set.ref > -2) {                 // up to 0.1, 0.2, 0.4, 0.8, 1.6, longer
          while (k < 5 && T.length[v] > 0.1 * (1 << k)) k++;
          if (v == V - 1) k = 5;
          ref[v] = 0.025 * (1 << k);                  // half the lower end of the step
        } else {                                      // up to 0.2, 0.8, longer
          while (k < 2 && T.length[v] > 0.2 * (1 << 2 * k)) k++;
          if (v == V - 1) k = 2;
          ref[v] = 0.025 * (1 << 2 * k);
        }
        steps[v] = (char)k;
      }
      if (memory) for (int v = 0; v < V; v++) {
        Id &x = name[v];
        if (T.tip[v] == -1) { const Id &l = name[T.left[v]], &r = name[T.right[v]]; x.add(l.a); x.add(l.b); x.add(r.a); x.add(r.b); }
        else x = T.kind[v];
        x.add(steps[v]);
      }
      for (size_t i = 0; i < D->trees.size(); i++) {
        const GeneTree &g = D->trees[i];
        const int A = (int)g.npa.size();
        std::vector<std::vector<int>> room(cap.size(), std::vector<int>(A, 0));
        std::vector<int> inside((size_t)V * A, 0);
        for (size_t k = 0; k < cap.size(); k++) for (int a = 0; a < A; a++) room[k][a] = k < D->closed.size() && D->closed[k] ? 0 : cap[k] - D->taken_places(k, a);
        for (int v = 0; v < V; v++) for (int a = 0; a < A; a++) {
          inside[v * A + a] = T.tip[v] <= -2 ? room[-2 - T.tip[v]][a] : T.tip[v] >= 0 ? 0 : inside[T.left[v] * A + a] + inside[T.right[v] * A + a];
        }
        if (D->share.empty()) for (int a = 0; a < A; a++) if (g.npa[a] > inside[(V - 1) * A + a]) throw std::runtime_error("more alleles of the polyploid than genomes");
        const std::vector<int> no_room;
        b[i].resize(V);
        std::vector<char> here;
        for (int v = 0; v < V; v++) {
          int need = 0;                                               // the other sources have no room for more
          if (D->share.empty()) for (size_t a = 0; a < g.npa.size(); a++) need += std::max(0, g.npa[a] - (inside[(V - 1) * A + a] - inside[v * A + a]));
          else if (sources[v] == sources[V - 1]) need = g.np;         // all alleles must be somewhere
          Id id;
          const bool stored = memory && D->lasting && !sources[v];
          if (stored) {
            Id &x = content[v];
            if (T.tip[v] >= 0) x = g.leaf_id[T.tip[v]];
            else {
              const int l = T.left[v], r = T.right[v];
              turned[i][v] = content[r] < content[l];
              const Id &y = content[first_of(i, v)], &z = content[second_of(i, v)];
              x.add(y.a); x.add(y.b); x.add(z.a); x.add(z.b);
            }
            x.add(v == V - 1 ? 1000 : '0' + steps[v]);
            b[i][v] = D->store->branches.find(x, [](const BranchPtr &y) { return bytes_of(y); });
          } else if (memory) {
            id = name[v];
            id.add(need);
            typename std::unordered_map<Id, BranchPtr, IdHash>::iterator f = D->memo[i].find(id);
            if (f != D->memo[i].end()) b[i][v] = f->second;
          }
          if (!b[i][v]) {
            here.assign(g.dip.size(), 0);                             // (the nodes of a subtree are side by side, its root last)
            for (int w = v, first_ = v; w >= first_; w--) {
              if (T.tip[w] >= 0) here[T.tip[w]] = 1;
              else if (T.tip[w] <= -2) { if (D->first >= 0) here[D->first - 2 - T.tip[w]] = 1; }
              else first_ -= 2;                                       // (every inner node has two more nodes below it)
            }
            b[i][v] = D->build(g, T.tip[v], T.tip[v] <= -2 ? room[-2 - T.tip[v]] : no_room, need,
                               T.tip[v] == -1 ? b[i][first_of(i, v)].get() : 0, T.tip[v] == -1 ? b[i][second_of(i, v)].get() : 0, here, ref[v], v == V - 1);
            if (stored) D->store->branches.keep(content[v], b[i][v], bytes_of(b[i][v]), D->set.memory / 2);
            else if (memory) { D->memo[i][id] = b[i][v]; D->stored += b[i][v]->bytes(); }
          }
          maxm[v] = std::max(maxm[v], b[i][v]->maxm);
        }
      }
      for (int v = 0; v < V - 1; v++) if (maxm[v] >= 2) free.push_back(v);
      F.resize(V); up.resize(V); back.resize(V); death.resize(V); factor.assign(V, 1.0);
    }

    // weight of a bottom state of a leaf
    std::vector<u64> only;                         // for part(): the alleles of every source
    double entry(size_t i, int v, int s) const {
      const Branch &x = *b[i][v];
      if (!only.empty() && T.tip[v] <= -2 && x.key[s].sub != only[-2 - T.tip[v]]) return 0;
      if (D->share.empty() || T.tip[v] > -2) return x.init[s];
      return x.init[s] * std::pow(D->share[-2 - T.tip[v]], D->trees[i].alleles(x.key[s].sub));
    }
    // ways to place all alleles, divided by those for the alleles with a source
    double places(size_t i) const {
      const std::vector<int> &n = D->trees[i].npa;
      double x = 1;
      size_t A = n.size();
      for (size_t k = 0; k < D->fixed.size(); k++) A = std::max(A, D->fixed[k].size());
      for (size_t a = 0; a < A; a++) {
        int all = a < n.size() ? n[a] : 0;
        for (size_t k = 0; k < D->fixed.size() && k < cap.size(); k++) {
          const int f = D->taken_places(k, (int)a);
          all += f;
          if (D->share.empty()) x /= falling(cap[k], f); else x /= std::pow(D->share[k], f);
        }
        if (D->share.empty()) x *= falling(total, all);
      }
      return x;
    }
    void lengths(const std::vector<double> &t) { t_now = t; for (int v = 0; v < T.size(); v++) death[v] = death_table(maxm[v], v == T.size() - 1 ? 1e9 : t[v]); }
    // probability of tree i, without the factor exp(taken)
    double forward(size_t i) {
      const int V = T.size();
      taken = 0;
      for (int v = 0; v < V; v++) {
        const Branch &x = *b[i][v];
        F[v].assign(x.work, 0.0);
        up[v].assign(x.m.size(), 0.0);
        if (T.tip[v] != -1) for (int s = 0; s < x.nb; s++) F[v][x.off[s]] = entry(i, v, s);
        else for (size_t q = 0; q < x.joins.size(); q++) {
          const Join &j = x.joins[q];
          F[v][x.off[j.state]] += j.w * up[first_of(i, v)][j.left] * up[second_of(i, v)][j.right];
        }
        if (v == V - 1) {
          double P = 0;
          for (int s = 0; s < x.nb; s++) P += up[v][s] = F[v][s] * x.end[s];
          taken += x.unit;
          return P / places(i);
        }
        coalesce(x, F[v].data());
        for (size_t s = 0; s < x.m.size(); s++) {
          const int k = x.m[s];
          double y = 0;
          for (int m = x.first(s), j = x.off[s]; m <= x.maxm; m++) y += death[v]->at(m, k) * F[v][j++];
          up[v][s] = y;
        }
        factor[v] = rescale(up[v]);
        if (factor[v] != 1) taken += std::log(factor[v]);
      }
      return 0;                                    // (there is always a root)
    }
    // the same without the work space that backward() needs
    double forward_only(size_t i) {
      const int V = T.size();
      std::vector<TopPtr> top(V);
      std::vector<u64> key(V);
      std::vector<double> f;
      taken = 0;
      for (int v = 0; v < V; v++) {
        const Branch &x = *b[i][v];
        u64 h = mix(x.number, v == V - 1 ? 0.0 : t_now[v]);
        if (T.tip[v] == -1) h = mix(mix(h, key[first_of(i, v)]), key[second_of(i, v)]);
        else if (T.tip[v] <= -2 && !D->share.empty()) h = mix(h, D->share[-2 - T.tip[v]]);
        key[v] = h;
        top[v] = D->known(h);
        if (top[v]) continue;
        f.assign(x.work, 0.0);
        if (T.tip[v] != -1) for (int s = 0; s < x.nb; s++) f[x.off[s]] = entry(i, v, s);
        else {
          const std::vector<double> &l = top[first_of(i, v)]->up, &r = top[second_of(i, v)]->up;
          for (size_t q = 0; q < x.joins.size(); q++) { const Join &j = x.joins[q]; f[x.off[j.state]] += j.w * l[j.left] * r[j.right]; }
        }
        const std::shared_ptr<Top> n(new Top());
        n->taken = T.tip[v] == -1 ? top[T.left[v]]->taken + top[T.right[v]]->taken : 0;
        if (v == V - 1) {
          double P = 0;
          for (int s = 0; s < x.nb; s++) P += f[s] * x.end[s];
          n->up.assign(1, P);
          n->taken += x.unit;
        } else {
          coalesce(x, f.data());
          n->up.resize(x.m.size());
          for (size_t s = 0; s < x.m.size(); s++) {
            const int k = x.m[s];
            double y = 0;
            for (int m = x.first(s), j = x.off[s]; m <= x.maxm; m++) y += death[v]->at(m, k) * f[j++];
            n->up[s] = y;
          }
          const double c = rescale(n->up);
          if (c != 1) n->taken += std::log(c);
        }
        top[v] = n;
        D->keep(h, n);
      }
      taken = top[V - 1]->taken;
      return top[V - 1]->up[0] / places(i);
    }
    // derivatives of the probability of tree i; `post`: posterior of the alleles (not normalised)
    // `mass`: probability of all histories that contain a state
    void backward(size_t i, std::vector<double> *grad, std::vector<double> *post, std::vector<std::vector<double>> *mass = 0) {
      const int V = T.size();
      const GeneTree &g = D->trees[i];
      const double norm = places(i);
      std::vector<double> w;
      for (int v = 0; v < V; v++) back[v].assign(b[i][v]->m.size(), 0.0);
      for (int v = V - 1; v >= 0; v--) {
        const Branch &x = *b[i][v];
        if (v < V - 1 && factor[v] != 1) for (size_t s = 0; s < x.m.size(); s++) back[v][s] /= factor[v];
        if (grad && v < V - 1) {
          double sum = 0;
          for (size_t s = 0; s < x.m.size(); s++) if (back[v][s] != 0) {
            const int k = x.m[s];
            double y = 0;
            for (int m = x.first(s), j = x.off[s]; m <= x.maxm; m++) y += death[v]->slope(m, k) * F[v][j++];
            sum += y * back[v][s];
          }
          (*grad)[v] += sum;
        }
        if (!mass && (T.tip[v] >= 0 || (T.tip[v] <= -2 && !post))) continue;
        w.assign(x.work, 0.0);
        if (v == V - 1) for (int s = 0; s < x.nb; s++) w[s] = x.end[s] / norm;
        else for (size_t s = 0; s < x.m.size(); s++) {
          const int k = x.m[s];
          for (int m = x.first(s), j = x.off[s]; m <= x.maxm; m++) w[j++] = death[v]->at(m, k) * back[v][s];
        }
        for (size_t q = x.edges.size(); q-- > 0;) {
          const Edge &e = x.edges[q];
          const int c = x.length(e.from);
          double *a = w.data() + x.off[e.from];
          const double *z = w.data() + x.at(e.to, x.first(e.from));
          for (int n = 0; n < c; n++) a[n] += e.w * z[n];
        }
        if (mass) for (size_t s = 0; s < x.m.size(); s++) {
          double y = 0;
          for (int n = x.off[s]; n < (v == V - 1 ? x.off[s] + 1 : x.off[s] + x.length(s)); n++) y += F[v][n] * w[n];
          (*mass)[v][s] = y;
        }
        if (T.tip[v] == -1) for (size_t q = 0; q < x.joins.size(); q++) {
          const Join &j = x.joins[q];
          const double y = j.w * w[x.off[j.state]];
          back[first_of(i, v)][j.left] += y * up[second_of(i, v)][j.right];
          back[second_of(i, v)][j.right] += y * up[first_of(i, v)][j.left];
        } else if (post && T.tip[v] <= -2) for (int s = 0; s < x.nb; s++) {
          // (the joins have counted the choices of alleles with these numbers)
          const double y = entry(i, v, s) * w[x.off[s]];
          for (int a = 0; a < g.np; a++) {
            const int q = g.allele_group[a];
            (*post)[a * cap.size() + (-2 - T.tip[v])] += y * g.alleles(x.key[s].sub, q) / g.gsize[q];
          }
        }
      }
    }

    double eval(const std::vector<double> &t, std::vector<double> *locus, std::vector<double> *grad) {
      lengths(t);
      if (locus) locus->assign(D->loci.size(), 0.0);
      if (grad) grad->assign(T.size(), 0.0);
      double sum = 0;
      std::vector<double> g;
      for (size_t l = 0; l < D->loci.size(); l++) {
        double P = 0, unit = 0;                      // P and g are in units of exp(unit)
        g.assign(T.size(), 0.0);
        std::vector<double> one;
        for (int i = D->loci[l].first; i < D->loci[l].second; i++) {
          const double p = grad || trimmed ? forward(i) : forward_only(i);
          if (!(p > 0)) continue;
          if (P == 0) unit = taken;
          if (taken > unit) { const double f = std::exp(unit - taken); P *= f; for (size_t v = 0; v < g.size(); v++) g[v] *= f; unit = taken; }
          const double w = D->trees[i].weight * std::exp(taken - unit);
          P += w * p;
          if (grad) { one.assign(T.size(), 0.0); backward(i, &one, 0); for (size_t v = 0; v < g.size(); v++) g[v] += w * one[v]; }
        }
        const double x = P > 0 ? std::log(P) + unit : -1e4;
        if (locus) (*locus)[l] = x;
        const double lw = D->trees[D->loci[l].first].locus_weight;
        if (grad && P > 0) for (size_t v = 0; v < g.size(); v++) (*grad)[v] += lw * g[v] / P;
        sum += lw * x;
      }
      return sum;
    }
    double size() const { double n = 0; for (size_t i = 0; i < b.size(); i++) for (size_t v = 0; v < b[i].size(); v++) n += (double)b[i][v]->m.size(); return n; }
    double part(const std::vector<double> &t, size_t i, const std::vector<int> &z) {
      const GeneTree &g = D->trees[i];
      const size_t G = g.gsize.size();
      std::vector<std::vector<int>> n(cap.size(), std::vector<int>(G, 0));
      for (int a = 0; a < g.np; a++) n[z[a]][g.allele_group[a]]++;
      double same = 1;                               // equal alleles: assignments with the same numbers
      for (size_t q = 0; q < G; q++) { int rest = g.gsize[q]; for (size_t k = 0; k < n.size(); k++) { same *= choose(rest, n[k][q]); rest -= n[k][q]; } }
      only.assign(cap.size(), 0);
      for (size_t k = 0; k < n.size(); k++) for (size_t q = 0; q < G; q++) only[k] |= (u64)n[k][q] << g.gfield[q].shift;
      lengths(t);
      const double P = forward(i);
      only.clear();
      return P > 0 ? std::log(P / same) + taken : -1e4;
    }
    // Backwards through the states, from the root to the leaves
    void draw(const std::vector<double> &t, std::vector<std::vector<int>> &z, double (*uniform)()) {
      lengths(t);
      z.assign(b.size(), std::vector<int>());
      // keeps one of the offered numbers, with a probability in proportion to its weight
      struct Pick {
        double sum; int at; double (*u)();
        explicit Pick(double (*u_)()) : sum(0), at(-1), u(u_) {}
        void offer(int i, double w) { if (w > 0) { sum += w; if (at < 0 || u() * sum < w) at = i; } }
      };
      for (size_t i = 0; i < b.size(); i++) {
        const GeneTree &g = D->trees[i];
        const int V = T.size();
        z[i].assign(g.np, -1);
        if (!(forward(i) > 0)) throw std::runtime_error("a gene tree is impossible on this species tree");
        std::vector<int> state(V, -1);
        std::vector<std::vector<int>> left(g.gsize.size());        // alleles that have no source yet
        for (int a = 0; a < g.np; a++) left[g.allele_group[a]].push_back(a);
        { Pick p(uniform); for (int s = 0; s < b[i][V - 1]->nb; s++) p.offer(s, up[V - 1][s]); state[V - 1] = p.at; }
        for (int v = V - 1; v >= 0; v--) {
          const Branch &x = *b[i][v];
          int s = state[v];
          if (T.tip[v] >= 0) continue;
          // how many lineages were there at the bottom of the branch?
          const int k = x.m[s];
          Pick pm(uniform);
          if (v < V - 1) for (int m = x.first(s); m <= x.maxm; m++) pm.offer(m, death[v]->at(m, k) * F[v][x.at(s, m)]);
          const int m = v < V - 1 ? pm.at : k;
          // back through the coalescences (the edges are sorted by falling number of lineages)
          size_t q = x.edges.size();
          while (x.m[s] < m) {
            const int from = x.m[s] + 1;
            while (q > 0 && x.m[x.edges[q - 1].from] < from) q--;
            Pick p(uniform);
            for (; q > 0 && x.m[x.edges[q - 1].from] == from; q--) {
              const Edge &e = x.edges[q - 1];
              if (e.to == s) p.offer(e.from, e.w * F[v][x.at(e.from, m)]);
            }
            if (p.at < 0) throw std::runtime_error("no history of a gene tree was found");
            s = p.at;
          }
          if (T.tip[v] == -1) {
            Pick p(uniform);
            for (size_t j = 0; j < x.joins.size(); j++) if (x.joins[j].state == s) p.offer((int)j, x.joins[j].w * up[first_of(i, v)][x.joins[j].left] * up[second_of(i, v)][x.joins[j].right]);
            if (p.at < 0) throw std::runtime_error("no history of a gene tree was found");
            state[first_of(i, v)] = x.joins[p.at].left; state[second_of(i, v)] = x.joins[p.at].right;
          } else for (size_t j = 0; j < g.gsize.size(); j++) for (int n = g.alleles(x.key[s].sub, (int)j); n > 0; n--) {
            std::vector<int> &w = left[j];                          // equal alleles: any of them
            const size_t a = std::min((size_t)(uniform() * w.size()), w.size() - 1);
            z[i][w[a]] = -2 - T.tip[v];
            w[a] = w.back(); w.pop_back();
          }
        }
        if (std::count(z[i].begin(), z[i].end(), -1)) throw std::runtime_error("an allele without a source");
      }
    }
    std::unique_ptr<Compiled> trim(const std::vector<double> &t, double eps) {
      std::unique_ptr<CompiledW> n(new CompiledW(*this));
      n->trimmed = true;
      const int V = T.size();
      std::vector<std::vector<double>> mass(V);
      std::vector<std::vector<int>> place(V);
      lengths(t);
      for (size_t i = 0; i < b.size(); i++) {
        const double least = eps * forward(i);
        if (!(least > 0)) continue;
        for (int v = 0; v < V; v++) mass[v].assign(b[i][v]->m.size(), 0.0);
        backward(i, 0, 0, &mass);
        for (int v = 0; v < V; v++) {
          const Branch &x = *b[i][v];
          BranchPtr ptr(new Branch());
          Branch &y = *ptr;
          place[v].assign(x.m.size(), -1);
          for (size_t s = 0; s < x.m.size(); s++) if (mass[v][s] > least) {
            place[v][s] = (int)y.m.size();
            y.m.push_back(x.m[s]); y.key.push_back(x.key[s]);
            if ((int)s < x.nb) { y.nb++; if (!x.init.empty()) y.init.push_back(x.init[s]); }
            y.maxm = std::max(y.maxm, x.m[s]);
            if (v == V - 1) y.end.push_back(x.end[s]);
          }
          y.unit = x.unit;
          if (v < V - 1) y.place();
          else for (size_t s = 0; s < y.m.size(); s++) y.off.push_back(y.work++);
          for (size_t q = 0; q < x.edges.size(); q++) {
            const Edge &e = x.edges[q];
            if (place[v][e.from] >= 0 && place[v][e.to] >= 0) y.edges.push_back(Edge{place[v][e.from], place[v][e.to], e.w});
          }
          for (size_t q = 0; q < x.joins.size(); q++) {
            const Join &j = x.joins[q];
            const int l = place[first_of(i, v)][j.left], r = place[second_of(i, v)][j.right];
            if (place[v][j.state] >= 0 && l >= 0 && r >= 0) y.joins.push_back(Join{place[v][j.state], l, r, j.w});
          }
          n->b[i][v] = ptr;
        }
      }
      return std::unique_ptr<Compiled>(n.release());
    }
    void assign(const std::vector<double> &t, std::vector<std::vector<double>> &post, std::vector<double> &share) {
      lengths(t);
      post.assign(b.size(), std::vector<double>());
      share.assign(b.size(), 0.0);
      for (size_t l = 0; l < D->loci.size(); l++) {
        double sum = 0, most = -1e300;
        for (int i = D->loci[l].first; i < D->loci[l].second; i++) {
          const double P = forward(i);
          post[i].assign(D->trees[i].np * cap.size(), 0.0);
          backward(i, 0, &post[i]);
          if (P > 0) for (size_t a = 0; a < post[i].size(); a++) post[i][a] /= P;
          share[i] = P * D->trees[i].weight > 0 ? std::log(P * D->trees[i].weight) + taken : -1e300;
          most = std::max(most, share[i]);
        }
        for (int i = D->loci[l].first; i < D->loci[l].second; i++) { share[i] = share[i] > -1e299 ? std::exp(share[i] - most) : 0; sum += share[i]; }
        for (int i = D->loci[l].first; i < D->loci[l].second; i++) share[i] = sum > 0 ? share[i] / sum : 0;
      }
    }
  };
  std::unique_ptr<Compiled> compile(const Flat &T, const std::vector<int> &cap) { return std::unique_ptr<Compiled>(new CompiledW(this, T, cap)); }
};

// `store`: for a single gene tree, whose leaves may belong to different species each time
inline std::unique_ptr<Data> make_data(const std::vector<RawTree> &trees, int ndip, const Settings &set, StorePtr *store = 0) {
  int most = 0;                                    // bits for the numbers of waiting lineages
  for (size_t i = 0; i < trees.size(); i++) {
    const int n = (int)trees[i].group.size();
    std::vector<int> kids(trees[i].parent.size() - n, 0);
    for (size_t v = 0; v < trees[i].parent.size(); v++) if (trees[i].parent[v] >= 0) kids[trees[i].parent[v] - n]++;
    int bits = 0;
    for (size_t p = 0; p < kids.size(); p++) { int b = 1; while ((1 << b) <= kids[p]) b++; bits += b; }
    most = std::max(most, bits + 16 * (bits / 64));
  }
  if (most <= 128) return std::unique_ptr<Data>(new DataW<2>(trees, ndip, set, store));
  if (most <= 256) return std::unique_ptr<Data>(new DataW<4>(trees, ndip, set, store));
  if (most <= 512) return std::unique_ptr<Data>(new DataW<8>(trees, ndip, set, store));
  return std::unique_ptr<Data>(new DataW<16>(trees, ndip, set, store));
}

}  // namespace coal
#endif
