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

// Species tree. tip: >= 0 diploid species, -1 internal node, -2 - j source j.
struct Node { int left, right, parent, tip; double length; };
struct Tree {
  std::vector<Node> v;
  int root;
  std::vector<int> genomes;  // number of genomes of every source
  Tree() : root(-1) {}
};

inline void postorder(const Tree &T, int v, std::vector<int> &out) {
  if (T.v[v].left >= 0) { postorder(T, T.v[v].left, out); postorder(T, T.v[v].right, out); }
  out.push_back(v);
}

// The same tree in postorder, with the two sides of every node in a fixed
// order, and a name for every subtree. Equal names mean equal subtrees.
struct Flat {
  std::vector<int> left, right, tip, source, id;   // id: number of the node in the Tree
  std::vector<double> length;
  std::vector<std::string> name;
  Flat(const Tree &T) {
    postorder(T, T.root, id);
    const int n = (int)id.size();
    std::vector<int> pos(T.v.size(), -1);
    for (int i = 0; i < n; i++) {
      const Node &x = T.v[id[i]];
      pos[id[i]] = i;
      int l = -1, r = -1;
      std::string s;
      if (x.left >= 0) {
        l = pos[x.left]; r = pos[x.right];
        if (name[r] < name[l]) std::swap(l, r);
        s = "(" + name[l] + "," + name[r] + ")";
      } else {
        s = x.tip >= 0 ? std::to_string(x.tip) : "s" + std::to_string(T.genomes[-2 - x.tip]);
      }
      left.push_back(l); right.push_back(r); tip.push_back(x.tip); length.push_back(x.length); name.push_back(s);
    }
  }
  int size() const { return (int)id.size(); }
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

struct Settings {
  // See above. ref = 0: half the length of every branch. ref < 0: the same in
  // coarse steps, so that the states can be used again for other trees.
  double eps, ref;
  size_t max_states;
  Settings() : eps(1e-4), ref(-1), max_states(3000000) {}
};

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
};
class Data {
 public:
  Settings set;
  virtual ~Data() {}
  virtual std::unique_ptr<Compiled> compile(const Flat &T, const std::vector<int> &cap) = 0;
  virtual void forget() = 0;                       // clears the memory of states
};

// ---- implementation for gene trees whose states need W words ----
template <int W>
class DataW : public Data {
 public:
  struct Key {
    u64 w[W], sub;
    Key() : sub(0) { std::memset(w, 0, sizeof(w)); }
    bool operator==(const Key &o) const { return sub == o.sub && !std::memcmp(w, o.w, sizeof(w)); }
  };
  struct KeyHash {
    size_t operator()(const Key &k) const {
      u64 h = k.sub * 0x9E3779B97F4A7C15ULL;
      for (int i = 0; i < W; i++) {
        h ^= k.w[i] + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2);
        h *= 0xBF58476D1CE4E5B9ULL;
        h ^= h >> 31;
      }
      return (size_t)h;
    }
  };
  // Where is a state in a list of states? (Open addressing: much faster than
  // std::unordered_map, and this is where most of the time is spent.)
  class Index {
    const std::vector<Key> &key;
    std::vector<int> slot;
    size_t used;
   public:
    explicit Index(const std::vector<Key> &k) : key(k), slot(256, -1), used(0) {}
    // the position of k, or -1. Then the caller appends k to the list, puts its
    // position in here, and calls added().
    int &find(const Key &k) {
      const size_t mask = slot.size() - 1;
      size_t h = KeyHash()(k) & mask;
      while (slot[h] >= 0 && !(key[slot[h]] == k)) h = (h + 1) & mask;
      return slot[h];
    }
    void added() {
      if (++used * 2 <= slot.size()) return;
      std::vector<int> old(slot.size() * 2, -1);
      old.swap(slot);
      for (size_t i = 0; i < old.size(); i++) if (old[i] >= 0) find(key[old[i]]) = old[i];
    }
  };

  struct Field { int word, shift; u64 mask; };
  struct GeneTree {
    int ni, np, locus;                             // internal nodes (0 = root), alleles of the polyploid
    double weight, locus_weight;
    std::vector<int> parent;                       // of the internal nodes
    std::vector<Field> field;
    std::vector<Key> below;                        // fields of the internal nodes below a node
    std::vector<std::vector<int>> dip;             // diploid species -> parent nodes of its leaves
    std::vector<std::vector<int>> need;            // [node][species]: leaves below the node
    std::vector<int> ndip;                         // leaves per species
    // alleles of the polyploid, grouped by the node that they are attached to
    std::vector<int> gnode, gsize, gacc;           // node, number of alleles, accession
    std::vector<int> npa;                          // alleles per accession
    std::vector<Field> gfield;                     // word is unused
    std::vector<u64> gbelow;                       // [node]: value of `sub` with all alleles below it
    std::vector<u64> gmask;                        // [node]: fields of `sub` that belong to it
    std::vector<int> allele_group;                 // allele -> group
    int count(const Key &k, int p) const { return (int)((k.w[field[p].word] >> field[p].shift) & field[p].mask); }
    void add(Key &k, int p, int d) const { k.w[field[p].word] += (u64)(int64_t)d << field[p].shift; }
    int alleles(u64 sub, int g) const { return (int)((sub >> gfield[g].shift) & gfield[g].mask); }
    // ways to put all alleles into `total` places per accession
    double places(int total) const { double x = 1; for (size_t a = 0; a < npa.size(); a++) x *= falling(total, npa[a]); return x; }
    int alleles(u64 sub) const { int n = 0; for (size_t g = 0; g < gsize.size(); g++) n += alleles(sub, (int)g); return n; }
  };
  struct Edge { int from, to; double w; };
  struct Join { int state, left, right; double w; };
  // The states of one species branch for one gene tree. They depend on the
  // topologies only, not on the branch lengths.
  struct Branch {
    int nb, maxm, work;                            // states 0 .. nb-1 can be at the bottom
    std::vector<int> m, off;                       // lineages of a state; its place in the work array
    std::vector<Key> key;
    std::vector<double> init;                      // bottom probabilities, for a leaf
    std::vector<Join> joins;                       // bottom states from the top states of the two branches below
    std::vector<Edge> edges;                       // coalescences, by falling number of lineages
    std::vector<double> top;                       // probabilities at the top, at the reference length
    std::vector<char> keep;                        // top states that are used further up
    Branch() : nb(0), maxm(0), work(0) {}
    size_t bytes() const {
      return m.capacity() * (sizeof(int) * 2 + sizeof(Key) + sizeof(double) + 1) + init.capacity() * sizeof(double) +
        joins.capacity() * sizeof(Join) + edges.capacity() * sizeof(Edge);
    }
  };
  typedef std::shared_ptr<Branch> BranchPtr;

  std::vector<GeneTree> trees;
  std::vector<std::pair<int, int>> loci;           // first and last + 1 tree of a locus
  std::vector<std::unordered_map<std::string, BranchPtr>> memo;
  size_t stored;

  DataW(const std::vector<RawTree> &raw, int ndip, const Settings &s) : stored(0) {
    set = s;
    for (size_t i = 0; i < raw.size(); i++) {
      trees.push_back(convert(raw[i], ndip));
      if (!i || raw[i].locus != raw[i - 1].locus) loci.push_back(std::make_pair((int)i, (int)i + 1)); else loci.back().second = (int)i + 1;
    }
    memo.resize(trees.size());
  }
  void forget() { for (size_t i = 0; i < memo.size(); i++) memo[i].clear(); stored = 0; }

  static GeneTree convert(const RawTree &r, int ndip) {
    GeneTree g;
    const int n = (int)r.group.size(), m = (int)r.parent.size();
    g.ni = m - n; g.locus = r.locus; g.weight = r.weight; g.locus_weight = r.locus_weight;
    std::vector<int> kids(g.ni, 0);
    g.parent.assign(g.ni, -1);
    for (int v = 0; v < m; v++) if (r.parent[v] >= 0) { kids[r.parent[v] - n]++; if (v >= n) g.parent[v - n] = r.parent[v] - n; }
    int word = 0, shift = 0;
    for (int p = 0; p < g.ni; p++) {
      int b = 1;
      while ((1 << b) <= kids[p]) b++;
      if (shift + b > 64) { word++; shift = 0; }
      if (word >= W) throw std::runtime_error("a gene tree is too large");
      g.field.push_back(Field{word, shift, (u64(1) << b) - 1});
      shift += b;
    }
    g.below.assign(g.ni, Key());
    g.need.assign(g.ni, std::vector<int>(ndip, 0));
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
        for (int q = p; q >= 0; q = g.parent[q]) g.need[q][r.group[l]]++;
      } else {
        const int a = -1 - r.group[l];
        pol[std::make_pair(p, a)]++; g.np++;
        if ((int)g.npa.size() <= a) g.npa.resize(a + 1, 0);
        g.npa[a]++;
      }
    }
    int bits = 0;
    for (std::map<std::pair<int, int>, int>::const_iterator q = pol.begin(); q != pol.end(); ++q) {
      int b = 1;
      while ((1 << b) <= q->second) b++;
      gid[q->first] = (int)g.gnode.size();
      g.gnode.push_back(q->first.first); g.gacc.push_back(q->first.second); g.gsize.push_back(q->second);
      g.gfield.push_back(Field{0, bits, (u64(1) << b) - 1});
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
  void close(const GeneTree &g, Branch &b, const std::vector<char> &here) {
    Index idx(b.key);
    std::vector<std::vector<int>> level;
    for (int i = 0; i < b.nb; i++) {
      idx.find(b.key[i]) = i;
      idx.added();
      if ((int)level.size() <= b.m[i]) level.resize(b.m[i] + 1);
      level[b.m[i]].push_back(i);
    }
    // nodes whose diploid leaves have all entered
    std::vector<char> inside(g.ni, 1);
    for (int p = 0; p < g.ni; p++) for (size_t s = 0; s < here.size(); s++) if (g.need[p][s] && !here[s]) inside[p] = 0;
    for (int m = (int)level.size() - 1; m >= 2; m--) for (size_t a = 0; a < level[m].size(); a++) {
      const int i = level[m][a];
      const Key k = b.key[i];
      for (int p = 0; p < g.ni; p++) {
        const int c = g.count(k, p);
        if (c < 2) continue;
        Key n = k;
        g.add(n, p, -1);
        if (c == 2 && inside[p] && (k.sub & g.gmask[p]) == g.gbelow[p]) {
          bool done = true;                        // nothing is left below p: its lineage goes up to the parent
          for (int w = 0; w < W && done; w++) done = !(n.w[w] & g.below[p].w[w]);
          if (done) { g.add(n, p, -1); if (g.parent[p] >= 0) g.add(n, g.parent[p], 1); }
        }
        int &at = idx.find(n), j = at;
        if (j < 0) {
          at = j = (int)b.key.size();
          room(b.key.size());
          b.key.push_back(n); b.m.push_back(m - 1); level[m - 1].push_back(j);
          idx.added();
        }
        b.edges.push_back(Edge{i, j, c * (c - 1.0) / (m * (m - 1.0))});
      }
    }
    b.maxm = (int)level.size() - 1;
    b.off.resize(b.m.size());
    b.work = 0;
    for (size_t i = 0; i < b.m.size(); i++) { b.off[i] = b.work; b.work += b.maxm - b.m[i] + 1; }
  }
  void room(size_t n) const { if (n >= set.max_states) throw std::runtime_error("too many states"); }

  void unlikely(const Branch &b, const std::vector<double> &f, int n, std::vector<char> &keep) const {
    keep.assign(n, 1);
    if (set.eps <= 0) return;
    std::unordered_map<u64, std::vector<double>> best;
    for (int i = 0; i < n; i++) {
      std::vector<double> &x = best[b.key[i].sub];
      if ((int)x.size() <= b.m[i]) x.resize(b.m[i] + 1, 0.0);
      x[b.m[i]] = std::max(x[b.m[i]], f[i]);
    }
    for (typename std::unordered_map<u64, std::vector<double>>::iterator it = best.begin(); it != best.end(); ++it) {
      for (size_t k = 1; k < it->second.size(); k++) it->second[k] = std::max(it->second[k], it->second[k - 1]);
    }
    for (int i = 0; i < n; i++) keep[i] = f[i] >= set.eps * best[b.key[i].sub][b.m[i]];
  }
  static void coalesce(const Branch &b, double *f) {
    for (size_t q = 0; q < b.edges.size(); q++) {
      const Edge &e = b.edges[q];
      const int c = b.maxm - b.m[e.from] + 1;
      const double *a = f + b.off[e.from];
      double *z = f + b.off[e.to] + 1;
      for (int i = 0; i < c; i++) z[i] += e.w * a[i];
    }
  }

  BranchPtr build(const GeneTree &g, int tip, int cap, int need, const Branch *a, const Branch *c,
                  const std::vector<char> &here, double ref) {
    BranchPtr ptr(new Branch());
    Branch &b = *ptr;
    std::vector<double> f;
    if (tip >= 0) {
      Key k;
      for (size_t i = 0; i < g.dip[tip].size(); i++) g.add(k, g.dip[tip][i], 1);
      b.key.push_back(k); b.m.push_back(g.ndip[tip]); b.init.push_back(1);
      f = b.init;
    } else if (tip <= -2) {
      const int G = (int)g.gsize.size();
      std::vector<int> x(G, 0);
      for (;;) {                                   // all numbers of alleles from every group
        int n = 0;
        std::vector<int> na(g.npa.size(), 0);
        for (int i = 0; i < G; i++) { n += x[i]; na[g.gacc[i]] += x[i]; }
        double places = n >= need;
        for (size_t a = 0; a < na.size(); a++) places *= na[a] <= cap ? falling(cap, na[a]) : 0;
        if (places > 0) {
          Key k;
          for (int i = 0; i < G; i++) if (x[i]) { k.sub |= (u64)x[i] << g.gfield[i].shift; g.add(k, g.gnode[i], x[i]); }
          room(b.key.size());
          b.key.push_back(k); b.m.push_back(n); b.init.push_back(places);
        }
        int i = 0;
        while (i < G && x[i] == g.gsize[i]) x[i++] = 0;
        if (i == G) break;
        x[i]++;
      }
      f = b.init;
    } else {
      Index idx(b.key);
      std::vector<int> ia, ic;                     // the states that are used, by alleles
      std::vector<std::pair<int, int>> ra, rc;
      by_alleles(*a, ia, ra); by_alleles(*c, ic, rc);
      std::vector<int> na, nc;
      for (size_t i = 0; i < ra.size(); i++) na.push_back(g.alleles(a->key[ia[ra[i].first]].sub));
      for (size_t i = 0; i < rc.size(); i++) nc.push_back(g.alleles(c->key[ic[rc[i].first]].sub));
      for (size_t i = 0; i < ra.size(); i++) for (size_t j = 0; j < rc.size(); j++) {
        if (na[i] + nc[j] < need || na[i] + nc[j] > g.np) continue;
        const u64 sa = a->key[ia[ra[i].first]].sub, sc = c->key[ic[rc[j].first]].sub;
        double ways = 1;
        for (size_t q = 0; q < g.gsize.size() && ways > 0; q++) {
          const int x = g.alleles(sa, (int)q), y = g.alleles(sc, (int)q);
          if (x + y > g.gsize[q]) ways = 0; else if (x && y) ways *= choose(x + y, x);
        }
        if (ways == 0) continue;
        for (int p = ra[i].first; p < ra[i].second; p++) for (int r = rc[j].first; r < rc[j].second; r++) {
          const Key &ka = a->key[ia[p]], &kc = c->key[ic[r]];
          Key k;
          k.sub = sa + sc;
          for (int w = 0; w < W; w++) k.w[w] = ka.w[w] + kc.w[w];
          int &at = idx.find(k), s = at;
          if (s < 0) {
            at = s = (int)b.key.size();
            room(b.key.size());
            b.key.push_back(k); b.m.push_back(a->m[ia[p]] + c->m[ic[r]]); f.push_back(0);
            idx.added();
          }
          f[s] += ways * a->top[ia[p]] * c->top[ic[r]];
          b.joins.push_back(Join{s, ia[p], ic[r], ways});
        }
      }
      std::vector<char> ok;
      unlikely(b, f, (int)b.key.size(), ok);
      std::vector<int> place(ok.size(), -1);
      int q = 0;
      for (size_t i = 0; i < ok.size(); i++) if (ok[i]) { place[i] = q; b.key[q] = b.key[i]; b.m[q] = b.m[i]; f[q] = f[i]; q++; }
      b.key.resize(q); b.m.resize(q); f.resize(q);
      size_t z = 0;
      for (size_t i = 0; i < b.joins.size(); i++) if (place[b.joins[i].state] >= 0) { b.joins[z] = b.joins[i]; b.joins[z].state = place[b.joins[i].state]; z++; }
      b.joins.resize(z);
    }
    b.nb = (int)b.key.size();
    close(g, b, here);
    std::vector<double> F(b.work, 0.0);
    for (int i = 0; i < b.nb; i++) F[b.off[i]] = f[i];
    coalesce(b, F.data());
    const Death d(b.maxm, ref);
    b.top.assign(b.m.size(), 0.0);
    for (size_t i = 0; i < b.m.size(); i++) for (int m = b.m[i]; m <= b.maxm; m++) b.top[i] += d.at(m, b.m[i]) * F[b.off[i] + m - b.m[i]];
    unlikely(b, b.top, (int)b.m.size(), b.keep);
    rescale(b.top);
    return ptr;
  }
  // Keeps very small numbers away from the smallest that the computer knows.
  // Returns the factor that was taken out.
  static double rescale(std::vector<double> &x) {
    double most = 0;
    for (size_t i = 0; i < x.size(); i++) most = std::max(most, x[i]);
    if (!(most > 0) || most > 1e-50) return 1;
    for (size_t i = 0; i < x.size(); i++) x[i] /= most;
    return most;
  }
  static void by_alleles(const Branch &b, std::vector<int> &idx, std::vector<std::pair<int, int>> &runs) {
    for (size_t i = 0; i < b.key.size(); i++) if (b.keep[i]) idx.push_back((int)i);
    std::stable_sort(idx.begin(), idx.end(), [&b](int x, int y) { return b.key[x].sub < b.key[y].sub; });
    for (size_t i = 0; i < idx.size(); i++) {
      if (!i || b.key[idx[i]].sub != b.key[idx[i - 1]].sub) runs.push_back(std::make_pair((int)i, (int)i + 1)); else runs.back().second = (int)i + 1;
    }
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
    std::vector<Death> death;
    std::vector<double> factor;                    // taken out of `up`, per branch
    double taken;                                  // logarithm of all factors of the present tree

    CompiledW(DataW *D_, const Flat &T_, const std::vector<int> &cap_) : D(D_), T(T_), cap(cap_), total(0), taken(0) {
      const int V = T.size();
      for (size_t i = 0; i < cap.size(); i++) total += cap[i];
      std::vector<int> capin(V, 0);
      for (int v = 0; v < V; v++) capin[v] = T.tip[v] <= -2 ? cap[-2 - T.tip[v]] : T.tip[v] >= 0 ? 0 : capin[T.left[v]] + capin[T.right[v]];
      maxm.assign(V, 0);
      b.resize(D->trees.size());
      if (D->stored > 250e6) D->forget();             // bytes
      const bool memory = D->set.ref != 0;
      std::vector<double> ref(V, D->set.ref);
      std::vector<std::string> steps(V);              // of all branches of the subtree
      if (D->set.ref == 0) for (int v = 0; v < V; v++) ref[v] = std::max(0.02, 0.5 * std::min(T.length[v], 2.0));
      if (D->set.ref < 0) for (int v = 0; v < V; v++) {
        int k = 0;                                    // up to 0.1, 0.2, 0.4, 0.8, 1.6, longer
        while (k < 5 && T.length[v] > 0.1 * (1 << k)) k++;
        if (v == V - 1) k = 5;
        ref[v] = 0.025 * (1 << k);                    // half the lower end of the step
        if (T.tip[v] == -1) steps[v] = steps[T.left[v]] + steps[T.right[v]];
        steps[v] += (char)('0' + k);
      }
      for (size_t i = 0; i < D->trees.size(); i++) {
        const GeneTree &g = D->trees[i];
        for (size_t a = 0; a < g.npa.size(); a++) if (g.npa[a] > total) throw std::runtime_error("more alleles of the polyploid than genomes");
        b[i].resize(V);
        std::vector<std::vector<char>> here(V);
        for (int v = 0; v < V; v++) {
          here[v].assign(g.dip.size(), 0);
          if (T.tip[v] >= 0) here[v][T.tip[v]] = 1;
          else if (T.tip[v] == -1) for (size_t s = 0; s < g.dip.size(); s++) here[v][s] = here[T.left[v]][s] | here[T.right[v]][s];
          int need = 0;                                               // the other sources have no room for more
          for (size_t a = 0; a < g.npa.size(); a++) need += std::max(0, g.npa[a] - (total - capin[v]));
          std::string id;
          if (memory) {
            id = T.name[v] + "/" + std::to_string(need) + "/" + steps[v];
            typename std::unordered_map<std::string, BranchPtr>::iterator f = D->memo[i].find(id);
            if (f != D->memo[i].end()) b[i][v] = f->second;
          }
          if (!b[i][v]) {
            b[i][v] = D->build(g, T.tip[v], T.tip[v] <= -2 ? cap[-2 - T.tip[v]] : 0, need,
                               T.tip[v] == -1 ? b[i][T.left[v]].get() : 0, T.tip[v] == -1 ? b[i][T.right[v]].get() : 0, here[v], ref[v]);
            if (memory) { D->memo[i][id] = b[i][v]; D->stored += b[i][v]->bytes(); }
          }
          maxm[v] = std::max(maxm[v], b[i][v]->maxm);
        }
      }
      for (int v = 0; v < V - 1; v++) if (maxm[v] >= 2) free.push_back(v);
      F.resize(V); up.resize(V); back.resize(V); death.resize(V); factor.assign(V, 1.0);
    }

    void lengths(const std::vector<double> &t) { for (int v = 0; v < T.size(); v++) death[v] = Death(maxm[v], v == T.size() - 1 ? 1e9 : t[v]); }
    // probability of tree i, without the factor exp(taken)
    double forward(size_t i) {
      const int V = T.size();
      taken = 0;
      for (int v = 0; v < V; v++) {
        const Branch &x = *b[i][v];
        F[v].assign(x.work, 0.0);
        up[v].assign(x.m.size(), 0.0);
        if (T.tip[v] != -1) for (int s = 0; s < x.nb; s++) F[v][x.off[s]] = x.init[s];
        else for (size_t q = 0; q < x.joins.size(); q++) {
          const Join &j = x.joins[q];
          F[v][x.off[j.state]] += j.w * up[T.left[v]][j.left] * up[T.right[v]][j.right];
        }
        coalesce(x, F[v].data());
        for (size_t s = 0; s < x.m.size(); s++) {
          const int k = x.m[s];
          double y = 0;
          for (int m = k; m <= x.maxm; m++) y += death[v].at(m, k) * F[v][x.off[s] + m - k];
          up[v][s] = y;
        }
        factor[v] = rescale(up[v]);
        if (factor[v] != 1) taken += std::log(factor[v]);
      }
      const Branch &r = *b[i][V - 1];
      double P = 0;
      for (size_t s = 0; s < r.m.size(); s++) if (r.m[s] == 1) P += up[V - 1][s];
      return P / D->trees[i].places(total);
    }
    // derivatives of the probability of tree i; `post`: posterior of the alleles (not normalised)
    // `mass`: probability of all histories that contain a state
    void backward(size_t i, std::vector<double> *grad, std::vector<double> *post, std::vector<std::vector<double>> *mass = 0) {
      const int V = T.size();
      const GeneTree &g = D->trees[i];
      const double norm = g.places(total);
      std::vector<double> w;
      for (int v = 0; v < V; v++) back[v].assign(b[i][v]->m.size(), 0.0);
      const Branch &r = *b[i][V - 1];
      for (size_t s = 0; s < r.m.size(); s++) if (r.m[s] == 1) back[V - 1][s] = 1 / norm;
      for (int v = V - 1; v >= 0; v--) {
        const Branch &x = *b[i][v];
        if (factor[v] != 1) for (size_t s = 0; s < x.m.size(); s++) back[v][s] /= factor[v];
        if (grad && v < V - 1) {
          double sum = 0;
          for (size_t s = 0; s < x.m.size(); s++) if (back[v][s] != 0) {
            const int k = x.m[s];
            double y = 0;
            for (int m = k; m <= x.maxm; m++) y += death[v].slope(m, k) * F[v][x.off[s] + m - k];
            sum += y * back[v][s];
          }
          (*grad)[v] += sum;
        }
        if (!mass && (T.tip[v] >= 0 || (T.tip[v] <= -2 && !post))) continue;
        w.assign(x.work, 0.0);
        for (size_t s = 0; s < x.m.size(); s++) {
          const int k = x.m[s];
          for (int m = k; m <= x.maxm; m++) w[x.off[s] + m - k] = death[v].at(m, k) * back[v][s];
        }
        for (size_t q = x.edges.size(); q-- > 0;) {
          const Edge &e = x.edges[q];
          const int c = x.maxm - x.m[e.from] + 1;
          double *a = &w[x.off[e.from]];
          const double *z = &w[x.off[e.to]] + 1;
          for (int n = 0; n < c; n++) a[n] += e.w * z[n];
        }
        if (mass) for (size_t s = 0; s < x.m.size(); s++) {
          double y = 0;
          for (int n = x.off[s]; n < x.off[s] + x.maxm - x.m[s] + 1; n++) y += F[v][n] * w[n];
          (*mass)[v][s] = y;
        }
        if (T.tip[v] == -1) for (size_t q = 0; q < x.joins.size(); q++) {
          const Join &j = x.joins[q];
          const double y = j.w * w[x.off[j.state]];
          back[T.left[v]][j.left] += y * up[T.right[v]][j.right];
          back[T.right[v]][j.right] += y * up[T.left[v]][j.left];
        } else if (post && T.tip[v] <= -2) for (int s = 0; s < x.nb; s++) {
          // (the joins have counted the choices of alleles with these numbers)
          const double y = x.init[s] * w[x.off[s]];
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
          const double p = forward(i);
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
    std::unique_ptr<Compiled> trim(const std::vector<double> &t, double eps) {
      std::unique_ptr<CompiledW> n(new CompiledW(*this));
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
          }
          for (size_t s = 0; s < y.m.size(); s++) { y.off.push_back(y.work); y.work += y.maxm - y.m[s] + 1; }
          for (size_t q = 0; q < x.edges.size(); q++) {
            const Edge &e = x.edges[q];
            if (place[v][e.from] >= 0 && place[v][e.to] >= 0) y.edges.push_back(Edge{place[v][e.from], place[v][e.to], e.w});
          }
          for (size_t q = 0; q < x.joins.size(); q++) {
            const Join &j = x.joins[q];
            const int l = place[T.left[v]][j.left], r = place[T.right[v]][j.right];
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

inline std::unique_ptr<Data> make_data(const std::vector<RawTree> &trees, int ndip, const Settings &set) {
  int most = 0;                                    // bits for the numbers of waiting lineages
  for (size_t i = 0; i < trees.size(); i++) {
    const int n = (int)trees[i].group.size();
    std::vector<int> kids(trees[i].parent.size() - n, 0);
    for (size_t v = 0; v < trees[i].parent.size(); v++) if (trees[i].parent[v] >= 0) kids[trees[i].parent[v] - n]++;
    int bits = 0;
    for (size_t p = 0; p < kids.size(); p++) { int b = 1; while ((1 << b) <= kids[p]) b++; bits += b; }
    most = std::max(most, bits + 16 * (bits / 64));
  }
  if (most <= 128) return std::unique_ptr<Data>(new DataW<2>(trees, ndip, set));
  if (most <= 320) return std::unique_ptr<Data>(new DataW<5>(trees, ndip, set));
  return std::unique_ptr<Data>(new DataW<16>(trees, ndip, set));
}

}  // namespace coal
#endif
