// PolyploidNet: minimising deep coalescences (MDC), shared declarations.
//
// The number of lineages of a gene tree that leave a species-tree cluster A
// is the number of gene-tree nodes that are not inside A but have at least
// one child inside A (one lineage per such node, so polytomies are resolved
// in the best way for A), or 1 if the whole gene tree is inside A. The extra
// lineages of A are that number minus one (Maddison 1997; Than & Nakhleh
// 2009, PLoS Comput. Biol. 5:e1000501; Yu, Warnow & Nakhleh 2011, J. Comput.
// Biol. 18:1543-1559 for polytomies and unrooted gene trees).
#ifndef POLYPLOIDNET_MDC_H
#define POLYPLOIDNET_MDC_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

static const double EPS = 1e-9;

// ---- fixed-size bit sets of species-tree leaves ------------------------------

template <int NW> struct Bits {
  uint64_t w[NW];
  Bits() { std::memset(w, 0, sizeof(w)); }
  void set(int i) { w[i >> 6] |= (uint64_t(1) << (i & 63)); }
  bool test(int i) const { return (w[i >> 6] >> (i & 63)) & 1; }
  bool empty() const {
    for (int k = 0; k < NW; k++) if (w[k]) return false;
    return true;
  }
  int count() const {
    int c = 0;
    for (int k = 0; k < NW; k++) c += __builtin_popcountll(w[k]);
    return c;
  }
  bool subset_of(const Bits &o) const {
    for (int k = 0; k < NW; k++) if (w[k] & ~o.w[k]) return false;
    return true;
  }
  bool operator==(const Bits &o) const {
    for (int k = 0; k < NW; k++) if (w[k] != o.w[k]) return false;
    return true;
  }
  bool operator<(const Bits &o) const {
    for (int k = 0; k < NW; k++) if (w[k] != o.w[k]) return w[k] < o.w[k];
    return false;
  }
  Bits operator|(const Bits &o) const { Bits r; for (int k = 0; k < NW; k++) r.w[k] = w[k] | o.w[k]; return r; }
  Bits operator&(const Bits &o) const { Bits r; for (int k = 0; k < NW; k++) r.w[k] = w[k] & o.w[k]; return r; }
  Bits minus(const Bits &o) const { Bits r; for (int k = 0; k < NW; k++) r.w[k] = w[k] & ~o.w[k]; return r; }
  int first() const {
    for (int k = 0; k < NW; k++) if (w[k]) return (k << 6) + __builtin_ctzll(w[k]);
    return -1;
  }
};

template <int NW> struct BitsHash {
  size_t operator()(const Bits<NW> &b) const {
    uint64_t h = 1469598103934665603ULL;
    for (int k = 0; k < NW; k++) {
      uint64_t x = b.w[k] + 0x9E3779B97F4A7C15ULL;
      x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
      x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
      h ^= (x ^ (x >> 31)) + (h << 6) + (h >> 2);
    }
    return (size_t)h;
  }
};

// ---- gene trees --------------------------------------------------------------

struct GeneTree {
  std::vector<int> parent;  // node -> parent, -1 for the root; children first
  std::vector<int> leaf;    // node -> allele index, -1 for internal nodes
  double weight;
  int locus;
  std::vector<int> kids, kstart;  // children of node v: kids[kstart[v] .. kstart[v + 1] - 1]
  void index_children() {
    const int m = (int)parent.size();
    kstart.assign(m + 1, 0); kids.resize(m > 0 ? m - 1 : 0);
    for (int v = 0; v < m; v++) if (parent[v] >= 0) kstart[parent[v] + 1]++;
    for (int v = 0; v < m; v++) kstart[v + 1] += kstart[v];
    std::vector<int> at(kstart);
    for (int v = 0; v < m; v++) if (parent[v] >= 0) kids[at[parent[v]]++] = v;
  }
};

// Gene trees as encoded by encode_trees() in R/engine.R.
std::vector<GeneTree> read_encoded_trees(SEXP enc);

void check_interrupt();  // throws if the user interrupted

inline SEXP named(SEXP list, const char *const *names) {
  const int n = Rf_length(list);
  SEXP nm = PROTECT(Rf_allocVector(STRSXP, n));
  for (int i = 0; i < n; i++) SET_STRING_ELT(nm, i, Rf_mkChar(names[i]));
  Rf_setAttrib(list, R_NamesSymbol, nm);
  UNPROTECT(1);
  return list;
}

// ---- species trees -----------------------------------------------------------

// A rooted binary species tree: nodes with left/right children, or a leaf.
struct SpTree {
  std::vector<int> parent, left, right, species;  // species: leaf index or -1
  int root;
  int add_leaf(int sp) {
    parent.push_back(-1); left.push_back(-1); right.push_back(-1);
    species.push_back(sp);
    return (int)parent.size() - 1;
  }
  int join(int a, int b) {
    parent.push_back(-1); left.push_back(a); right.push_back(b);
    species.push_back(-1);
    int v = (int)parent.size() - 1;
    parent[a] = v; parent[b] = v;
    return v;
  }
  int size() const { return (int)parent.size(); }
};

struct MdcOptions {
  bool unrooted;
  int exact_max;            // solve exactly up to this many leaves
  int max_clusters;         // cap on the clusters used by the heuristic
  int restarts;             // perturbed restarts of the heuristic
  std::vector<int> outgroup;
};

struct MdcResult {
  double score;
  SpTree tree;
  bool exact;
  double n_opt;                    // number of co-optimal trees found
  std::vector<SpTree> alternatives; // up to max_trees co-optimal trees
};

// Best species tree for gene trees whose allele a belongs to leaf sp[a]
// (-1: allele absent). `start`: optional tree whose clusters are also used.
MdcResult mdc_solve(const std::vector<GeneTree> &gt, const int *sp, int nsp,
                    const MdcOptions &opt, int max_trees, const SpTree *start);

// Extra lineages of a fixed species tree; per_branch (by node) may be null.
double mdc_score(const std::vector<GeneTree> &gt, const int *sp, int nsp,
                 const SpTree &st, bool unrooted, std::vector<double> *per_branch);

std::string newick(const SpTree &t, const std::vector<double> *len);

#endif
