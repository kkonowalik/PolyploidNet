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
//
// Prior: all trees with the same leaves are equally probable; branch lengths are
// exponential with mean 1; 1, 2, ... sources are equally probable, and so are all
// divisions of the genomes among them. A diploid is a hybrid with probability
// `hybrid`, and its share from the first parent is uniform.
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
  double waits;                                        // how often a species was left out
  std::map<std::string, std::pair<double, double>> moves;  // proposed, accepted

  Chain() : longest(8), hybrid(0.1), outgroup(0), prior_only(false), ref_free(-1), ref_focal(-1), f(-1), block(5), some_fixed(false), Lq(0), Ls(0), waits(0) {}

  // A species tree on which a gene tree has very many states is a very bad one.
  // It is not examined any further, and counts as impossible: false.
  template <class F> static bool possible(F calculate) {
    try { calculate(); return true; }
    catch (std::runtime_error &e) { if (!std::strstr(e.what(), "too many states")) throw; return false; }
  }

  // ---- likelihood ----
  double value(Data &D, const Tree &X, const std::vector<int> &cap) const {
    const Flat x(X);
    return D.compile(x, cap)->eval(clipped(x), 0, 0);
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
    if (!possible([&] { q = focal_value(N, quick); })) return false;
    if (!(std::log(u01()) < q - Lq + logq)) return false;
    if (!possible([&] { s = focal_value(N, slow); })) return false;
    if (!slow.empty() && !(std::log(u01()) < s - Ls)) return false;
    S = N; Lq = q; Ls = s;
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
      if (!possible([&] { for (size_t l = 0; l < loci.size(); l++) { part[l]->share = S.share; value1[l] = value(*part[l], X, capacity(S)); } })) { waits++; return; }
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
    double d = logq;
    for (int k = 0; k < 2; k++) {
      if (!possible([&] { l[k] = free_value(N, half[k]); })) return;
      for (size_t i = 0; i < half[k].size(); i++) d += l[k][i] - each[half[k][i]];
      if (steps || k == 1) { if (!(std::log(u01()) < d)) return; d = 0; }
    }
    for (int k = 0; k < 2; k++) for (size_t i = 0; i < half[k].size(); i++) each[half[k][i]] = l[k][i];
    T = N; m.second++;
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
    if (!possible([&] { b = value(*D, T, std::vector<int>()); })) return;
    if (std::log(u01()) < b - each[l]) { loci[l].all = std::move(D); loci[l].now = t; each[l] = b; m.second++; }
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
    if (!possible([&] { ready(); })) { waits++; each.assign(loci.size(), NA_REAL); return; }
    for (int i = 0; i < n; i++) {
      if (i % 16 == 0) check_interrupt();
      const double u = u01();
      if (u < 0.6) length(); else if (u < 0.85) exchange(); else prune();
    }
    if (!prior_only) for (size_t l = 0; l < loci.size(); l++) if (loci[l].trees.size() > 1) for (int i = 0; i < 3; i++) other_gene_tree((int)l);
  }
  void cycle(int focal_moves, int free_moves) {
    std::vector<int> o;
    for (size_t s = 0; s < sp.size(); s++) if (sp[s].kind != PLAIN) o.push_back((int)s);
    for (size_t i = o.size(); i > 1; i--) std::swap(o[i - 1], o[pick((int)i)]);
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
  std::vector<std::string> diploids, parents, any;     // the closest leaves (slots) of different kinds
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
  for (size_t v = 0; v < T.v.size(); v++) {
    const int slot = T.v[v].tip;
    if (slot < 0) continue;
    const int s = C.owner[slot], k = slot - C.sp[s].slot;
    if (C.sp[s].kind == PLAIN) continue;
    out.sample.push_back(number); out.species.push_back(s); out.source.push_back(k);
    out.amount.push_back(C.sp[s].kind == POLYPLOID ? C.genomes[s][k] : C.share[s][k]);
    for (int what = 0; what < 3; what++) {              // diploids; also polyploids of lower ploidy; all others
      std::vector<int> c;
      int p = (int)v;
      while (c.empty() && T.v[p].parent >= 0) {
        p = T.v[p].parent;
        for (size_t i = 0; i < below[p].size(); i++) {
          const int t = C.owner[below[p][i]];
          if (t == s) continue;
          const bool dip = C.sp[t].kind != POLYPLOID;
          if (dip || what == 2 || (what == 1 && C.sp[t].ploidy < C.sp[s].ploidy)) c.push_back(below[p][i]);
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
      } else (what == 1 ? out.parents : out.any).push_back(join(c));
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
  C.block = (int)c[11];
  const int S = Rf_length(VECTOR_ELT(species, 0)), nl = Rf_length(loci);
  C.set.memory = 400e6 / std::max(1, 2 * nl);
  for (int s = 0; s < S; s++) {
    Species x;
    x.kind = INTEGER(VECTOR_ELT(species, 0))[s]; x.genomes = INTEGER(VECTOR_ELT(species, 1))[s];
    x.ploidy = INTEGER(VECTOR_ELT(species, 2))[s]; x.per = INTEGER(VECTOR_ELT(species, 3))[s];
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
// species: list(kind, genomes, ploidy, sequences per genome)
// start: list(left, right, tip, length) in postorder, one leaf per species
// control: outgroup, eps, max_states, longest, hybrid, prior_only, cycles, every,
//   focal moves, free moves, shake, block
// Returns a list with a table of the sources of every sample, the trees and the
// log-likelihoods.
SEXP C_coal_mcmc(SEXP loci, SEXP species, SEXP start, SEXP control) {
  static const char *const nm[] = {"sample", "species", "source", "amount", "own", "other", "diploids", "parents", "any",
                                   "tree", "backbone", "loglik", "move", "proposed", "accepted", "origin"};
  char errmsg[256] = "";
  SEXP ans = PROTECT(Rf_allocVector(VECSXP, 16));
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
    for (int i = 1; i <= cycles; i++) {
      C.cycle(focal, loose);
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
    what.push_back("left out"); tried.push_back((double)cycles); taken.push_back(C.waits);
    SET_VECTOR_ELT(ans, 0, integers(out.sample)); SET_VECTOR_ELT(ans, 1, integers(out.species)); SET_VECTOR_ELT(ans, 2, integers(out.source));
    SET_VECTOR_ELT(ans, 3, numbers(out.amount)); SET_VECTOR_ELT(ans, 4, numbers(out.own)); SET_VECTOR_ELT(ans, 5, numbers(out.other));
    SET_VECTOR_ELT(ans, 6, text(out.diploids)); SET_VECTOR_ELT(ans, 7, text(out.parents)); SET_VECTOR_ELT(ans, 8, text(out.any));
    SET_VECTOR_ELT(ans, 9, text(trees)); SET_VECTOR_ELT(ans, 10, text(back)); SET_VECTOR_ELT(ans, 11, numbers(lik));
    SET_VECTOR_ELT(ans, 12, text(what)); SET_VECTOR_ELT(ans, 13, numbers(tried)); SET_VECTOR_ELT(ans, 14, numbers(taken)); SET_VECTOR_ELT(ans, 15, integers(origin));
    named(ans, nm);
  } catch (std::exception &e) { std::snprintf(errmsg, sizeof(errmsg), "%s", e.what()); }
  PutRNGstate();
  UNPROTECT(1);
  if (errmsg[0]) Rf_error("%s", errmsg);
  return ans;
}

}
