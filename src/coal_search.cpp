// Search for the species tree, the places of the parental lineages of a
// polyploid ("sources") and the number of genomes from each of them, by
// maximum likelihood under the multispecies coalescent (see coal.h).
#include "coal.h"
#include "mdc.h"
#include <R_ext/Applic.h>
#include <R_ext/Random.h>
#include <R_ext/Utils.h>
#include <map>
#include <set>

using namespace coal;

namespace {

struct Options {
  double prior, longest, tol;   // mean penalty per unit of branch length; longest branch; tolerance
  int per, outgroup, top, keep;
  bool move_diploids;
};
struct Fit {
  double score;                 // log-likelihood minus the penalty for long branches
  double loglik;
  int parents;                  // number of different parents
  std::vector<double> locus;
  std::vector<char> known;      // node of the tree -> do the data say anything about the length of its branch?
  std::vector<double> lead;     // source -> how much better is the best tree with its parent than the best one without it?
  Tree tree;
};

// ---- fitting the branch lengths ----
struct Objective {
  Compiled *m; std::vector<double> t, g; double prior; long evals;
  double value() { double v = -m->eval(t, 0, 0); evals++; for (size_t i = 0; i < m->free.size(); i++) v += prior * t[m->free[i]]; return std::isfinite(v) ? v : 1e10; }
};
double objective(int n, double *x, void *e) {
  Objective *o = (Objective *)e;
  for (int i = 0; i < n; i++) o->t[o->m->free[i]] = x[i];
  return o->value();
}
void gradient(int n, double *x, double *g, void *e) {
  Objective *o = (Objective *)e;
  for (int i = 0; i < n; i++) o->t[o->m->free[i]] = x[i];
  o->m->eval(o->t, 0, &o->g);
  for (int i = 0; i < n; i++) g[i] = -o->g[o->m->free[i]] + o->prior;
}

std::vector<int> capacity(const Tree &T, int per) { std::vector<int> c; for (size_t i = 0; i < T.genomes.size(); i++) c.push_back(T.genomes[i] * per); return c; }

// Which diploids are closest to every source: those of the smallest clade that
// contains the source and at least one diploid. Sources with the same ones
// come from the same parent.
typedef std::vector<int> Diploids;
std::vector<Diploids> closest(const Tree &T) {
  std::vector<int> o;
  postorder(T, T.root, o);
  std::vector<Diploids> dip(T.v.size()), s(T.genomes.size());
  for (size_t i = 0; i < o.size(); i++) {
    const Node &x = T.v[o[i]];
    if (x.tip >= 0) dip[o[i]].push_back(x.tip);
    if (x.left >= 0) { Diploids &d = dip[o[i]]; d = dip[x.left]; d.insert(d.end(), dip[x.right].begin(), dip[x.right].end()); std::sort(d.begin(), d.end()); }
  }
  for (size_t v = 0; v < T.v.size(); v++) if (T.v[v].tip <= -2) {
    int p = (int)v;
    while (dip[p].empty() && T.v[p].parent >= 0) p = T.v[p].parent;
    s[-2 - T.v[v].tip] = dip[p];
  }
  return s;
}
int count_parents(const Tree &T) {
  const std::vector<Diploids> s = closest(T);
  return (int)std::set<Diploids>(s.begin(), s.end()).size();
}

// ---- changes of a tree ----
int insert_leaf(Tree &T, int edge, int tip, double length) {     // on the branch above `edge`
  const int leaf = (int)T.v.size(), q = leaf + 1, p = T.v[edge].parent;
  const double t = T.v[edge].length;
  T.v.push_back(Node{-1, -1, q, tip, length});
  T.v.push_back(Node{edge, leaf, p, -1, t / 2});
  T.v[edge].length = t / 2; T.v[edge].parent = q;
  if (p >= 0) { if (T.v[p].left == edge) T.v[p].left = q; else T.v[p].right = q; } else T.root = q;
  return leaf;
}
void remove_leaf(Tree &T, int leaf) {
  const int p = T.v[leaf].parent, s = T.v[p].left == leaf ? T.v[p].right : T.v[p].left, g = T.v[p].parent;
  T.v[s].length += T.v[p].length; T.v[s].parent = g;
  if (g >= 0) { if (T.v[g].left == p) T.v[g].left = s; else T.v[g].right = s; } else T.root = s;
  T.v[p].parent = T.v[leaf].parent = -2;                          // not in the tree any more
}
void renumber(Tree &T) {
  std::vector<int> o, id(T.v.size(), -1);
  postorder(T, T.root, o);
  Tree N;
  N.genomes = T.genomes;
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

class Search {
 public:
  Data &D;
  Options O;
  std::unordered_map<std::string, Fit> fitted;
  std::unordered_map<std::string, double> screened;
  long evals;
  Search *rough;                                                   // a quicker one that makes a first selection
  int most;                                                        // largest number of parents (0: no limit)
  Search(Data &d, const Options &o) : D(d), O(o), evals(0), rough(0), most(0), without(0) {}

  Fit fit(const Tree &T, int maxit) {
    const Flat f(T);
    std::unique_ptr<Compiled> m = D.compile(f, capacity(T, O.per));
    Objective o;
    o.m = m.get(); o.t = f.length; o.prior = O.prior; o.evals = 0;
    const int n = (int)m->free.size();
    std::vector<double> x(n), lo(n, 1e-6), hi(n, O.longest);
    std::vector<int> bound(n, 2);
    for (int i = 0; i < n; i++) x[i] = std::min(std::max(o.t[m->free[i]], 0.02), O.longest);
    Fit r;
    for (int round = 0; ; round++) {
      double F = 0, old = 0;
      if (n && maxit > 0) {
        // only with the states that matter at these lengths ...
        for (int i = 0; i < n; i++) o.t[m->free[i]] = x[i];
        const std::unique_ptr<Compiled> few = m->trim(o.t, 1e-6);
        o.m = few.get();
        int fail = 0, fc = 0, gc = 0;
        char msg[61];
        lbfgsb(n, 5, x.data(), lo.data(), hi.data(), bound.data(), &F, objective, gradient, &fail, &o, 1e8, O.tol, &fc, &gc, maxit, msg, 0, 10);
        for (int i = 0; i < n; i++) o.t[m->free[i]] = x[i];
        old = few->eval(o.t, &r.locus, 0);
        if (D.set.ref <= 0) {                        // these states depend on the lengths, too
          Flat g(f);
          g.length = o.t;
          m = D.compile(g, capacity(T, O.per));
        }
      }
      // ... and once more if others matter now
      r.loglik = m->eval(o.t, &r.locus, 0);
      if (!n || maxit < 1 || round == 4 || std::fabs(r.loglik - old) < 0.01) break;
    }
    r.score = r.loglik;
    for (int i = 0; i < n; i++) r.score -= O.prior * x[i];
    r.tree = T;
    for (int i = 0; i < f.size(); i++) r.tree.v[f.id[i]].length = o.t[i];
    r.known.assign(T.v.size(), 0);
    for (int i = 0; i < n; i++) r.known[f.id[m->free[i]]] = 1;
    r.parents = count_parents(T);
    evals += o.evals;
    return r;
  }
  // The likelihood can have several maxima, so this starts from other lengths,
  // too. `quick` looks where they lead to.
  Fit fit_again(const Tree &T, Search &quick) {
    Fit best = fit(T, 60);
    const double start[] = {0.3, 2};
    for (int j = 0; j < 2; j++) {
      check_interrupt();
      Tree N = T;
      for (size_t i = 0; i < N.v.size(); i++) N.v[i].length = start[j];
      N = quick.fit(N, 60).tree;
      double change = 0;
      for (size_t i = 0; i < N.v.size(); i++) if (best.known[i]) change = std::max(change, std::fabs(N.v[i].length - best.tree.v[i].length));
      if (change < 0.02) continue;
      const Fit f = fit(N, 60);
      if (f.score > best.score + 1e-3) best = f;
    }
    return best;
  }
  const Fit &remember(const Tree &T) {
    const std::string key = Flat(T).name.back();
    std::unordered_map<std::string, Fit>::iterator f = fitted.find(key);
    if (f != fitted.end()) return f->second;
    check_interrupt();
    return fitted[key] = fit(T, 60);
  }
  double screen(const Tree &T, const std::string &key) {          // with the present lengths
    std::unordered_map<std::string, Fit>::iterator f = fitted.find(key);
    if (f != fitted.end()) return f->second.score;
    std::unordered_map<std::string, double>::iterator s = screened.find(key);
    if (s != screened.end()) return s->second;
    Flat x(T);
    std::unique_ptr<Compiled> m = D.compile(x, capacity(T, O.per));
    for (size_t i = 0; i < x.length.size(); i++) x.length[i] = std::min(std::max(x.length[i], 0.02), O.longest);
    double v = m->eval(x.length, 0, 0);
    for (size_t i = 0; i < m->free.size(); i++) v -= O.prior * x.length[m->free[i]];
    return screened[key] = v;
  }
  std::vector<Tree> best_of(const std::vector<Tree> &n, int top) {
    typedef std::pair<double, int> Rank;
    std::vector<Rank> q;
    std::vector<std::string> key(n.size());
    std::set<std::string> had;
    for (size_t i = 0; i < n.size(); i++) {
      key[i] = Flat(n[i]).name.back();
      if (had.insert(key[i]).second) q.push_back(Rank(0, (int)i));
    }
    const auto rank = [&](Search &S) {
      for (size_t i = 0; i < q.size(); i++) { if (i % 16 == 0) check_interrupt(); q[i].first = -S.screen(n[q[i].second], key[q[i].second]); }
      std::sort(q.begin(), q.end());
    };
    if (rough && (int)q.size() > 3 * top) { rank(*rough); q.resize(3 * top); }
    rank(*this);
    std::vector<Tree> o;
    for (size_t i = 0; i < q.size() && (int)i < top; i++) o.push_back(n[q[i].second]);
    return o;
  }

  bool place(const Tree &T, int v) const { return v != T.root && T.v[v].parent != -2 && (O.outgroup < 0 || T.v[v].tip != O.outgroup); }
  std::vector<Tree> neighbours(const Tree &T, int parents) const {
    std::vector<Tree> out;
    const int V = (int)T.v.size(), K = (int)T.genomes.size();
    for (int v = 0; v < V; v++) if (T.v[v].tip <= -2) {           // move a source
      Tree B = T;
      remove_leaf(B, v);
      for (int e = 0; e < V; e++) if (e != v && place(B, e)) {
        Tree N = B;
        insert_leaf(N, e, T.v[v].tip, T.v[v].length);
        renumber(N); out.push_back(N);
      }
    }
    if (K > 1) {                                                  // move two sources of one parent together
      const std::vector<Diploids> c = closest(T);
      std::vector<int> at(K, -1);
      for (int v = 0; v < V; v++) if (T.v[v].tip <= -2) at[-2 - T.v[v].tip] = v;
      for (int a = 0; a < K; a++) for (int b = a + 1; b < K; b++) if (c[a] == c[b]) {
        Tree B = T;
        remove_leaf(B, at[a]); remove_leaf(B, at[b]);
        for (int e = 0; e < V; e++) if (e != at[a] && e != at[b] && place(B, e)) for (int first = 0; first < 2; first++) {
          Tree N = B;
          const int x = first ? at[b] : at[a], y = first ? at[a] : at[b];
          insert_leaf(N, e, T.v[x].tip, T.v[x].length);
          insert_leaf(N, N.v[e].parent, T.v[y].tip, T.v[y].length); // one after the other, x is closer
          renumber(N); out.push_back(N);
        }
      }
    }
    if (O.move_diploids) for (int v = 0; v < V; v++) {            // nearest neighbour interchange
      const int p = T.v[v].parent;
      if (T.v[v].left < 0 || p < 0) continue;
      const int s = T.v[p].left == v ? T.v[p].right : T.v[p].left;
      if (T.v[s].tip == O.outgroup && O.outgroup >= 0) continue;
      for (int side = 0; side < 2; side++) {
        Tree N = T;
        const int c = side ? N.v[v].right : N.v[v].left;
        if (side) N.v[v].right = s; else N.v[v].left = s;
        if (N.v[p].left == s) N.v[p].left = c; else N.v[p].right = c;
        N.v[c].parent = p; N.v[s].parent = v;
        renumber(N); out.push_back(N);
      }
    }
    for (int a = 0; a < K; a++) for (int b = 0; b < K; b++) if (a != b && T.genomes[a] > 1) {
      Tree N = T;
      N.genomes[a]--; N.genomes[b]++; out.push_back(N);
    }
    return only(out, parents);
  }
  static bool has(const Tree &T, const Diploids &d) {
    const std::vector<Diploids> c = closest(T);
    return std::find(c.begin(), c.end(), d) != c.end();
  }
  const Diploids *without;                                         // only trees without this parent
  std::vector<Tree> only(const std::vector<Tree> &x, int parents) const {
    if (parents < 1 && !without && most < 1) return x;
    std::vector<Tree> o;
    for (size_t i = 0; i < x.size(); i++) {
      const int p = count_parents(x[i]);
      if ((parents < 1 || p == parents) && (most < 1 || p <= most) && !(without && has(x[i], *without))) o.push_back(x[i]);
    }
    return o;
  }
  Fit climb(Fit f, int parents) {
    for (int it = 0; it < 500; it++) {
      const std::vector<Tree> n = best_of(neighbours(f.tree, parents), O.top);
      int best = -1;
      Fit g;
      for (size_t i = 0; i < n.size(); i++) { const Fit &x = remember(n[i]); if (x.score > f.score + 1e-4 && (best < 0 || x.score > g.score)) { g = x; best = (int)i; } }
      if (best < 0) break;
      f = g;
    }
    return f;
  }
  // ---- all numbers of parents ----
  // The best trees with `parents` different parents and `sources` sources
  typedef std::pair<int, int> Class;
  std::map<Class, std::vector<Fit>> best;

  static void insertions(const Tree &B, int genomes, const Search &S, std::vector<Tree> &out) {
    const int K = (int)B.genomes.size();
    for (int a = 0; a < std::max(1, K); a++) {
      if (K && B.genomes[a] < 2) continue;
      for (int half = 0; half < 2; half++) {                       // one genome, or half of them
        const int take = half ? (K ? B.genomes[a] / 2 : 0) : 1;
        if (half && take < 2) continue;
        for (int e = 0; e < (int)B.v.size(); e++) if (S.place(B, e)) {
          Tree T = B;
          if (K) { T.genomes[a] -= take; T.genomes.push_back(take); } else T.genomes.assign(1, genomes);
          insert_leaf(T, e, -2 - K, 0.5);
          renumber(T); out.push_back(T);
        }
      }
    }
  }
  // Looks for better trees of a class from the given ones. True if it found one.
  bool improve(Class c, std::vector<Tree> start) {
    std::vector<Tree> n;
    for (size_t i = 0; i < start.size(); i++) if ((int)start[i].genomes.size() == c.second) n.push_back(start[i]);
    n = best_of(only(n, c.first), 2 * O.top);
    if (n.empty()) return false;
    std::vector<Fit> f;
    for (size_t i = 0; i < n.size(); i++) f.push_back(remember(n[i]));
    std::stable_sort(f.begin(), f.end(), better);
    if ((int)f.size() > O.keep) f.resize(O.keep);
    std::vector<Fit> &b = best[c];
    const double had = b.empty() ? -1e300 : b[0].score;
    const size_t m = f.size();
    for (size_t i = 0; i < m; i++) f.push_back(climb(f[i], c.first));
    b.insert(b.end(), f.begin(), f.end());
    std::stable_sort(b.begin(), b.end(), better);
    std::vector<Fit> u;                                            // without duplicates
    std::set<std::string> seen;
    for (size_t i = 0; i < b.size() && (int)u.size() < O.keep; i++) if (seen.insert(Flat(b[i].tree).name.back()).second) u.push_back(b[i]);
    b = u;
    return b[0].score > had + 1e-3;
  }
  static bool better(const Fit &a, const Fit &b) { return a.score > b.score; }
  std::vector<Tree> starts(Class c, const Tree &diploids, int genomes) const {
    std::vector<Tree> t;
    const Class less[] = {Class(c.first - 1, c.second - 1), Class(c.first, c.second - 1)};
    const Class same[] = {Class(c.first - 1, c.second), Class(c.first + 1, c.second)};
    if (c.second == 1) insertions(diploids, genomes, *this, t);
    for (int j = 0; j < 2; j++) {
      std::map<Class, std::vector<Fit>>::const_iterator f = best.find(less[j]);
      if (f != best.end()) for (size_t i = 0; i < f->second.size(); i++) insertions(f->second[i].tree, genomes, *this, t);
      f = best.find(same[j]);
      if (f != best.end()) for (size_t i = 0; i < f->second.size(); i++) { const std::vector<Tree> n = neighbours(f->second[i].tree, c.first); t.insert(t.end(), n.begin(), n.end()); }
    }
    return t;
  }
  // For every source of the tree: the best of all trees tried so far in which
  // its parent is a parent, and the best one of those in which it is not.
  std::vector<Tree> rivals(const Tree &T) const {
    const std::vector<Diploids> own = closest(T);
    std::vector<const Fit *> r(2 * own.size(), (const Fit *)0);
    for (std::unordered_map<std::string, Fit>::const_iterator f = fitted.begin(); f != fitted.end(); ++f) {
      const std::vector<Diploids> c = closest(f->second.tree);
      for (size_t k = 0; k < own.size(); k++) {
        const Fit *&x = r[2 * k + (std::find(c.begin(), c.end(), own[k]) == c.end())];
        if (!x || f->second.score > x->score || (f->second.score == x->score && f->first < Flat(x->tree).name.back())) x = &f->second;
      }
    }
    std::vector<Tree> t;
    for (size_t i = 0; i < r.size(); i++) t.push_back(r[i] ? r[i]->tree : Tree());
    return t;
  }
  // The best trees tried so far that do not have this parent.
  std::vector<Tree> best_without(const Diploids &parent, size_t n) const {
    std::vector<std::pair<double, std::string>> q;
    for (std::unordered_map<std::string, Fit>::const_iterator f = fitted.begin(); f != fitted.end(); ++f) if (!has(f->second.tree, parent)) q.push_back(std::make_pair(-f->second.score, f->first));
    std::sort(q.begin(), q.end());
    std::vector<Tree> t;
    for (size_t i = 0; i < q.size() && i < n; i++) t.push_back(fitted.find(q[i].second)->second.tree);
    return t;
  }
  // The best tree without a parent, starting from the given trees.
  Fit rival(const std::vector<Tree> &start, const Diploids &parent) {
    without = &parent;
    Fit f;
    f.score = -1e300;
    const std::vector<Tree> n = best_of(only(start, 0), O.top);
    for (size_t i = 0; i < n.size(); i++) { const Fit &x = remember(n[i]); if (x.score > f.score) f = x; }
    if (f.score > -1e299) f = climb(f, 0);
    without = 0;
    return f;
  }
  double score(int parents) const {
    double x = -1e300;
    for (std::map<Class, std::vector<Fit>>::const_iterator f = best.begin(); f != best.end(); ++f) if (f->first.first == parents && !f->second.empty()) x = std::max(x, f->second[0].score);
    return x;
  }
  double score(Class c) const {
    const std::map<Class, std::vector<Fit>>::const_iterator f = best.find(c);
    return f == best.end() || f->second.empty() ? -1e300 : f->second[0].score;
  }
  // Genomes of one parent that separated long ago are different sources. One
  // source more than parents is always tried, and more as long as this helps.
  bool more(int p, int k, int genomes) const {
    return k <= genomes && (k <= p + 1 || score(Class(p, k)) > -1e299 || score(Class(p, k - 1)) > score(Class(p, k - 2)) + 0.5);
  }
  // Up to `most` parents; one more only if the last one gained more than `stop`.
  bool extend(int p, const Tree &diploids, int genomes) {          // with p parents
    for (int k = p; more(p, k, genomes); k++) improve(Class(p, k), starts(Class(p, k), diploids, genomes));
    return score(p) > -1e299;
  }
  int run(const Tree &diploids, int genomes, int most, double stop) {
    int top = 0;
    for (int p = 1; p <= most; p++) {
      if (!extend(p, diploids, genomes)) break;
      top = p;
      if (p > 1 && !(score(p) > score(p - 1) + stop)) break;
    }
    for (int round = 0; round < 2; round++) {                      // down and up again
      bool any = false;
      for (int j = 1; j < 2 * top; j++) {
        const int p = j < top ? top - j : j - top + 1;
        for (int k = p; more(p, k, genomes); k++) any = improve(Class(p, k), starts(Class(p, k), diploids, genomes)) || any;
      }
      if (!any) break;
    }
    return top;
  }
};

// ---- from and to R ----
std::vector<RawTree> read_trees(SEXP x, int nd) {                         // list(parent, group, locus, weight, weight of the locus)
  if (Rf_length(x) != 5) throw std::runtime_error("internal error: wrong gene trees");
  const int n = Rf_length(VECTOR_ELT(x, 0));
  for (int i = 1; i < 5; i++) if (Rf_length(VECTOR_ELT(x, i)) != n) throw std::runtime_error("internal error: wrong gene trees");
  std::vector<RawTree> t(n);
  for (size_t i = 0; i < t.size(); i++) {
    SEXP p = VECTOR_ELT(VECTOR_ELT(x, 0), i), g = VECTOR_ELT(VECTOR_ELT(x, 1), i);
    t[i].parent.assign(INTEGER(p), INTEGER(p) + Rf_length(p));
    t[i].group.assign(INTEGER(g), INTEGER(g) + Rf_length(g));
    t[i].locus = INTEGER(VECTOR_ELT(x, 2))[i];
    t[i].weight = REAL(VECTOR_ELT(x, 3))[i];
    t[i].locus_weight = REAL(VECTOR_ELT(x, 4))[i];
    for (size_t j = 0; j < t[i].group.size(); j++) if (t[i].group[j] < -10000 || t[i].group[j] >= nd) throw std::runtime_error("internal error: unknown species in a gene tree");
  }
  return t;
}
Tree read_tree(SEXP x, int nd) {                                          // list(left, right, tip, length, genomes), postorder
  Tree T;
  const int n = Rf_length(VECTOR_ELT(x, 0));
  for (int i = 0; i < n; i++) {
    const double len = REAL(VECTOR_ELT(x, 3))[i];
    T.v.push_back(Node{INTEGER(VECTOR_ELT(x, 0))[i], INTEGER(VECTOR_ELT(x, 1))[i], -1, INTEGER(VECTOR_ELT(x, 2))[i], ISNAN(len) ? 1 : len});
  }
  const std::runtime_error bad("internal error: wrong species tree");
  const int sources = Rf_length(VECTOR_ELT(x, 4));
  std::vector<char> seen(nd + sources, 0);
  for (int i = 0; i < n; i++) {
    const int l = T.v[i].left, r = T.v[i].right, tip = T.v[i].tip;
    if (l < 0 && r < 0) {
      const int k = tip >= 0 ? tip : nd - 2 - tip;
      if (tip == -1 || tip >= nd || k >= nd + sources || seen[k]++) throw bad;
    } else {
      if (l < 0 || r < 0 || l >= i || r >= i || l == r || T.v[l].parent >= 0 || T.v[r].parent >= 0) throw bad;
      T.v[l].parent = T.v[r].parent = i;
    }
  }
  for (int i = 0; i < n - 1; i++) if (T.v[i].parent < 0) throw bad;
  if (n < 1) throw bad;
  T.root = n - 1;
  T.genomes.assign(INTEGER(VECTOR_ELT(x, 4)), INTEGER(VECTOR_ELT(x, 4)) + Rf_length(VECTOR_ELT(x, 4)));
  return T;
}
SEXP named(SEXP list, const char *const *names) {
  const int n = Rf_length(list);
  SEXP nm = PROTECT(Rf_allocVector(STRSXP, n));
  for (int i = 0; i < n; i++) SET_STRING_ELT(nm, i, Rf_mkChar(names[i]));
  Rf_setAttrib(list, R_NamesSymbol, nm);
  UNPROTECT(1);
  return list;
}
SEXP write_fit(const Fit &f) {
  static const char *const nm[] = {"left", "right", "tip", "length", "genomes", "loglik", "score", "parents", "locus", "lead"};
  Tree T = f.tree;
  if (!f.known.empty()) for (size_t i = 0; i < T.v.size(); i++) if (!f.known[i]) T.v[i].length = NA_REAL;
  renumber(T);
  const int n = (int)T.v.size();
  SEXP x = PROTECT(Rf_allocVector(VECSXP, 10));
  for (int j = 0; j < 3; j++) SET_VECTOR_ELT(x, j, Rf_allocVector(INTSXP, n));
  SET_VECTOR_ELT(x, 3, Rf_allocVector(REALSXP, n));
  for (int i = 0; i < n; i++) {
    INTEGER(VECTOR_ELT(x, 0))[i] = T.v[i].left; INTEGER(VECTOR_ELT(x, 1))[i] = T.v[i].right;
    INTEGER(VECTOR_ELT(x, 2))[i] = T.v[i].tip; REAL(VECTOR_ELT(x, 3))[i] = T.v[i].length;
  }
  SET_VECTOR_ELT(x, 4, Rf_allocVector(INTSXP, T.genomes.size()));
  for (size_t i = 0; i < T.genomes.size(); i++) INTEGER(VECTOR_ELT(x, 4))[i] = T.genomes[i];
  SET_VECTOR_ELT(x, 5, Rf_ScalarReal(f.loglik)); SET_VECTOR_ELT(x, 6, Rf_ScalarReal(f.score)); SET_VECTOR_ELT(x, 7, Rf_ScalarInteger(f.parents));
  SET_VECTOR_ELT(x, 8, Rf_allocVector(REALSXP, f.locus.size()));
  for (size_t i = 0; i < f.locus.size(); i++) REAL(VECTOR_ELT(x, 8))[i] = f.locus[i];
  SET_VECTOR_ELT(x, 9, Rf_allocVector(REALSXP, f.lead.size()));
  for (size_t i = 0; i < f.lead.size(); i++) REAL(VECTOR_ELT(x, 9))[i] = f.lead[i];
  named(x, nm);
  UNPROTECT(1);
  return x;
}
// control: eps, ref, prior, longest, per, outgroup, top, keep, move_diploids, max_states
Options read_control(SEXP x, Settings &s) {
  if (Rf_length(x) != 10) throw std::runtime_error("internal error: wrong settings");
  const double *c = REAL(x);
  s.eps = c[0]; s.ref = c[1]; s.max_states = (size_t)c[9];
  Options o;
  o.prior = c[2]; o.longest = c[3]; o.tol = 1e-3; o.per = (int)c[4]; o.outgroup = (int)c[5]; o.top = (int)c[6]; o.keep = (int)c[7]; o.move_diploids = c[8] != 0;
  return o;
}
// The final numbers: fewer states are left out, and which ones depends on the fitted lengths.
Fit polish(const std::vector<RawTree> &t, int ndip, const Settings &s, const Options &o, Fit f) {
  Settings fine = s;
  fine.eps = std::min(1e-5, s.eps / 10); fine.ref = 0; fine.max_states = 4 * s.max_states;
  std::unique_ptr<Data> D = make_data(t, ndip, fine);
  Search S(*D, o);
  check_interrupt();
  return S.fit(f.tree, 60);
}

}  // namespace

extern "C" {

// The best trees with 1, 2, ..., most different parents. A parent more is only
// tried if the one before improved the score by more than `stop`. With
// `most` = 0 only the tree of the diploids is searched.
SEXP C_coal_search(SEXP trees, SEXP ndip, SEXP start, SEXP genomes_, SEXP most_, SEXP stop_, SEXP control) {
  char errmsg[256] = "";
  SEXP ans = R_NilValue;
  PROTECT_INDEX ipx;
  PROTECT_WITH_INDEX(ans, &ipx);
  try {
    Settings s;
    const Options o = read_control(control, s);
    const std::vector<RawTree> t = read_trees(trees, Rf_asInteger(ndip));
    const int nd = Rf_asInteger(ndip), genomes = Rf_asInteger(genomes_), most = std::min(genomes, Rf_asInteger(most_));
    std::vector<Fit> out;
    // Two searches: a quick one that leaves out too many states if branches are
    // short, so it can miss the best tree, and an exact one that starts from its
    // trees. The exact one takes long for a number of parents that does not fit
    // at all, so it is only used for those that are not much worse than the best.
    Settings rough = s;
    rough.ref = 1;
    const std::unique_ptr<Data> Dq = make_data(t, nd, rough), De = make_data(t, nd, s);
    Search quick(*Dq, o), exact(*De, o);
    exact.rough = &quick;
    quick.most = exact.most = most;
    const Tree T0 = read_tree(start, nd);
    if (most < 1) out.push_back(polish(t, nd, s, o, quick.climb(quick.remember(T0), 0)));
    else {
      const double stop = Rf_asReal(stop_), near = 12;
      typedef Search::Class Class;
      std::vector<char> searched(most + 2, 0);
      std::vector<double> score(most + 2, -1e300);
      int top = quick.run(T0, genomes, most, stop);
      for (;;) {
        double most_likely = -1e300;
        for (int p = 1; p <= top; p++) {
          if (score[p] < -1e299) for (int k = p; k <= genomes; k++) {
            const std::vector<Fit> &f = quick.best[Class(p, k)];
            if (!f.empty()) score[p] = std::max(score[p], exact.remember(f[0].tree).score);
          }
          most_likely = std::max(most_likely, score[p]);
        }
        bool any = false;
        for (int p = 1; p <= top; p++) if (!searched[p] && score[p] > most_likely - near) {
          for (int k = p; k <= genomes; k++) {
            std::vector<Tree> n;
            const std::vector<Fit> &f = quick.best[Class(p, k)];
            for (size_t i = 0; i < f.size(); i++) n.push_back(f[i].tree);
            exact.improve(Class(p, k), n);
          }
          searched[p] = 1;
          any = true;
        }
        // the best trees with other numbers of parents or sources can lead to better ones
        if (any) for (int j = 1; j < 2 * top; j++) {                // up and down
          const int p = j <= top ? j : 2 * top - j;
          if (searched[p]) for (int k = p; exact.more(p, k, genomes); k++) exact.improve(Class(p, k), exact.starts(Class(p, k), T0, genomes));
        }
        for (int p = 1; p <= top; p++) if (searched[p]) score[p] = std::max(score[p], exact.score(p));
        // the quick search may have stopped too early
        if (top == most || (top > 1 && !(score[top] > score[top - 1] + stop)) || !quick.extend(top + 1, T0, genomes)) break;
        top++;
      }
      std::map<std::string, Fit> done;                             // sorted, so that ties do not depend on the computer
      const auto polished = [&](const Tree &T) -> const Fit & {
        const std::string key = Flat(T).name.back();
        const std::map<std::string, Fit>::iterator f = done.find(key);
        if (f != done.end()) return f->second;
        return done[key] = polish(t, nd, s, o, exact.fit_again(T, quick));
      };
      for (int p = 1; p <= top; p++) {
        Fit b;
        b.score = -1e300;
        for (int k = p; k <= genomes; k++) {
          const std::vector<Fit> &f = searched[p] ? exact.best[Class(p, k)] : quick.best[Class(p, k)];
          for (size_t i = 0; i < f.size() && (searched[p] ? f[i].score > score[p] - 3 : i < 1); i++) {
            const Fit x = searched[p] ? polished(f[i].tree) : exact.remember(f[i].tree);
            if (x.score > b.score + 1e-6) b = x;
          }
        }
        out.push_back(b);
      }
      // Support for the parents of the best tree. This tries many other trees; if
      // one of them is better than the best one so far, it takes its place.
      for (int round = 0; ; round++) {
        size_t best = 0;
        for (size_t i = 1; i < out.size(); i++) if (out[i].score > out[best].score) best = i;
        Fit &b = out[best];
        const std::vector<Diploids> own = closest(b.tree);
        const std::vector<Tree> re = exact.rivals(b.tree), rq = quick.rivals(b.tree);
        b.lead.clear();
        for (size_t k = 0; k < own.size(); k++) {
          double x[2] = {b.score, -1e300};
          for (int j = 0; j < 2; j++) { const Tree &T = (j ? rq : re)[2 * k]; if (!T.v.empty()) x[0] = std::max(x[0], polished(T).score); }
          std::vector<Tree> n = quick.neighbours(b.tree, 0);
          if (!re[2 * k + 1].v.empty()) n.push_back(re[2 * k + 1]);
          if (!rq[2 * k + 1].v.empty()) n.push_back(rq[2 * k + 1]);
          const Fit q = quick.rival(n, own[k]);
          if (q.score > -1e299) {
            n.assign(1, q.tree);
            if (!re[2 * k + 1].v.empty()) n.push_back(re[2 * k + 1]);
            Fit e = exact.remember(q.tree);
            if (n.size() > 1) { const Fit &x2 = exact.remember(n[1]); if (x2.score > e.score) e = x2; }
            if (e.score > x[0] - near) {                           // otherwise it is clear enough
              exact.rival(n, own[k]);
              n = exact.best_without(own[k], 8);
            } else n.assign(1, e.tree);
            for (size_t i = 0; i < n.size(); i++) x[1] = std::max(x[1], polished(n[i]).score);
          }
          b.lead.push_back(x[0] - x[1]);
        }
        if (round == 4) break;
        const double had = b.score;
        double now = had;
        for (std::map<std::string, Fit>::const_iterator f = done.begin(); f != done.end(); ++f) {
          const size_t p = (size_t)f->second.parents;
          if (p == out.size() + 1 && (int)p <= most) { out.push_back(f->second); now = std::max(now, f->second.score); }
          else if (p >= 1 && p <= out.size() && f->second.score > out[p - 1].score + 1e-6) { out[p - 1] = f->second; now = std::max(now, f->second.score); }
        }
        if (!(now > had + 1e-6)) break;
      }
    }
    REPROTECT(ans = Rf_allocVector(VECSXP, out.size()), ipx);
    for (size_t i = 0; i < out.size(); i++) SET_VECTOR_ELT(ans, i, write_fit(out[i]));
  } catch (std::exception &e) { std::snprintf(errmsg, sizeof(errmsg), "%s", e.what()); }
  UNPROTECT(1);
  if (errmsg[0]) Rf_error("%s", errmsg);
  return ans;
}

// One tree: list(fit, posterior per gene tree, weight per gene tree). With
// `fit` = FALSE the given branch lengths are used.
SEXP C_coal_tree(SEXP trees, SEXP ndip, SEXP tree, SEXP fit_, SEXP control) {
  static const char *const nm[] = {"fit", "posterior", "share"};
  char errmsg[256] = "";
  SEXP ans = PROTECT(Rf_allocVector(VECSXP, 3));
  try {
    Settings s;
    const Options o = read_control(control, s);
    const std::vector<RawTree> t = read_trees(trees, Rf_asInteger(ndip));
    const Tree T = read_tree(tree, Rf_asInteger(ndip));
    std::unique_ptr<Data> D = make_data(t, Rf_asInteger(ndip), s);
    Search S(*D, o);
    Fit f;
    std::vector<std::vector<double>> post;
    std::vector<double> share;
    {
      const Flat x(T);
      std::unique_ptr<Compiled> m = D->compile(x, capacity(T, o.per));
      if (Rf_asLogical(fit_)) { f = S.fit(T, 60); }
      else { f.loglik = m->eval(x.length, &f.locus, 0); f.score = f.loglik; f.tree = T; f.parents = count_parents(T); }
      std::vector<double> len;
      for (int i = 0; i < x.size(); i++) len.push_back(f.tree.v[x.id[i]].length);
      if (!T.genomes.empty()) m->assign(len, post, share);
    }
    SET_VECTOR_ELT(ans, 0, write_fit(f));
    SET_VECTOR_ELT(ans, 1, Rf_allocVector(VECSXP, post.size()));
    const int K = (int)T.genomes.size();
    for (size_t i = 0; i < post.size(); i++) {
      const int n = (int)post[i].size() / K;
      SEXP m = Rf_allocMatrix(REALSXP, n, K);
      SET_VECTOR_ELT(VECTOR_ELT(ans, 1), i, m);
      for (int a = 0; a < n; a++) for (int k = 0; k < K; k++) REAL(m)[a + n * k] = post[i][a * K + k];
    }
    SET_VECTOR_ELT(ans, 2, Rf_allocVector(REALSXP, share.size()));
    for (size_t i = 0; i < share.size(); i++) REAL(VECTOR_ELT(ans, 2))[i] = share[i];
    named(ans, nm);
  } catch (std::exception &e) { std::snprintf(errmsg, sizeof(errmsg), "%s", e.what()); }
  UNPROTECT(1);
  if (errmsg[0]) Rf_error("%s", errmsg);
  return ans;
}

// Simulates one gene tree per row of `design` (alleles of every diploid species,
// alleles of every accession of the polyploid, number of internal nodes):
// list(parent, group).
// Short branches are collapsed until the tree has as few nodes as asked for.
SEXP C_coal_simulate(SEXP tree, SEXP ndip, SEXP per_, SEXP design) {
  static const char *const nm[] = {"parent", "group"};
  char errmsg[256] = "";
  const int L = Rf_nrows(design), nd = Rf_asInteger(ndip), na = Rf_ncols(design) - 1 - nd, per = Rf_asInteger(per_);
  SEXP ans = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(ans, 0, Rf_allocVector(VECSXP, L));
  SET_VECTOR_ELT(ans, 1, Rf_allocVector(VECSXP, L));
  GetRNGstate();
  try {
    const Tree T = read_tree(tree, nd);
    const Flat f(T);
    std::vector<int> slot;                                        // genome copies -> source
    for (size_t i = 0; i < T.genomes.size(); i++) for (int j = 0; j < T.genomes[i] * per; j++) slot.push_back((int)i);
    for (int l = 0; l < L; l++) {
      const int want = INTEGER(design)[l + L * (nd + na)];
      std::vector<int> group;
      std::vector<std::vector<int>> at(f.size()), start(nd), pol(T.genomes.size());
      for (int s = 0; s < nd; s++) for (int j = 0; j < INTEGER(design)[l + L * s]; j++) { start[s].push_back((int)group.size()); group.push_back(s); }
      for (int acc = 0; acc < na; acc++) {
        std::vector<int> free = slot;
        for (int a = 0; a < INTEGER(design)[l + L * (nd + acc)]; a++) {
          if (free.empty()) throw std::runtime_error("more alleles of the polyploid than genomes");
          const int i = std::min((int)(unif_rand() * free.size()), (int)free.size() - 1);
          pol[free[i]].push_back((int)group.size()); group.push_back(-1 - acc);
          free[i] = free.back(); free.pop_back();
        }
      }
      const int n = (int)group.size();
      std::vector<int> parent(n, -1);
      std::vector<double> age(n, 0.0), base(f.size(), 0.0);
      for (int v = 0; v < f.size(); v++) {
        std::vector<int> &x = at[v];
        if (f.tip[v] >= 0) x = start[f.tip[v]]; else if (f.tip[v] <= -2) x = pol[-2 - f.tip[v]];
        else { x = at[f.left[v]]; x.insert(x.end(), at[f.right[v]].begin(), at[f.right[v]].end()); base[v] = std::max(base[f.left[v]] + f.length[f.left[v]], base[f.right[v]] + f.length[f.right[v]]); }
        double t = 0;
        while (x.size() > 1) {
          t += exp_rand() / (x.size() * (x.size() - 1) / 2.0);
          if (v < f.size() - 1 && t > f.length[v]) break;
          const int node = (int)parent.size();
          parent.push_back(-1); age.push_back(base[v] + t);
          for (int j = 0; j < 2; j++) {
            const int i = std::min((int)(unif_rand() * x.size()), (int)x.size() - 1);
            parent[x[i]] = node; x[i] = x.back(); x.pop_back();
          }
          x.push_back(node);
        }
      }
      // collapse the shortest internal branches
      int have = (int)parent.size() - n;
      if (want > 0 && have > want) {
        std::vector<std::pair<double, int>> len;
        for (int v = n; v < (int)parent.size(); v++) if (parent[v] >= 0) len.push_back(std::make_pair(age[parent[v]] - age[v], v));
        std::sort(len.begin(), len.end());
        std::vector<char> gone(parent.size(), 0);
        for (int i = 0; i < have - want && i < (int)len.size(); i++) gone[len[i].second] = 1;
        std::vector<int> id(parent.size(), -1);
        int next = 0;
        for (size_t v = 0; v < parent.size(); v++) if (!gone[v]) id[v] = next++;
        std::vector<int> p2;
        for (size_t v = 0; v < parent.size(); v++) if (!gone[v]) { int p = parent[v]; while (p >= 0 && gone[p]) p = parent[p]; p2.push_back(p < 0 ? -1 : id[p]); }
        parent = p2;
      }
      SEXP p = Rf_allocVector(INTSXP, parent.size());
      SET_VECTOR_ELT(VECTOR_ELT(ans, 0), l, p);
      std::copy(parent.begin(), parent.end(), INTEGER(p));
      SEXP g = Rf_allocVector(INTSXP, n);
      SET_VECTOR_ELT(VECTOR_ELT(ans, 1), l, g);
      std::copy(group.begin(), group.end(), INTEGER(g));
    }
    named(ans, nm);
  } catch (std::exception &e) { std::snprintf(errmsg, sizeof(errmsg), "%s", e.what()); }
  PutRNGstate();
  UNPROTECT(1);
  if (errmsg[0]) Rf_error("%s", errmsg);
  return ans;
}

}
