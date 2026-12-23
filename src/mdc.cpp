// PolyploidNet: MDC species-tree search (dynamic programming over clusters,
// after Than & Nakhleh 2009, combined with subtree pruning and regrafting).
#include "mdc.h"
#include <limits>

static const double INF = std::numeric_limits<double>::infinity();

static void check_interrupt_fn(void *) { R_CheckUserInterrupt(); }
void check_interrupt() {
  if (!R_ToplevelExec(check_interrupt_fn, NULL)) throw std::runtime_error("interrupted by the user");
}

// ---- solver --------------------------------------------------------------------

template <int NW> class Solver {
  typedef Bits<NW> B;

  // A gene tree with single-species clades collapsed to one node and nodes
  // with one non-empty child removed; children come before their parent.
  struct CTree {
    double w;
    std::vector<int> par;
    std::vector<B> set;     // species below the node
    std::vector<B> up;      // species with an allele outside the node
    std::vector<char> internal;
  };

  std::vector<CTree> trees;
  std::unordered_map<B, double, BitsHash<NW> > cache;
  std::vector<char> in;
  std::vector<int> nin, nout, stamp;
  int stamp_id;
  int nsp;
  MdcOptions opt;
  B present;

  void compact(const GeneTree &g, const int *sp) {
    const int n = (int)g.parent.size();
    std::vector<B> S(n);
    std::vector<int> size1(n, -1);                // the species if |S| == 1
    std::vector<std::vector<int> > kids(n);
    std::vector<int> rep(n, -1);                  // compact node, if |S| >= 2
    CTree t; t.w = g.weight;
    for (int v = 0; v < n; v++) {
      if (g.leaf[v] >= 0) { int s = sp[g.leaf[v]]; if (s >= 0) S[v].set(s); }
      int c = S[v].count();
      if (c == 0) continue;
      if (c == 1) size1[v] = S[v].first();
      else if (kids[v].size() == 1) rep[v] = rep[kids[v][0]];
      else {
        std::vector<int> ch;
        B seen;                                   // single-species children
        for (size_t k = 0; k < kids[v].size(); k++) {
          int u = kids[v][k];
          if (size1[u] >= 0) {
            if (seen.test(size1[u])) continue;
            seen.set(size1[u]);
            t.par.push_back(-1); t.set.push_back(S[u]); t.internal.push_back(0);
            ch.push_back((int)t.par.size() - 1);
          } else ch.push_back(rep[u]);
        }
        t.par.push_back(-1); t.set.push_back(S[v]); t.internal.push_back(1);
        rep[v] = (int)t.par.size() - 1;
        for (size_t k = 0; k < ch.size(); k++) t.par[ch[k]] = rep[v];
      }
      int p = g.parent[v];
      if (p >= 0) { S[p] = S[p] | S[v]; kids[p].push_back(v); }
    }
    present = present | S[n - 1];
    const int m = (int)t.par.size();
    if (m == 0) return;                           // at most one species: no cost
    // species outside each node
    t.up.assign(m, B());
    std::vector<std::vector<int> > ck(m);
    for (int i = 0; i < m; i++) if (t.par[i] >= 0) ck[t.par[i]].push_back(i);
    for (int v = m - 1; v >= 0; v--) {
      for (size_t a = 0; a < ck[v].size(); a++) {
        B u = t.up[v];
        for (size_t b = 0; b < ck[v].size(); b++) if (a != b) u = u | t.set[ck[v][b]];
        t.up[ck[v][a]] = u;
      }
    }
    trees.push_back(t);
    if ((int)in.size() < m) { in.resize(m); nin.resize(m); nout.resize(m); stamp.resize(m, 0); }
  }

  double extra(const CTree &t, const B &A) {
    const int m = (int)t.par.size();
    int cnt = 0;
    if (!opt.unrooted) {
      stamp_id++;
      // parents come last, so in[parent] is known when going backwards
      for (int v = m - 1; v >= 0; v--) {
        in[v] = t.set[v].subset_of(A);
        if (!in[v]) continue;
        int p = t.par[v];
        if (p < 0) return 0;
        if (!in[p] && stamp[p] != stamp_id) { stamp[p] = stamp_id; cnt++; }
      }
    } else {
      for (int v = 0; v < m; v++) { nin[v] = 0; nout[v] = 0; }
      for (int v = 0; v < m; v++) {
        int p = t.par[v];
        if (p < 0) continue;
        if (t.set[v].subset_of(A)) nin[p]++; else nout[p]++;
        if (t.internal[v]) { if (t.up[v].subset_of(A)) nin[v]++; else nout[v]++; }
      }
      for (int v = 0; v < m; v++) if (nout[v] >= 2 && nin[v] >= 1) cnt++;
    }
    return cnt > 1 ? cnt - 1 : 0;
  }

 public:
  Solver(const std::vector<GeneTree> &gt, const int *sp, int nsp_, const MdcOptions &o)
    : stamp_id(0), nsp(nsp_), opt(o) {
    for (size_t i = 0; i < gt.size(); i++) compact(gt[i], sp);
  }

  const B &species() const { return present; }

  double cost(const B &A) {
    typename std::unordered_map<B, double, BitsHash<NW> >::iterator it = cache.find(A);
    if (it != cache.end()) return it->second;
    double x = 0;
    for (size_t i = 0; i < trees.size(); i++) x += trees[i].w * extra(trees[i], A);
    cache[A] = x;
    return x;
  }

 private:
  // ---- a sub-problem: the best tree on the species set X -----------------------
  // (cost of X itself not included)
  struct Sub { double score; SpTree tree; bool exact; double n_opt; std::vector<SpTree> alt; };

  static SpTree merge(const SpTree &a, const SpTree &b) {
    SpTree r = a;
    const int off = a.size();
    for (int i = 0; i < b.size(); i++) {
      r.parent.push_back(b.parent[i] < 0 ? -1 : b.parent[i] + off);
      r.left.push_back(b.left[i] < 0 ? -1 : b.left[i] + off);
      r.right.push_back(b.right[i] < 0 ? -1 : b.right[i] + off);
      r.species.push_back(b.species[i]);
    }
    r.root = r.join(a.root, b.root + off);
    return r;
  }

  static SpTree single(int s) { SpTree t; t.root = t.add_leaf(s); return t; }

  void node_sets(const SpTree &t, std::vector<B> &c) const {
    c.assign(t.size(), B());
    std::vector<int> st(1, t.root), order;
    while (!st.empty()) {
      int v = st.back(); st.pop_back(); order.push_back(v);
      if (t.left[v] >= 0) { st.push_back(t.left[v]); st.push_back(t.right[v]); }
    }
    for (size_t k = order.size(); k-- > 0;) {
      int v = order[k];
      if (t.left[v] < 0) c[v].set(t.species[v]);
      else c[v] = c[t.left[v]] | c[t.right[v]];
    }
  }

  double tree_cost(const SpTree &t) {
    std::vector<B> c; node_sets(t, c);
    std::vector<int> st(1, t.root);
    double x = 0;
    while (!st.empty()) {
      int v = st.back(); st.pop_back();
      if (v != t.root) x += cost(c[v]);
      if (t.left[v] >= 0) { st.push_back(t.left[v]); st.push_back(t.right[v]); }
    }
    return x;
  }

  SpTree greedy(const std::vector<int> &sp) {
    SpTree t;
    std::vector<int> node; std::vector<B> set;
    for (size_t i = 0; i < sp.size(); i++) {
      node.push_back(t.add_leaf(sp[i])); B b; b.set(sp[i]); set.push_back(b);
    }
    while (node.size() > 1) {
      size_t bi = 0, bj = 1; double best = INF;
      if (node.size() > 2) {
        for (size_t i = 0; i < node.size(); i++)
          for (size_t j = i + 1; j < node.size(); j++) {
            double c = cost(set[i] | set[j]) - 0.5 * (cost(set[i]) + cost(set[j]));
            if (c < best - EPS) { best = c; bi = i; bj = j; }
          }
      }
      node[bi] = t.join(node[bi], node[bj]); set[bi] = set[bi] | set[bj];
      node.erase(node.begin() + bj); set.erase(set.begin() + bj);
    }
    t.root = node[0];
    return t;
  }

  // Best single subtree-prune-and-regraft move; false if none improves.
  bool spr_step(SpTree &t, const B &X) {
    std::vector<B> c; node_sets(t, c);
    double best = -EPS; int bx = -1, by = -1;
    std::vector<int> st; std::vector<double> acc(t.size());
    const int n = t.size();
    for (int x = 0; x < n; x++) {
      if (x == t.root) continue;
      const int p = t.parent[x];
      const int s = (t.left[p] == x) ? t.right[p] : t.left[p];
      const B &cx = c[x];
      double base = 0;                       // change from removing x
      if (p != t.root) base -= cost(c[p]);
      else base -= cost(c[s]);               // s becomes the root of the rest
      for (int a = t.parent[p]; a >= 0 && a != t.root; a = t.parent[a])
        base += cost(c[a].minus(cx)) - cost(c[a]);
      const int top = (p == t.root) ? s : t.root;
      // walk the tree without x; acc = change on the ancestors of a node
      st.assign(1, top); acc[top] = 0;
      while (!st.empty()) {
        int y = st.back(); st.pop_back();
        if (y == p) { acc[s] = acc[p]; st.push_back(s); continue; }  // p is gone
        const B cy = c[y].minus(cx);
        double d;
        if (y == top) d = cost(X.minus(cx));
        else d = acc[y] + cost(cy | cx);
        if (y != s && base + d < best) { best = base + d; bx = x; by = y; }
        if (t.left[y] >= 0) {
          double a2 = (y == top) ? 0 : acc[y] + cost(cy | cx) - cost(cy);
          int ch[2] = {t.left[y], t.right[y]};
          for (int k = 0; k < 2; k++) if (ch[k] != x) { acc[ch[k]] = a2; st.push_back(ch[k]); }
        }
      }
    }
    if (bx < 0) return false;
    regraft(t, bx, by);
    return true;
  }

  static uint64_t next_random(uint64_t &x) {
    x += 0x9E3779B97F4A7C15ULL;
    uint64_t z = x;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }

  // One random subtree-prune-and-regraft move.
  static void random_spr(SpTree &t, uint64_t &rng) {
    const int n = t.size();
    for (int tries = 0; tries < 50; tries++) {
      int x = (int)(next_random(rng) % n), y = (int)(next_random(rng) % n);
      if (x == t.root || x == y || y == t.parent[x]) continue;
      bool inside = false;                 // y must not lie below x
      for (int a = y; a >= 0; a = t.parent[a]) if (a == x) { inside = true; break; }
      if (inside) continue;
      regraft(t, x, y);
      return;
    }
  }

  // Move the subtree at bx to the branch above by.
  static void regraft(SpTree &t, int bx, int by) {
    // the parent node p of bx is reused as the new node above by
    int p = t.parent[bx];
    int s = (t.left[p] == bx) ? t.right[p] : t.left[p];
    int g = t.parent[p];
    t.parent[s] = g;
    if (g >= 0) { if (t.left[g] == p) t.left[g] = s; else t.right[g] = s; } else t.root = s;
    int q = t.parent[by];
    t.left[p] = bx; t.right[p] = by; t.parent[p] = q; t.parent[by] = p;
    if (q >= 0) { if (t.left[q] == by) t.left[q] = p; else t.right[q] = p; } else t.root = p;
  }

  struct Split { int a, b; };

  // trees of cluster i from the table of optimal splits, at most `cap`
  void expand(int i, const std::vector<B> &cl, const std::vector<std::vector<Split> > &sp,
              size_t cap, std::unordered_map<int, std::vector<SpTree> > &memo) const {
    if (memo.count(i)) return;
    std::vector<SpTree> out;
    if (cl[i].count() == 1) out.push_back(single(cl[i].first()));
    else {
      for (size_t k = 0; k < sp[i].size() && out.size() < cap; k++) {
        expand(sp[i][k].a, cl, sp, cap, memo);
        expand(sp[i][k].b, cl, sp, cap, memo);
        const std::vector<SpTree> &ta = memo[sp[i][k].a], &tb = memo[sp[i][k].b];
        for (size_t x = 0; x < ta.size() && out.size() < cap; x++)
          for (size_t y = 0; y < tb.size() && out.size() < cap; y++)
            out.push_back(merge(ta[x], tb[y]));
      }
    }
    memo[i] = out;
  }

  void finish(Sub &r, int top, const std::vector<B> &cl, const std::vector<double> &nopt,
              const std::vector<std::vector<Split> > &sp, int max_trees) const {
    std::unordered_map<int, std::vector<SpTree> > memo;
    expand(top, cl, sp, (size_t)std::max(1, max_trees), memo);
    r.alt = memo[top];
    r.tree = r.alt[0];
    r.n_opt = nopt[top];
  }

  Sub solve_exact(const std::vector<int> &sp, int max_trees) {
    const int n = (int)sp.size();
    const uint32_t full = (uint32_t)((uint64_t(1) << n) - 1);
    std::vector<B> cl((size_t)full + 1);
    std::vector<double> c((size_t)full + 1, 0), best((size_t)full + 1, 0);
    for (uint32_t m = 1; m <= full; m++) {
      int low = __builtin_ctz(m);
      cl[m] = cl[m & (m - 1)]; cl[m].set(sp[low]);
      c[m] = (m == full) ? 0 : cost(cl[m]);
      if ((m & 0x3FFFF) == 0) check_interrupt();
    }
    for (uint32_t m = 1; m <= full; m++) {
      if ((m & (m - 1)) == 0) { best[m] = c[m]; continue; }
      const uint32_t low = m & (~m + 1), rest = m ^ low;
      double b = INF;
      // every split once: the part with the lowest leaf is low | s
      for (uint32_t s = (rest - 1) & rest;; s = (s - 1) & rest) {
        double x = best[low | s] + best[rest ^ s];
        if (x < b) b = x;
        if (s == 0) break;
      }
      best[m] = b + c[m];
      if ((m & 0xFFFF) == 0) check_interrupt();
    }
    // optimal splits (only where needed) and the number of optimal trees
    Sub r; r.exact = true; r.score = best[full];
    std::vector<std::vector<Split> > spl;
    std::vector<double> nopt;
    std::vector<B> cl2;
    std::unordered_map<uint32_t, int> id;
    exact_splits(full, best, c, cl, id, spl, nopt, cl2);
    finish(r, id[full], cl2, nopt, spl, max_trees);
    return r;
  }

  int exact_splits(uint32_t m, const std::vector<double> &best, const std::vector<double> &c,
                   const std::vector<B> &cl, std::unordered_map<uint32_t, int> &id,
                   std::vector<std::vector<Split> > &spl, std::vector<double> &nopt,
                   std::vector<B> &cl2) const {
    std::unordered_map<uint32_t, int>::iterator it = id.find(m);
    if (it != id.end()) return it->second;
    std::vector<Split> s0; double n0 = 0;
    if ((m & (m - 1)) == 0) n0 = 1;
    else {
      const uint32_t low = m & (~m + 1), rest = m ^ low;
      for (uint32_t s = (rest - 1) & rest;; s = (s - 1) & rest) {
        if (best[low | s] + best[rest ^ s] + c[m] <= best[m] + EPS) {
          Split x;
          x.a = exact_splits(low | s, best, c, cl, id, spl, nopt, cl2);
          x.b = exact_splits(rest ^ s, best, c, cl, id, spl, nopt, cl2);
          s0.push_back(x);
          n0 += nopt[x.a] * nopt[x.b];
        }
        if (s == 0) break;
      }
    }
    int k = (int)spl.size();
    spl.push_back(s0); nopt.push_back(n0); cl2.push_back(cl[m]);
    id[m] = k;
    return k;
  }

  void add_cluster(std::unordered_map<B, double, BitsHash<NW> > &set, const B &b, const B &X,
                   double w) const {
    B a = b & X;
    int n = a.count();
    if (n > 1 && !(a == X)) set[a] += w;
  }

  Sub solve_heuristic(const std::vector<int> &sp, const B &X, int max_trees,
                      const SpTree *start) {
    // clusters of the gene trees: the species below a node, and those with
    // all their alleles below it (and the other side, for unrooted trees)
    std::unordered_map<B, double, BitsHash<NW> > freq;
    for (size_t i = 0; i < trees.size(); i++) {
      const CTree &t = trees[i];
      for (size_t v = 0; v < t.par.size(); v++) {
        if (t.internal[v]) {
          add_cluster(freq, t.set[v], X, t.w);
          add_cluster(freq, t.set[v].minus(t.up[v]), X, t.w);
        }
        if (opt.unrooted && t.par[v] >= 0) {
          add_cluster(freq, t.up[v], X, t.w);
          add_cluster(freq, t.up[v].minus(t.set[v]), X, t.w);
        }
      }
    }
    std::vector<std::pair<double, B> > ord;
    for (typename std::unordered_map<B, double, BitsHash<NW> >::iterator it = freq.begin();
         it != freq.end(); ++it) ord.push_back(std::make_pair(-it->second, it->first));
    std::sort(ord.begin(), ord.end());
    if ((int)ord.size() > opt.max_clusters) ord.resize(opt.max_clusters);
    std::unordered_map<B, int, BitsHash<NW> > known;
    std::vector<B> pool;
    for (size_t i = 0; i < ord.size(); i++) { known[ord[i].second] = 1; pool.push_back(ord[i].second); }

    std::vector<SpTree> refs;
    refs.push_back(greedy(sp));
    while (spr_step(refs[0], X)) check_interrupt();
    if (start != NULL) refs.push_back(*start);
    // Perturbed restarts: random moves, then hill climbing. The dynamic
    // programme below recombines the clusters of all the local optima.
    if (opt.restarts > 0) {
      uint64_t rng = 0x9E3779B97F4A7C15ULL;       // fixed seed: reproducible
      SpTree cur = refs[0]; double cs = tree_cost(cur);
      for (int k = 0; k < opt.restarts; k++) {
        SpTree t = cur;
        const int moves = 1 + (int)(next_random(rng) % 4) + (int)sp.size() / 10;
        for (int m = 0; m < moves; m++) random_spr(t, rng);
        while (spr_step(t, X)) {}
        check_interrupt();
        double x = tree_cost(t);
        refs.push_back(t);
        if (x <= cs + EPS) { cur = t; cs = x; }
      }
    }
    Sub r; r.exact = false;
    double last = INF;
    for (int round = 0; round < 10; round++) {
      for (size_t k = 0; k < refs.size(); k++) {
        std::vector<B> c; node_sets(refs[k], c);
        for (size_t v = 0; v < c.size(); v++) {
          B b = c[v] & X;
          if (b.count() > 1 && !(b == X) && !known.count(b)) { known[b] = 1; pool.push_back(b); }
        }
      }
      refs.clear();
      r = solve_dp(sp, X, pool, max_trees);
      if (r.score >= last - EPS) break;
      last = r.score;
      SpTree t = r.tree; bool better = false;
      while (spr_step(t, X)) { better = true; check_interrupt(); }
      if (!better) break;
      refs.push_back(t);
    }
    return r;
  }

  static bool by_size(const std::pair<int, B> &a, const std::pair<int, B> &b) {
    if (a.first != b.first) return a.first < b.first;
    return a.second < b.second;
  }

  Sub solve_dp(const std::vector<int> &sp, const B &X, const std::vector<B> &pool, int max_trees) {
    std::vector<std::pair<int, B> > o;
    for (size_t i = 0; i < sp.size(); i++) { B b; b.set(sp[i]); o.push_back(std::make_pair(1, b)); }
    for (size_t i = 0; i < pool.size(); i++) o.push_back(std::make_pair(pool[i].count(), pool[i]));
    o.push_back(std::make_pair(X.count(), X));
    std::sort(o.begin(), o.end(), by_size);
    const int m = (int)o.size();
    std::vector<B> cl(m); std::vector<int> size(m);
    std::unordered_map<B, int, BitsHash<NW> > id;
    for (int i = 0; i < m; i++) { cl[i] = o[i].second; size[i] = o[i].first; id[cl[i]] = i; }
    std::vector<double> best(m, INF), nopt(m, 0);
    std::vector<std::vector<Split> > spl(m);
    for (int i = 0; i < m; i++) {
      const double ci = (i == m - 1) ? 0 : cost(cl[i]);
      if (size[i] == 1) { best[i] = ci; nopt[i] = 1; continue; }
      double b = INF;
      for (int j = 0; j < i && 2 * size[j] <= size[i]; j++) {
        if (best[j] == INF || !cl[j].subset_of(cl[i])) continue;
        typename std::unordered_map<B, int, BitsHash<NW> >::iterator it = id.find(cl[i].minus(cl[j]));
        if (it == id.end()) continue;
        const int k = it->second;
        if (best[k] == INF || (size[j] == size[k] && k < j)) continue;
        double x = best[j] + best[k];
        if (x > b + EPS) continue;
        if (x < b - EPS) { b = x; spl[i].clear(); nopt[i] = 0; }
        Split s; s.a = j; s.b = k; spl[i].push_back(s);
        nopt[i] += nopt[j] * nopt[k];
      }
      best[i] = b + ci;
    }
    Sub r; r.exact = false; r.score = best[m - 1];
    finish(r, m - 1, cl, nopt, spl, max_trees);
    return r;
  }

  Sub solve_sub(const B &X, int max_trees, const SpTree *start) {
    std::vector<int> sp;
    for (int s = 0; s < nsp; s++) if (X.test(s)) sp.push_back(s);
    if (sp.size() == 1) {
      Sub r; r.score = 0; r.exact = true; r.n_opt = 1; r.tree = single(sp[0]);
      r.alt.push_back(r.tree);
      return r;
    }
    if ((int)sp.size() <= std::min(opt.exact_max, 24)) return solve_exact(sp, max_trees);
    SpTree st;
    bool use = start != NULL && restrict_tree(*start, X, st);
    return solve_heuristic(sp, X, max_trees, use ? &st : NULL);
  }

  // `t` without the leaves outside X; false if it does not have all of X
  bool restrict_tree(const SpTree &t, const B &X, SpTree &out) const {
    std::vector<B> c; node_sets(t, c);
    if (!X.subset_of(c[t.root])) return false;
    out = SpTree();
    std::vector<int> st(1, t.root), order, map(t.size(), -1);
    while (!st.empty()) {
      int v = st.back(); st.pop_back(); order.push_back(v);
      if (t.left[v] >= 0) { st.push_back(t.left[v]); st.push_back(t.right[v]); }
    }
    for (size_t k = order.size(); k-- > 0;) {
      int v = order[k];
      if (t.left[v] < 0) { if (X.test(t.species[v])) map[v] = out.add_leaf(t.species[v]); continue; }
      int a = map[t.left[v]], b = map[t.right[v]];
      map[v] = (a < 0) ? b : (b < 0) ? a : out.join(a, b);
    }
    out.root = map[t.root];
    return out.root >= 0;
  }

 public:
  MdcResult solve(int max_trees, const SpTree *start) {
    MdcResult res;
    B og;
    for (size_t i = 0; i < opt.outgroup.size(); i++)
      if (opt.outgroup[i] >= 0 && present.test(opt.outgroup[i])) og.set(opt.outgroup[i]);
    const B ing = present.minus(og);
    if (present.empty()) throw std::runtime_error("no allele is assigned to any species");
    Sub r;
    if (og.empty() || ing.empty()) {
      r = solve_sub(present, max_trees, start);
    } else {
      Sub a = solve_sub(og, max_trees, start), b = solve_sub(ing, max_trees, start);
      r.score = a.score + b.score + cost(og) + cost(ing);
      r.exact = a.exact && b.exact;
      r.n_opt = a.n_opt * b.n_opt;
      for (size_t i = 0; i < a.alt.size() && (int)r.alt.size() < std::max(1, max_trees); i++)
        for (size_t j = 0; j < b.alt.size() && (int)r.alt.size() < std::max(1, max_trees); j++)
          r.alt.push_back(merge(a.alt[i], b.alt[j]));
      r.tree = r.alt[0];
    }
    res.score = r.score; res.tree = r.tree; res.exact = r.exact; res.n_opt = r.n_opt;
    res.alternatives = r.alt;
    return res;
  }

  // extra lineages of a fixed tree given as clusters of its non-root nodes
  double score(const SpTree &t, std::vector<double> *per_branch) {
    std::vector<B> c; node_sets(t, c);
    if (per_branch) per_branch->assign(t.size(), 0);
    double x = 0;
    for (int v = 0; v < t.size(); v++) {
      if (v == t.root || t.parent[v] < 0) continue;
      double e = cost(c[v]);
      if (per_branch) (*per_branch)[v] = e;
      x += e;
    }
    return x;
  }

  double score_sets(const std::vector<std::vector<int> > &sets, std::vector<double> &each) {
    double x = 0;
    for (size_t i = 0; i < sets.size(); i++) {
      B b; for (size_t k = 0; k < sets[i].size(); k++) b.set(sets[i][k]);
      each[i] = cost(b); x += each[i];
    }
    return x;
  }
};

// ---- entry points ----------------------------------------------------------------

#define DISPATCH(nsp, CALL1, CALL2, CALL4)                                     \
  ((nsp) <= 64 ? (CALL1) : (nsp) <= 128 ? (CALL2) : (CALL4))

template <int NW>
static MdcResult solve_nw(const std::vector<GeneTree> &gt, const int *sp, int nsp,
                          const MdcOptions &opt, int max_trees, const SpTree *start) {
  Solver<NW> s(gt, sp, nsp, opt);
  return s.solve(max_trees, start);
}

MdcResult mdc_solve(const std::vector<GeneTree> &gt, const int *sp, int nsp,
                    const MdcOptions &opt, int max_trees, const SpTree *start) {
  if (nsp > 256) throw std::runtime_error("more than 256 species and subgenomes are not supported");
  return DISPATCH(nsp, solve_nw<1>(gt, sp, nsp, opt, max_trees, start),
                  solve_nw<2>(gt, sp, nsp, opt, max_trees, start),
                  solve_nw<4>(gt, sp, nsp, opt, max_trees, start));
}

template <int NW>
static double score_nw(const std::vector<GeneTree> &gt, const int *sp, int nsp,
                       const SpTree &st, bool unrooted, std::vector<double> *pb) {
  MdcOptions o; o.unrooted = unrooted; o.exact_max = 0; o.max_clusters = 0; o.restarts = 0;
  Solver<NW> s(gt, sp, nsp, o);
  return s.score(st, pb);
}

double mdc_score(const std::vector<GeneTree> &gt, const int *sp, int nsp,
                 const SpTree &st, bool unrooted, std::vector<double> *pb) {
  if (nsp > 256) throw std::runtime_error("more than 256 species and subgenomes are not supported");
  return DISPATCH(nsp, score_nw<1>(gt, sp, nsp, st, unrooted, pb),
                  score_nw<2>(gt, sp, nsp, st, unrooted, pb),
                  score_nw<4>(gt, sp, nsp, st, unrooted, pb));
}

template <int NW>
static double sets_nw(const std::vector<GeneTree> &gt, const int *sp, int nsp, bool unrooted,
                      const std::vector<std::vector<int> > &sets, std::vector<double> &each) {
  MdcOptions o; o.unrooted = unrooted; o.exact_max = 0; o.max_clusters = 0; o.restarts = 0;
  Solver<NW> s(gt, sp, nsp, o);
  return s.score_sets(sets, each);
}

// ---- helpers shared with R ---------------------------------------------------------

std::vector<GeneTree> read_encoded_trees(SEXP enc) {
  const int nt = Rf_length(enc);
  std::vector<GeneTree> out(nt);
  for (int i = 0; i < nt; i++) {
    SEXP t = VECTOR_ELT(enc, i);  // list(parent, leaf, weight, locus), 0-based
    SEXP p = VECTOR_ELT(t, 0), l = VECTOR_ELT(t, 1);
    out[i].parent.assign(INTEGER(p), INTEGER(p) + Rf_length(p));
    out[i].leaf.assign(INTEGER(l), INTEGER(l) + Rf_length(l));
    out[i].weight = Rf_asReal(VECTOR_ELT(t, 2));
    out[i].locus = Rf_asInteger(VECTOR_ELT(t, 3));
    out[i].index_children();
  }
  return out;
}

std::string newick(const SpTree &t, const std::vector<double> *len) {
  std::string s;
  // iterative post-order writer
  struct Frame { int v; int stage; };
  std::vector<Frame> st(1, Frame{t.root, 0});
  while (!st.empty()) {
    int v = st.back().v, k = st.back().stage++;
    if (t.left[v] < 0) s += std::to_string(t.species[v] + 1);
    else if (k == 0) { s += "("; st.push_back(Frame{t.left[v], 0}); continue; }
    else if (k == 1) { s += ","; st.push_back(Frame{t.right[v], 0}); continue; }
    else s += ")";
    if (len != NULL && v != t.root) {
      char buf[64]; std::snprintf(buf, sizeof(buf), ":%.10g", (*len)[v]); s += buf;
    }
    st.pop_back();
  }
  return s + ";";
}

static MdcOptions make_options(SEXP outgroup, SEXP unrooted, SEXP control) {
  MdcOptions o;
  o.unrooted = Rf_asLogical(unrooted) == 1;
  o.exact_max = INTEGER(control)[0];
  o.max_clusters = INTEGER(control)[1];
  o.restarts = INTEGER(control)[2];
  o.outgroup.assign(INTEGER(outgroup), INTEGER(outgroup) + Rf_length(outgroup));
  return o;
}

#define R_TRY char errmsg[512]; errmsg[0] = 0; try {
#define R_CATCH } catch (std::exception &e) { std::snprintf(errmsg, sizeof(errmsg), "%s", e.what()); }
#define R_RAISE if (errmsg[0]) Rf_error("%s", errmsg);

extern "C" {

// Best species tree: list(score, newick, exact, n_opt, alternatives).
SEXP C_mdc(SEXP enc, SEXP sp, SEXP nsp, SEXP outgroup, SEXP unrooted, SEXP control,
           SEXP max_trees) {
  SEXP ans = PROTECT(Rf_allocVector(VECSXP, 5));
  R_TRY
    std::vector<GeneTree> gt = read_encoded_trees(enc);
    MdcOptions o = make_options(outgroup, unrooted, control);
    MdcResult r = mdc_solve(gt, INTEGER(sp), Rf_asInteger(nsp), o, Rf_asInteger(max_trees), NULL);
    std::vector<double> pb;
    mdc_score(gt, INTEGER(sp), Rf_asInteger(nsp), r.tree, o.unrooted, &pb);
    SET_VECTOR_ELT(ans, 0, Rf_ScalarReal(r.score));
    SET_VECTOR_ELT(ans, 1, Rf_mkString(newick(r.tree, &pb).c_str()));
    SET_VECTOR_ELT(ans, 2, Rf_ScalarLogical(r.exact));
    SET_VECTOR_ELT(ans, 3, Rf_ScalarReal(r.n_opt));
    SEXP alt = PROTECT(Rf_allocVector(STRSXP, (R_xlen_t)r.alternatives.size()));
    for (size_t i = 0; i < r.alternatives.size(); i++)
      SET_STRING_ELT(alt, (R_xlen_t)i, Rf_mkChar(newick(r.alternatives[i], NULL).c_str()));
    SET_VECTOR_ELT(ans, 4, alt);
    UNPROTECT(1);
  R_CATCH
  UNPROTECT(1);
  R_RAISE
  return ans;
}

// Scores of the best species trees for many assignments (columns of `spm`).
SEXP C_mdc_batch(SEXP enc, SEXP spm, SEXP nsp, SEXP outgroup, SEXP unrooted, SEXP control) {
  const int na = Rf_nrows(spm), nr = Rf_ncols(spm);
  SEXP ans = PROTECT(Rf_allocVector(REALSXP, nr));
  R_TRY
    std::vector<GeneTree> gt = read_encoded_trees(enc);
    MdcOptions o = make_options(outgroup, unrooted, control);
    for (int r = 0; r < nr; r++) {
      REAL(ans)[r] = mdc_solve(gt, INTEGER(spm) + (R_xlen_t)r * na, Rf_asInteger(nsp), o, 1, NULL).score;
      if (r % 64 == 0) check_interrupt();
    }
  R_CATCH
  UNPROTECT(1);
  R_RAISE
  return ans;
}

// Extra lineages of given species sets (0-based indices), one value per set.
SEXP C_cluster_cost(SEXP enc, SEXP sp, SEXP nsp, SEXP sets, SEXP unrooted) {
  const int n = Rf_length(sets);
  SEXP ans = PROTECT(Rf_allocVector(REALSXP, n));
  R_TRY
    std::vector<GeneTree> gt = read_encoded_trees(enc);
    std::vector<std::vector<int> > s(n);
    for (int i = 0; i < n; i++) {
      SEXP x = VECTOR_ELT(sets, i);
      s[i].assign(INTEGER(x), INTEGER(x) + Rf_length(x));
    }
    std::vector<double> each(n);
    const int k = Rf_asInteger(nsp); const bool ur = Rf_asLogical(unrooted) == 1;
    if (k > 256) throw std::runtime_error("more than 256 species and subgenomes are not supported");
    DISPATCH(k, sets_nw<1>(gt, INTEGER(sp), k, ur, s, each), sets_nw<2>(gt, INTEGER(sp), k, ur, s, each),
             sets_nw<4>(gt, INTEGER(sp), k, ur, s, each));
    for (int i = 0; i < n; i++) REAL(ans)[i] = each[i];
  R_CATCH
  UNPROTECT(1);
  R_RAISE
  return ans;
}

}  // extern "C"
