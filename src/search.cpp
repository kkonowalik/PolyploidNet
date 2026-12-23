// PolyploidNet: search for the assignment of polyploid alleles to subgenomes
// (and the MUL species tree) with the fewest extra lineages.
//
// For a fixed species tree the extra lineages add up over loci, so the best
// assignment can be found for every locus on its own. The search alternates
// between (a) the best assignment for the current tree and (b) the best tree
// for the current assignment, tries every other position for each subgenome
// in the tree, and escapes local optima by random perturbation. It replaces
// the exhaustive step 2, whose size is (p!)^(loci - 1), for high ploidies and
// many loci.
#include "mdc.h"
#include <map>

struct Group {               // the alleles of one accession at one locus
  int locus, unit;
  std::vector<int> al;       // allele indices
  std::vector<int> known;    // for each: the leaf it is known to belong to, or -1
};

struct Unit {                // one polyploid
  std::vector<int> labels;   // leaves (subgenomes) in the species tree
  int cap;                   // most alleles per subgenome, accession and locus
};

// ---- fast scoring of an assignment on a fixed tree -------------------------------

class TreeEval {
  std::vector<int> parent, depth, leaf_node;
  std::vector<int> lca_tab;
  int n, root;
  std::vector<int> map_;
  std::vector<int64_t> stamp, pstamp;
  int64_t id;

 public:
  TreeEval() : n(0), root(-1), id(0) {}
  void set(const SpTree &t, int nsp) {
    n = t.size(); root = t.root;
    parent = t.parent; depth.assign(n, 0); leaf_node.assign(nsp, -1);
    std::vector<int> st(1, root), order;
    while (!st.empty()) {
      int v = st.back(); st.pop_back(); order.push_back(v);
      if (t.left[v] >= 0) {
        depth[t.left[v]] = depth[t.right[v]] = depth[v] + 1;
        st.push_back(t.left[v]); st.push_back(t.right[v]);
      } else leaf_node[t.species[v]] = v;
    }
    lca_tab.assign((size_t)n * n, 0);
    for (size_t i = 0; i < order.size(); i++) {
      const int v = order[i];
      for (size_t j = 0; j <= i; j++) {
        const int u = order[j];                // u is not below v
        int l = (u == v) ? v : lca_tab[(size_t)parent[v] * n + u];
        lca_tab[(size_t)v * n + u] = l; lca_tab[(size_t)u * n + v] = l;
      }
    }
    if ((int)stamp.size() < n) { stamp.assign(n, 0); pstamp.assign(n, 0); }
  }

  // Extra lineages of one rooted gene tree. A lineage entering at node M(c)
  // and coalescing at M(v) leaves every branch from M(c) up to M(v); children
  // of a polytomy that meet on the way are merged.
  int eval(const GeneTree &g, const int *sp) {
    const int m = (int)g.parent.size();
    if ((int)map_.size() < m) map_.resize(m);
    int lineages = 0, present = 0;
    const int64_t pid = ++id;                  // marks the branches with alleles
    for (int v = 0; v < m; v++) {
      map_[v] = -1;
      if (g.leaf[v] >= 0) {
        const int s = sp[g.leaf[v]];
        if (s < 0) continue;
        map_[v] = leaf_node[s];
        for (int a = map_[v]; a != root && pstamp[a] != pid; a = parent[a]) {
          pstamp[a] = pid; present++;
        }
        continue;
      }
      // children come first, so their nodes are known
      int top = -1, k = 0;
      const int *ch = g.kids.data() + g.kstart[v], *end = g.kids.data() + g.kstart[v + 1];
      for (const int *c = ch; c < end; c++) if (map_[*c] >= 0) {
        top = (top < 0) ? map_[*c] : lca_tab[(size_t)map_[*c] * n + top];
        k++;
      }
      map_[v] = top;
      if (k < 2) continue;
      if (k == 2) {
        for (const int *c = ch; c < end; c++) if (map_[*c] >= 0) lineages += depth[map_[*c]] - depth[top];
      } else {
        const int64_t sid = ++id;
        for (const int *c = ch; c < end; c++) if (map_[*c] >= 0)
          for (int a = map_[*c]; a != top && stamp[a] != sid; a = parent[a]) { stamp[a] = sid; lineages++; }
      }
    }
    if (map_[m - 1] < 0) return 0;
    return lineages + depth[map_[m - 1]] - present;
  }
};

class Search {
  const std::vector<GeneTree> &gt;
  // rooted versions of every gene tree: itself, or (unrooted) one per
  // internal node; the best one counts
  std::vector<std::vector<GeneTree> > ver;
  std::vector<std::vector<int> > by_locus;     // trees of each locus
  const std::vector<Group> &groups;
  const std::vector<Unit> &units;
  int nsp;
  MdcOptions opt;
  TreeEval ev;
  std::map<std::vector<int>, std::vector<std::vector<int> > > enum_cache;
  static const int ENUM_MAX = 100;
  static constexpr double WRONG = 1e6;         // cost of ignoring a known subgenome
  std::vector<std::vector<std::pair<int, int> > > known;  // per locus: allele, leaf
  std::vector<char> is_known;                  // leaves with known alleles

 public:
  bool best_tree;            // every locus uses the tree that fits best
  std::vector<int> used_tree;  // with best_tree: the tree of every locus
  std::vector<int> sp;       // current assignment
  SpTree tree;               // current tree, with every label
  double score;

  static int rnd(int n) { int k = (int)(unif_rand() * n); return k >= n ? n - 1 : k; }

  Search(const std::vector<GeneTree> &g, const std::vector<Group> &gr, const std::vector<Unit> &u,
         int nsp_, const MdcOptions &o, const std::vector<int> &sp0, bool best_tree_)
    : gt(g), groups(gr), units(u), nsp(nsp_), opt(o), best_tree(best_tree_), sp(sp0), score(0) {
    int nl = 0;
    for (size_t i = 0; i < gt.size(); i++) nl = std::max(nl, gt[i].locus + 1);
    by_locus.resize(nl);
    for (size_t i = 0; i < gt.size(); i++) {
      by_locus[gt[i].locus].push_back((int)i);
      ver.push_back(opt.unrooted ? rerootings(gt[i]) : std::vector<GeneTree>(1, gt[i]));
    }
    known.resize(nl); is_known.assign(nsp, 0);
    for (size_t i = 0; i < groups.size(); i++)
      for (size_t k = 0; k < groups[i].al.size(); k++) if (groups[i].known[k] >= 0) {
        known[groups[i].locus].push_back(std::make_pair(groups[i].al[k], groups[i].known[k]));
        is_known[groups[i].known[k]] = 1;
      }
  }

  static std::vector<GeneTree> rerootings(const GeneTree &g) {
    const int m = (int)g.parent.size();
    std::vector<std::vector<int> > adj(m);
    for (int v = 0; v < m; v++) if (g.parent[v] >= 0) {
      adj[v].push_back(g.parent[v]); adj[g.parent[v]].push_back(v);
    }
    std::vector<GeneTree> out;
    for (int r = 0; r < m; r++) {
      if (g.leaf[r] >= 0) continue;
      if (g.parent[r] < 0 && adj[r].size() < 3 && m > 3) continue;   // artificial root
      std::vector<int> order, st(1, r), from(m, -1);
      while (!st.empty()) {
        int v = st.back(); st.pop_back(); order.push_back(v);
        for (size_t k = 0; k < adj[v].size(); k++) if (adj[v][k] != from[v]) {
          from[adj[v][k]] = v; st.push_back(adj[v][k]);
        }
      }
      GeneTree h; h.weight = g.weight; h.locus = g.locus;
      std::vector<int> pos(m);
      for (int i = 0; i < m; i++) pos[order[m - 1 - i]] = i;
      h.parent.resize(m); h.leaf.resize(m);
      for (int i = 0; i < m; i++) {
        int v = order[m - 1 - i];
        h.parent[i] = (v == r) ? -1 : pos[from[v]];
        h.leaf[i] = g.leaf[v];
      }
      h.index_children();
      out.push_back(h);
    }
    if (out.empty()) out.push_back(g);
    return out;
  }

  double eval_tree(int i) {
    const std::vector<GeneTree> &v = ver[i];
    int b = ev.eval(v[0], sp.data());
    for (size_t k = 1; k < v.size() && b > 0; k++) b = std::min(b, ev.eval(v[k], sp.data()));
    return v[0].weight * b;
  }

  double eval_locus(int l) {
    double x = best_tree ? INFINITY : 0;
    for (size_t i = 0; i < by_locus[l].size(); i++) {
      double e = eval_tree(by_locus[l][i]);
      if (best_tree) x = std::min(x, e); else x += e;
    }
    if (by_locus[l].empty()) x = 0;
    for (size_t k = 0; k < known[l].size(); k++) {
      const int s = sp[known[l][k].first];
      if (s >= 0 && s != known[l][k].second) x += WRONG;
    }
    return x;
  }

  // With best_tree: the gene trees to use for the next species tree.
  std::vector<GeneTree> chosen_trees() {
    std::vector<GeneTree> out;
    const std::vector<int> given = tree.size() ? std::vector<int>() : used_tree;
    used_tree.assign(by_locus.size(), -1);
    for (size_t l = 0; l < by_locus.size(); l++) {
      if (by_locus[l].empty()) continue;
      if (l < given.size() && given[l] >= 0) {           // where to start from
        used_tree[l] = given[l]; out.push_back(gt[given[l]]);
        continue;
      }
      int b = by_locus[l][rnd((int)by_locus[l].size())];
      if (tree.size()) {
        double e = eval_tree(b);
        for (size_t i = 0; i < by_locus[l].size(); i++) {
          double x = eval_tree(by_locus[l][i]);
          if (x < e - EPS) { e = x; b = by_locus[l][i]; }
        }
      }
      used_tree[l] = b;
      out.push_back(gt[b]);
    }
    return out;
  }

  double eval_all() {
    double x = 0;
    for (size_t l = 0; l < by_locus.size(); l++) x += eval_locus((int)l);
    return x;
  }

  void use_tree() { ev.set(tree, nsp); }

  // number of ways to give n alleles to p labels of capacity cap, capped
  static double n_ways(int n, int p, int cap) {
    std::vector<double> w(n + 1, 0); w[0] = 1;
    for (int j = 0; j < p; j++) {
      std::vector<double> z(n + 1, 0);
      for (int a = 0; a <= n; a++) if (w[a] > 0) {
        double c = 1;                          // choose(n - a, k)
        for (int k = 0; k <= cap && a + k <= n; k++) {
          z[a + k] += w[a] * c;
          c = c * (n - a - k) / (k + 1);
        }
      }
      w = z;
    }
    return w[n];
  }

  const std::vector<std::vector<int> > &all_ways(int n, int p, int cap) {
    std::vector<int> key; key.push_back(n); key.push_back(p); key.push_back(cap);
    std::vector<std::vector<int> > &out = enum_cache[key];
    if (out.empty()) {
      std::vector<int> cur(n), used(p, 0);
      fill_ways(0, n, p, cap, cur, used, out);
    }
    return out;
  }
  static void fill_ways(int i, int n, int p, int cap, std::vector<int> &cur, std::vector<int> &used,
                        std::vector<std::vector<int> > &out) {
    if (i == n) { out.push_back(cur); return; }
    for (int j = 0; j < p; j++) if (used[j] < cap) {
      used[j]++; cur[i] = j;
      fill_ways(i + 1, n, p, cap, cur, used, out);
      used[j]--;
    }
  }

  // Best assignment of one group on the current tree. `fresh`: ignore the
  // current one. `only`: consider only moves in or out of this label (-1: all).
  double assign_group(const Group &g, bool fresh, int only) {
    const Unit &u = units[g.unit];
    const int n = (int)g.al.size(), p = (int)u.labels.size();
    if (n == 0) return eval_locus(g.locus);
    if (only < 0 && n_ways(n, p, u.cap) <= ENUM_MAX) {
      const std::vector<std::vector<int> > &w = all_ways(n, p, u.cap);
      std::vector<int> cur(n);
      for (int i = 0; i < n; i++) cur[i] = sp[g.al[i]];
      double best = fresh || cur[0] < 0 ? INFINITY : eval_locus(g.locus);
      int bi = -1;
      for (size_t k = 0; k < w.size(); k++) {
        for (int i = 0; i < n; i++) sp[g.al[i]] = u.labels[w[k][i]];
        double x = eval_locus(g.locus);
        if (x < best - EPS) { best = x; bi = (int)k; }
      }
      for (int i = 0; i < n; i++) sp[g.al[i]] = bi < 0 ? cur[i] : u.labels[w[bi][i]];
      return best;
    }
    std::vector<int> used(p, 0), lab(n, -1);
    if (fresh || sp[g.al[0]] < 0) {
      // greedy construction in random order
      std::vector<int> ord(n);
      for (int i = 0; i < n; i++) { ord[i] = i; sp[g.al[i]] = -1; }
      for (int i = n - 1; i > 0; i--) std::swap(ord[i], ord[rnd(i + 1)]);
      for (int q = 0; q < n; q++) {
        const int i = ord[q]; double b = INFINITY; int bj = -1, nb = 0;
        for (int j = 0; j < p; j++) if (used[j] < u.cap) {
          sp[g.al[i]] = u.labels[j];
          double x = eval_locus(g.locus);
          if (x < b - EPS) { b = x; bj = j; nb = 1; }
          else if (x < b + EPS && rnd(++nb) == 0) bj = j;
        }
        lab[i] = bj; used[bj]++; sp[g.al[i]] = u.labels[bj];
      }
    } else {
      for (int i = 0; i < n; i++)
        for (int j = 0; j < p; j++) if (u.labels[j] == sp[g.al[i]]) { lab[i] = j; used[j]++; }
    }
    double cur = eval_locus(g.locus);
    bool again = true;
    while (again && cur > 0) {
      again = false;
      for (int i = 0; i < n; i++) {
        // move allele i to another subgenome with room
        for (int j = 0; j < p; j++) {
          if (j == lab[i] || used[j] >= u.cap) continue;
          if (only >= 0 && u.labels[j] != only && u.labels[lab[i]] != only) continue;
          sp[g.al[i]] = u.labels[j];
          double x = eval_locus(g.locus);
          if (x < cur - EPS) { used[lab[i]]--; used[j]++; lab[i] = j; cur = x; again = true; }
          else sp[g.al[i]] = u.labels[lab[i]];
        }
        // swap alleles i and k
        for (int k = i + 1; k < n; k++) {
          if (lab[i] == lab[k]) continue;
          if (only >= 0 && u.labels[lab[i]] != only && u.labels[lab[k]] != only) continue;
          std::swap(sp[g.al[i]], sp[g.al[k]]);
          double x = eval_locus(g.locus);
          if (x < cur - EPS) { std::swap(lab[i], lab[k]); cur = x; again = true; }
          else std::swap(sp[g.al[i]], sp[g.al[k]]);
        }
      }
      if (again || only >= 0) continue;
      // swap the contents of two subgenomes
      for (int a = 0; a < p && !again; a++) for (int b = a + 1; b < p && !again; b++) {
        if (!used[a] && !used[b]) continue;
        swap_labels(g, u, lab, a, b);
        double x = eval_locus(g.locus);
        if (x < cur - EPS) { cur = x; std::swap(used[a], used[b]); again = true; }
        else swap_labels(g, u, lab, a, b);
      }
    }
    return cur;
  }

  void swap_labels(const Group &g, const Unit &u, std::vector<int> &lab, int a, int b) {
    for (size_t i = 0; i < g.al.size(); i++) {
      if (lab[i] == a) lab[i] = b; else if (lab[i] == b) lab[i] = a; else continue;
      sp[g.al[i]] = u.labels[lab[i]];
    }
  }

  // Best tree for the current assignment; subgenomes without any allele are
  // attached at random places.
  void solve_tree(int restarts) {
    MdcOptions o = opt; o.restarts = restarts;
    const SpTree *start = tree.size() ? &tree : NULL;
    MdcResult r = best_tree ? mdc_solve(chosen_trees(), sp.data(), nsp, o, 1, start)
                            : mdc_solve(gt, sp.data(), nsp, o, 1, start);
    tree = r.tree; score = r.score;
    std::vector<char> has(nsp, 0);
    for (int v = 0; v < tree.size(); v++) if (tree.species[v] >= 0) has[tree.species[v]] = 1;
    for (size_t u = 0; u < units.size(); u++) for (size_t j = 0; j < units[u].labels.size(); j++) {
      const int s = units[u].labels[j];
      if (!has[s]) attach(s, random_place());
    }
    use_tree();
  }

  bool is_outgroup(int v) const {
    if (tree.species[v] < 0) return false;
    return std::find(opt.outgroup.begin(), opt.outgroup.end(), tree.species[v]) != opt.outgroup.end();
  }

  // a random node inside the ingroup (attaching above it keeps the outgroup)
  int random_place() {
    if (opt.outgroup.empty()) return rnd(tree.size());
    for (int k = 0; k < 1000; k++) {
      int v = rnd(tree.size());
      if (place_ok(v)) return v;
    }
    return tree.root;
  }
  // not the root and not inside or above the outgroup only
  bool place_ok(int v) const {
    if (opt.outgroup.empty()) return true;
    if (v == tree.root) return false;
    std::vector<int> st(1, v);
    while (!st.empty()) {
      int x = st.back(); st.pop_back();
      if (tree.left[x] >= 0) { st.push_back(tree.left[x]); st.push_back(tree.right[x]); }
      else if (!is_outgroup(x)) return true;
    }
    return false;
  }

  void attach(int s, int at) {
    int l = tree.add_leaf(s), q = tree.parent[at];
    int v = tree.join(at, l);
    tree.parent[v] = q;
    if (q < 0) tree.root = v;
    else if (tree.left[q] == at) tree.left[q] = v; else tree.right[q] = v;
  }

  // move leaf x (with its parent node) to the branch above `by`; returns the
  // former sibling, so that move_leaf(x, sibling) undoes it
  int move_leaf(int x, int by) {
    int p = tree.parent[x];
    int s = tree.left[p] == x ? tree.right[p] : tree.left[p];
    int g = tree.parent[p];
    tree.parent[s] = g;
    if (g >= 0) { if (tree.left[g] == p) tree.left[g] = s; else tree.right[g] = s; } else tree.root = s;
    int q = tree.parent[by];
    tree.left[p] = x; tree.right[p] = by; tree.parent[p] = q; tree.parent[by] = p;
    if (q >= 0) { if (tree.left[q] == by) tree.left[q] = p; else tree.right[q] = p; } else tree.root = p;
    return s;
  }

  // alternate assignment and tree until neither improves
  void settle(int restarts) {
    for (int k = 0; k < 100; k++) {
      check_interrupt();
      double before = score;
      for (size_t i = 0; i < groups.size(); i++) assign_group(groups[i], false, -1);
      solve_tree(restarts);
      if (score >= before - EPS) break;
    }
  }

  // Try every other place for every subgenome, taking them in random order and
  // each to its best place at once; true if the score improved.
  bool relocate(int restarts) {
    std::vector<std::pair<int, int> > todo;        // unit, label
    for (size_t u = 0; u < units.size(); u++)
      for (size_t j = 0; j < units[u].labels.size(); j++)
        todo.push_back(std::make_pair((int)u, units[u].labels[j]));
    for (int i = (int)todo.size() - 1; i > 0; i--) std::swap(todo[i], todo[rnd(i + 1)]);
    bool improved = false;
    for (size_t q = 0; q < todo.size(); q++) {
      check_interrupt();
      const int u = todo[q].first, lab = todo[q].second;
      const std::vector<int> sp_ok = sp;
      const double before = score;
      const std::vector<int> used_ok = used_tree;
      const SpTree tree_ok = tree;
      double rest = 0;                             // loci without this polyploid
      std::vector<char> mine(by_locus.size(), 0);
      for (size_t g = 0; g < groups.size(); g++) if (groups[g].unit == u) mine[groups[g].locus] = 1;
      int x = leaf_of(lab);
      double best = score - EPS; int at = -1;
      const int n = tree.size();
      for (int y = 0; y < n; y++) {
        int p = tree.parent[x];
        if (y == x || y == p || tree.parent[y] == p || !place_ok(y)) continue;
        int back = move_leaf(x, y);
        use_tree();
        rest = 0;
        for (size_t l = 0; l < by_locus.size() && rest < best; l++) if (!mine[l]) rest += eval_locus((int)l);
        double s = rest;
        // the extra lineages of a locus are never negative: stop when too many
        for (size_t l = 0; l < by_locus.size() && s < best; l++) {
          if (!mine[l]) continue;
          double e = 0;
          for (size_t g = 0; g < groups.size(); g++)
            if (groups[g].unit == u && groups[g].locus == (int)l)
              e = assign_group(groups[g], false, exhaustive(groups[g]) ? -1 : lab);
          s += e;
        }
        if (s < best) { best = s - EPS; at = y; }
        sp = sp_ok;
        move_leaf(x, back);
      }
      if (at < 0) { use_tree(); continue; }
      move_leaf(x, at); use_tree();
      for (size_t g = 0; g < groups.size(); g++) assign_group(groups[g], false, -1);
      solve_tree(restarts);
      settle(restarts);
      // the full reassignment can end in another local optimum: only accept
      // what is really better, or this would never end
      if (score < before - EPS) improved = true;
      else { sp = sp_ok; tree = tree_ok; used_tree = used_ok; score = before; use_tree(); }
    }
    return improved;
  }

  int leaf_of(int lab) const {
    for (int v = 0; v < tree.size(); v++) if (tree.species[v] == lab) return v;
    return -1;
  }

  // few enough assignments to try them all for every place in relocate()
  bool exhaustive(const Group &g) const {
    const Unit &u = units[g.unit];
    return n_ways((int)g.al.size(), (int)u.labels.size(), u.cap) <= 12;
  }

  // Build an assignment from scratch, one locus after the other.
  void init(bool by_size) {
    std::vector<int> ord(groups.size());
    for (size_t i = 0; i < ord.size(); i++) ord[i] = (int)i;
    for (int i = (int)ord.size() - 1; i > 0; i--) std::swap(ord[i], ord[rnd(i + 1)]);
    if (by_size) std::stable_sort(ord.begin(), ord.end(), BySize(groups));
    for (size_t i = 0; i < groups.size(); i++)
      for (size_t k = 0; k < groups[i].al.size(); k++) sp[groups[i].al[k]] = -1;
    tree = SpTree();
    solve_tree(0);
    for (size_t i = 0; i < ord.size(); i++) {
      assign_group(groups[ord[i]], true, -1);
      solve_tree(0);
      assign_group(groups[ord[i]], false, -1);
      solve_tree(0);
    }
    score = INFINITY;
    settle(0);
  }
  struct BySize {
    const std::vector<Group> &g;
    BySize(const std::vector<Group> &g_) : g(g_) {}
    bool operator()(int a, int b) const { return g[a].al.size() > g[b].al.size(); }
  };

  void perturb() {
    // move one or two subgenomes to random places, then re-assign
    const int k = 1 + rnd(2);
    for (int i = 0; i < k; i++) {
      const Unit &u = units[rnd((int)units.size())];
      const int lab = u.labels[rnd((int)u.labels.size())];
      const int x = leaf_of(lab);
      for (int t = 0; t < 50; t++) {
        int y = rnd(tree.size());
        if (y == x || y == tree.parent[x] || !place_ok(y)) continue;
        move_leaf(x, y); break;
      }
    }
    use_tree();
    for (size_t g = 0; g < groups.size(); g++) assign_group(groups[g], rnd(3) == 0, -1);
    if (best_tree && rnd(2) == 0) {
      // start again from other gene trees at one or two loci
      for (int i = 1 + rnd(2); i > 0; i--) {
        const int l = rnd((int)by_locus.size());
        if (l < (int)used_tree.size() && !by_locus[l].empty()) used_tree[l] = by_locus[l][rnd((int)by_locus[l].size())];
      }
      tree = SpTree();
    }
    score = INFINITY;
  }

  // labels of each unit renumbered by first appearance: same solution, same
  // key; those with known alleles keep their number
  std::vector<int> canonical() const {
    std::vector<int> out = sp, map(nsp, -1), next(units.size(), 0), unit_of(nsp, -1);
    for (size_t u = 0; u < units.size(); u++)
      for (size_t j = 0; j < units[u].labels.size(); j++) unit_of[units[u].labels[j]] = (int)u;
    for (int s = 0; s < nsp; s++) if (is_known[s]) map[s] = s;
    for (size_t a = 0; a < out.size(); a++) {
      if (out[a] < 0 || unit_of[out[a]] < 0) continue;
      const int u = unit_of[out[a]];
      if (map[out[a]] < 0) {
        while (is_known[units[u].labels[next[u]]]) next[u]++;
        map[out[a]] = units[u].labels[next[u]++];
      }
      out[a] = map[out[a]];
    }
    return out;
  }
};

extern "C" {

// Search. groups: list(locus, unit, alleles, known leaves); units: list(labels, cap);
// control: starts, iterations, use_start, exact_max, max_clusters, max_ties,
// best_tree, number of the first start; trees0: with
// use_start and best_tree, the tree of every locus to begin with. Returns list(score, assignments (matrix), start scores, trees
// used by every assignment (matrix loci x assignments, 0-based)).
SEXP C_search(SEXP enc, SEXP sp0, SEXP nsp_, SEXP groups_, SEXP units_, SEXP outgroup,
              SEXP unrooted, SEXP control, SEXP trees0) {
  SEXP ans = PROTECT(Rf_allocVector(VECSXP, 4));
  char errmsg[512]; errmsg[0] = 0;
  GetRNGstate();
  try {
    std::vector<GeneTree> gt = read_encoded_trees(enc);
    const int nsp = Rf_asInteger(nsp_), na = Rf_length(sp0);
    const int *ctl = INTEGER(control);
    MdcOptions o; o.unrooted = Rf_asLogical(unrooted) == 1;
    o.exact_max = ctl[3]; o.max_clusters = ctl[4]; o.restarts = 0;
    o.outgroup.assign(INTEGER(outgroup), INTEGER(outgroup) + Rf_length(outgroup));
    std::vector<Group> gr(Rf_length(groups_));
    for (size_t i = 0; i < gr.size(); i++) {
      SEXP g = VECTOR_ELT(groups_, i);
      gr[i].locus = INTEGER(VECTOR_ELT(g, 0))[0]; gr[i].unit = INTEGER(VECTOR_ELT(g, 1))[0];
      SEXP a = VECTOR_ELT(g, 2);
      gr[i].al.assign(INTEGER(a), INTEGER(a) + Rf_length(a));
      SEXP f = VECTOR_ELT(g, 3);
      gr[i].known.assign(INTEGER(f), INTEGER(f) + Rf_length(f));
    }
    std::vector<Unit> un(Rf_length(units_));
    for (size_t i = 0; i < un.size(); i++) {
      SEXP u = VECTOR_ELT(units_, i);
      SEXP l = VECTOR_ELT(u, 0);
      un[i].labels.assign(INTEGER(l), INTEGER(l) + Rf_length(l));
      un[i].cap = INTEGER(VECTOR_ELT(u, 1))[0];
    }
    std::vector<int> start(INTEGER(sp0), INTEGER(sp0) + na);
    double best = INFINITY;
    std::map<std::vector<int>, std::vector<int> > pool;
    std::vector<double> per_start;
    const size_t max_ties = (size_t)ctl[5];
    for (int s = 0; s < ctl[0]; s++) {
      Search S(gt, gr, un, nsp, o, start, ctl[6] != 0);
      if (s == 0 && ctl[2]) S.used_tree.assign(INTEGER(trees0), INTEGER(trees0) + Rf_length(trees0));
      if (s == 0 && ctl[2]) { S.solve_tree(10); S.settle(3); }
      else S.init(s + ctl[7] == 1);
      while (S.relocate(3)) {}
      double cur = S.score, sbest = cur;
      for (int it = -1; it < ctl[1]; it++) {
        if (it >= 0) {
          std::vector<int> sp_ok = S.sp, u_ok = S.used_tree; SpTree t_ok = S.tree;
          S.perturb(); S.solve_tree(3); S.settle(3);
          while (S.relocate(3)) {}
          if (S.score > cur + EPS) {
            S.sp = sp_ok; S.tree = t_ok; S.used_tree = u_ok; S.score = cur; S.use_tree();
            continue;
          }
          cur = S.score; sbest = std::min(sbest, cur);
        }
        if (cur < best - EPS) { best = cur; pool.clear(); }
        if (cur < best + EPS && pool.size() < max_ties) pool[S.canonical()] = S.used_tree;
      }
      per_start.push_back(sbest);
    }
    SET_VECTOR_ELT(ans, 0, Rf_ScalarReal(best));
    SEXP m = PROTECT(Rf_allocMatrix(INTSXP, na, (int)pool.size()));
    const int nl = pool.empty() ? 0 : (int)pool.begin()->second.size();
    SEXP tr = PROTECT(Rf_allocMatrix(INTSXP, nl, (int)pool.size()));
    int c = 0;
    for (std::map<std::vector<int>, std::vector<int> >::iterator it = pool.begin(); it != pool.end(); ++it, ++c) {
      std::copy(it->first.begin(), it->first.end(), INTEGER(m) + (R_xlen_t)c * na);
      std::copy(it->second.begin(), it->second.end(), INTEGER(tr) + (R_xlen_t)c * nl);
    }
    SET_VECTOR_ELT(ans, 1, m);
    SET_VECTOR_ELT(ans, 3, tr);
    SEXP ps = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t)per_start.size()));
    std::copy(per_start.begin(), per_start.end(), REAL(ps));
    SET_VECTOR_ELT(ans, 2, ps);
    UNPROTECT(3);
  } catch (std::exception &e) { std::snprintf(errmsg, sizeof(errmsg), "%s", e.what()); }
  PutRNGstate();
  UNPROTECT(1);
  if (errmsg[0]) Rf_error("%s", errmsg);
  return ans;
}

// Extra lineages of an assignment on a fixed binary tree, computed with the
// fast evaluator (used by the tests to check it against the cluster method).
SEXP C_eval_tree(SEXP enc, SEXP sp, SEXP nsp_, SEXP left, SEXP right, SEXP species, SEXP unrooted) {
  SEXP ans = PROTECT(Rf_allocVector(REALSXP, 1));
  char errmsg[512]; errmsg[0] = 0;
  try {
    std::vector<GeneTree> gt = read_encoded_trees(enc);
    SpTree t; const int n = Rf_length(left);
    for (int i = 0; i < n; i++) {              // nodes come after their children
      if (INTEGER(left)[i] < 0) t.add_leaf(INTEGER(species)[i]);
      else t.join(INTEGER(left)[i], INTEGER(right)[i]);
    }
    t.root = n - 1;
    MdcOptions o; o.unrooted = Rf_asLogical(unrooted) == 1;
    o.exact_max = 0; o.max_clusters = 0; o.restarts = 0;
    std::vector<Group> gr; std::vector<Unit> un;
    std::vector<int> s(INTEGER(sp), INTEGER(sp) + Rf_length(sp));
    Search S(gt, gr, un, Rf_asInteger(nsp_), o, s, false);
    S.tree = t; S.use_tree();
    REAL(ans)[0] = S.eval_all();
  } catch (std::exception &e) { std::snprintf(errmsg, sizeof(errmsg), "%s", e.what()); }
  UNPROTECT(1);
  if (errmsg[0]) Rf_error("%s", errmsg);
  return ans;
}

}  // extern "C"
