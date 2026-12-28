#include "mdc.h"
#include <R_ext/Rdynload.h>

extern "C" {
SEXP C_mdc(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_mdc_batch(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_cluster_cost(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_search(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_eval_tree(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_coal_search(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_coal_tree(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_coal_simulate(SEXP, SEXP, SEXP, SEXP);
SEXP C_coal_mcmc(SEXP, SEXP, SEXP, SEXP);
SEXP C_coal_values(SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef calls[] = {
  {"C_mdc", (DL_FUNC) &C_mdc, 7},
  {"C_mdc_batch", (DL_FUNC) &C_mdc_batch, 6},
  {"C_cluster_cost", (DL_FUNC) &C_cluster_cost, 5},
  {"C_search", (DL_FUNC) &C_search, 9},
  {"C_eval_tree", (DL_FUNC) &C_eval_tree, 7},
  {"C_coal_search", (DL_FUNC) &C_coal_search, 7},
  {"C_coal_tree", (DL_FUNC) &C_coal_tree, 5},
  {"C_coal_simulate", (DL_FUNC) &C_coal_simulate, 4},
  {"C_coal_mcmc", (DL_FUNC) &C_coal_mcmc, 4},
  {"C_coal_values", (DL_FUNC) &C_coal_values, 5},
  {NULL, NULL, 0}
};

void R_init_PolyploidNet(DllInfo *dll) {
  R_registerRoutines(dll, NULL, calls, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
}
