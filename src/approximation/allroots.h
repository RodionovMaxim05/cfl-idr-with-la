#pragma once

#include <GraphBLAS.h>
#include <stdbool.h>
#include <stdint.h>

#include "cfl_idr.h"

#ifdef __cplusplus
extern "C" {
#endif

/// Per-pair mutual refinement of a converged component: the precision of on-demand
/// refinement, made affordable by sharing one pass among many pairs.
///
/// For every result pair r:
///   E_0(r)     = all edges
///   E_t+1(r)   = used_alpha(r, E_t(r)) & used_beta(r, E_t(r))
///   remove r  iff  some side has no derivation of r inside the fixpoint E(r)
/// where used_side(r, E) is the set of edges of the side's derivations of r that
/// use only E. Sides: Dyck of one kind (plain, then with `tree_automata` running
/// the escd4, par(2) x end and cnt automata over the other kind).
///
/// Speed: the items and rules of each side are built once; 1024 pairs run at
/// once, one bit per pair in each item and edge row (see allroots.cpp).
GrB_Info allroots_refine_converged(GrB_Matrix result, const IdrGraph *g,
								   bool tree_automata);

#ifdef __cplusplus
}
#endif
