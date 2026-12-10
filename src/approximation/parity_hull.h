#pragma once

#include <GraphBLAS.h>
#include <stdbool.h>
#include <stdint.h>

#include "cfl_idr.h"

#ifdef __cplusplus
extern "C" {
#endif

/// Parity hull filter of one side (alpha: 0, beta: 1): abstract interpretation of
/// the side's paths over the lattice of affine subspaces of a vector space.
///
/// Basis: V = GF(2)^k, k = the number of free labels. A free letter of label j
/// (open or close) maps to e_j, any other letter to 0, and h(w) is the sum over
/// the letters of w, so h(w) = 0 for every balanced w. This is PAR's parity, with
/// one bit per label instead of per label group.
///
/// Transitions, for H(u, v) = the affine hull of h over the u -> v paths that
/// are balanced in the exact kind:
///   H(u, u) >= {0}
///   H(u, v) >= {h(e)}                  for an edge e: u -> v
///   H(u, w) >= H(u, v) + H(v, w)       (sum of subspaces)
///   H(a, b) >= H(u, v)                 for exact (_i: a -> u, )_i: v -> b
/// where >= joins by the affine hull of the union. The lattice has height k + 1,
/// so each H grows at most k + 1 times.
///
/// Keeps in `reach` the pairs with 0 in H(u, v) (a real path w has h(w) = 0) and
/// sets `restricted`. The fixpoint runs on pairs of mutual-reachability classes
/// (see parity_hull.cpp).
GrB_Info parity_hull_restrict(GrB_Matrix reach, const IdrGraph *g, uint32_t side,
							  bool *restricted);

#ifdef __cplusplus
}
#endif
