#pragma once

#include <GraphBLAS.h>

#include "cfl_idr.h"
#include "grammar/grammar_analysis_utils.h"

/// Per-pair mutual refinement of a converged component: the precision of on-demand
/// refinement, made affordable by sharing one pass among many pairs.
///
/// For every result pair r:
///   E_0(r)     = all edges
///   E_t+1(r)   = the & over the sides of used_side(r, E_t(r))
///   remove r  iff  some side has no derivation of r inside the fixpoint E(r)
/// where a side is one of `grammars`, the grammars mutual refinement ran on `g`,
/// and used_side(r, E) is the set of edges of the derivations of r in it that use
/// only E.
///
/// Speed: 64 pairs run at once, one bit per pair in each item and edge word (see
/// allroots.c).
GrB_Info idr_all_roots(GrB_Matrix result, const IdrGraph *g,
					   const MRGrammar_t *grammars, int n_sides);
