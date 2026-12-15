#pragma once

#include <GraphBLAS.h>
#include <stdbool.h>

#include "cfl_idr.h"

/**
 * @brief The parity hull filter of one side.
 *
 * On side alpha the parentheses are matched exactly and every bracket is a free
 * label (beta: the other way round). A path's parity vector holds the count of
 * each free label mod 2. A path of the language has every label balanced, so
 * its vector is 0: a pair (u, v), u != v, linked by a path of the side's
 * default grammar, is kept only if 0 lies in the affine hull over GF(2) of the
 * vectors of those paths from u to v.
 * With more than 64 free labels the vectors are mapped linearly to 64 bits: 0
 * stays 0, so this is still sound, but may keep more pairs.
 *
 * @param[out] hull   The kept pairs (n x n, `GrB_BOOL`).
 * @param[in]  graph  The side's input graph.
 * @param[in]  alpha  Side alpha (exact parentheses) or beta (exact brackets).
 *
 * @return `GrB_SUCCESS`, or `GrB_OUT_OF_MEMORY` / a GraphBLAS error code.
 */
GrB_Info parity_hull(GrB_Matrix *hull, const IdrGraph *graph, bool alpha);
