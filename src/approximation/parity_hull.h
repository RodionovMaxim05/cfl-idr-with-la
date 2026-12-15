#pragma once

#include <GraphBLAS.h>
#include <stdbool.h>

#include "cfl_idr.h"

/**
 * @brief The parity hull filter of one side.
 *
 * On side alpha the parentheses are matched exactly and every bracket is a free
 * letter (beta: the other way round). For a D-path (the exact kind balanced)
 * its parity vector holds the count of each free label mod 2; S(u, v) is the
 * set of the parity vectors of the D-paths from u to v. A path of the language
 * has every label balanced, so its vector is 0: the pair (u, v) is kept only if
 * 0 lies in the affine hull of S(u, v) over GF(2).
 *
 * @param[out] accepted  The kept pairs (u, v), u != v (n x n, `GrB_BOOL`).
 * @param[in]  graph     The graph of the step.
 * @param[in]  alpha     Side alpha (exact parentheses) or beta (exact brackets).
 *
 * @return `GrB_SUCCESS`, or `GrB_OUT_OF_MEMORY` / a GraphBLAS error code.
 */
GrB_Info parity_hull(GrB_Matrix *accepted, const IdrGraph *graph, bool alpha);
