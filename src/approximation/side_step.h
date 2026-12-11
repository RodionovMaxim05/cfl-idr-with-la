#pragma once

#include <GraphBLAS.h>
#include <stdbool.h>
#include <stdint.h>

#include "cfl_idr.h"

#ifdef __cplusplus
extern "C" {
#endif

/// One alpha or beta step of mutual refinement on the side pass with 64 states:
/// a single root standing for every pair, over all edges. `reach` gets the accepted
/// off-diagonal pairs (restricted by the parity hull if `hull`), `edges` (`terms`
/// entries) the used edges in the straight terminal order.
GrB_Info side_pass_step(const IdrGraph *g, bool alpha, bool hull, int64_t terms,
						GrB_Matrix *reach, GrB_Matrix *edges);

#ifdef __cplusplus
}
#endif
