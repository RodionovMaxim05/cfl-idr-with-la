#pragma once

#include <GraphBLAS.h>
#include <stdbool.h>
#include <stdint.h>

#include "cfl_idr.h"
#include "grammar/grammar_analysis_utils.h"

/**
 * @brief Prints a human-readable debug representation of an `IdrGraph`.
 *
 * Outputs graph metadata (vertex count, parenthesis/bracket/plain counts)
 * followed by a summary of each adjacency matrix using `GxB_print` with verbosity
 * level 2. If the graph pointer is `NULL`, prints a placeholder message.
 *
 * @param[in] g  Graph to print.
 */
void idr_graph_print(const IdrGraph *g);

/**
 * @brief Counts the total number of edges across all labeled and unlabeled matrices.
 *
 * Iterates over every matrix stored in the graph and sums their non-zero entry
 * counts (`nvals`). The result represents the total edge count in the multi-labeled
 * graph representation.
 *
 * @param[in] graph  Input graph. Must not be `NULL`.
 *
 * @return Total number of edges (non-zero entries) in the graph.
 */
GrB_Index idr_graph_count_edges(const IdrGraph *graph);

/**
 * @brief Returns the number of base terminals stored in an `IdrGraph`.
 *
 * Computes the count of parenthesis (`open_par`, `close_par`), bracket
 * (`open_bra`, `close_bra`), and optional unlabeled (`normal`) edge matrices,
 * excluding extra ordinary terminals in `plain`.
 *
 * @param[in] g  Source graph. Must not be `NULL`.
 *
 * @return Number of base terminal matrices (`2 * n_par + 2 * n_bra + has_normal`).
 */
static inline int64_t idr_graph_base_terms_count(const IdrGraph *g) {
	return 2 * g->n_par + 2 * g->n_bra + (g->normal != NULL ? 1 : 0);
}

/**
 * @brief Returns the total number of terminal matrices stored in an `IdrGraph`.
 *
 * Sums all base terminal matrices (parentheses, brackets, and optional
 * `normal`) together with the `n_plain` ordinary terminal matrices in `plain`.
 *
 * @param[in] g  Source graph. Must not be `NULL`.
 *
 * @return Total number of terminal matrices in the graph.
 */
static inline int64_t idr_graph_terms_count(const IdrGraph *g) {
	return idr_graph_base_terms_count(g) + g->n_plain;
}

/**
 * @brief Returns the number of `plain` terminals from `graph` used by `grammar`.
 *
 * Subtracts the number of base terminals in `graph` from the total terminal
 * count (`grammar->terms_count`) expected by the grammar specification.
 *
 * @param[in] grammar  Initialized grammar specification. Must not be `NULL`.
 * @param[in] graph    Source graph containing base and `plain` terminals.
 *                     Must not be `NULL`.
 *
 * @return Number of `plain` terminal matrices consumed by `grammar`.
 */
static inline int64_t idr_grammar_plain_count(const MRGrammar_t *grammar,
											  const IdrGraph *graph) {
	return grammar->terms_count - idr_graph_base_terms_count(graph);
}

/**
 * @brief Constructs an `IdrGraph` from an array of input adjacency matrices.
 *
 * The input array `input_matrices` must contain matrices in the following order:
 * 1. Parenthesis pairs: `[open_par[0], close_par[0], ..., open_par[n_par-1],
 * close_par[n_par-1]]`
 * 2. Bracket pairs:     `[open_bra[0], close_bra[0], ..., open_bra[n_bra-1],
 * close_bra[n_bra-1]]`
 * 3. Normal matrix:     `[normal]` (only if `has_normal == true`)
 * 4. Plain matrices:    `[plain[0], ..., plain[n_plain-1]]`
 *
 * When `filter_empty` is `true`, parenthesis/bracket types where either the opening
 * or closing matrix is empty (`nvals == 0`) are excluded from the output graph, and
 * their matrices are freed via `GrB_Matrix_free`. When `false`, all matrices are
 * adopted without filtering (with `NULL` entries replaced by empty `n × n`
 * `GrB_BOOL` matrices).
 *
 * @note The function adopts ownership of the input matrices: successful calls
 * transfer matrix handles to the output graph and set the corresponding slots in
 * `input_matrices` to `NULL`. On error or when filtering removes a pair, the
 * corresponding matrices are freed.
 *
 * @param[out] out            Output graph structure to populate. Must point to valid
 *                            memory.
 * @param[in]  input_matrices Array of input `GrB_Matrix` objects in the order
 *                            described above.
 * @param[in]  n_par          Number of parenthesis types in the input.
 * @param[in]  n_bra          Number of bracket types in the input.
 * @param[in]  has_normal     `true` if the input array includes a normal (epsilon)
 *                            matrix.
 * @param[in]  n_plain        Number of ordinary (non-bracket) terminal matrices
 *                            in the input.
 * @param[in]  n              Number of vertices in the graph.
 * @param[in]  filter_empty   If `true`, exclude empty parenthesis/bracket pairs.
 *
 * @return `GrB_SUCCESS` on success, or `GrB_OUT_OF_MEMORY` if allocation fails.
 */
GrB_Info build_idr_graph(IdrGraph *out, GrB_Matrix *input_matrices, int64_t n_par,
						 int64_t n_bra, bool has_normal, int64_t n_plain,
						 GrB_Index n, bool filter_empty);

/**
 * @brief Collects non-terminal and terminal adjacency matrices from an `IdrGraph`
 * into a flat array.
 *
 * Allocates a new array of `GrB_Matrix`. The first `nonterms_count` elements are
 * newly allocated `GrB_BOOL` matrices. The remaining elements contain direct
 * references to the graph's internal terminal matrices in the following order:
 * - `open_par[0]`, `open_par[1]`, ..., `open_par[n_par-1]`
 * - `close_par[0]`, `close_par[1]`, ..., `close_par[n_par-1]`
 * - `open_bra[0]`, `open_bra[1]`, ..., `open_bra[n_bra-1]`
 * - `close_bra[0]`, `close_bra[1]`, ..., `close_bra[n_bra-1]`
 * - `normal` (if present)
 * - `plain[0]`, `plain[1]`, ..., `plain[n_plain-1]`
 *
 * The caller is responsible for freeing the returned array with `free()` (after
 * freeing the first `nonterms_count` non-terminal matrices), but must not free the
 * terminal matrices, as they remain owned by the `IdrGraph`.
 *
 * @param[out] out             Pointer to receive the allocated array of matrices.
 * @param[in]  graph           Source graph. Must not be `NULL`.
 * @param[in]  nonterms_count  Number of non-terminal matrices to allocate at the
 *                             start of the array.
 * @param[in]  n_plain         Number of `plain` terminal matrices to include
 *                             (`0 ≤ n_plain ≤ graph->n_plain`).
 * @param[in]  config          Grammar configuration specifying layout strategy
 *                             (Alpha/Beta) and optional bracket exclusions.
 * @param[in]  k               Group size for terminal matrices.
 *
 * @return `GrB_SUCCESS` on success, or `GrB_OUT_OF_MEMORY` if allocation fails.
 */
GrB_Info idr_graph_collect_matrices(GrB_Matrix **out, const IdrGraph *graph,
									int64_t nonterms_count, int64_t n_plain,
									const MRGrammarConfig *config, int64_t k);

/**
 * @brief Constructs a unified boolean adjacency matrix from an `IdrGraph`.
 *
 * Combines all labeled and unlabeled edge matrices (parentheses, brackets,
 * optional `normal`, and `plain` terminals) into a single unweighted adjacency
 * matrix via element-wise logical OR.
 *
 * @param[out] out    Newly allocated `GrB_Matrix` (n × n, `GrB_BOOL`) holding the
 *                    unified adjacency.
 * @param[in]  graph  Input `IdrGraph`. Must not be `NULL`.
 *
 * @return `GrB_SUCCESS` on success, or a GraphBLAS error code on failure.
 */
GrB_Info idr_graph_to_adjacency(GrB_Matrix *out, const IdrGraph *graph);
