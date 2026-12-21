#include "mutual_refinement.h"

#include <stdlib.h>
#include <string.h>

#include "allroots.h"
#include "grammar/grammar_analysis_utils.h"
#include "graph/remove_not_path.h"
#include "graph/split_into_components.h"
#include "idr_graph.h"
#include "internal/grb_utils.h"
#include "mutual_refinement_step.h"
#include "parity_hull.h"
#include "valueflow_approx.h"

#define RETURN_EMPTY                                                                \
	do {                                                                            \
		GRB_TRY(GrB_Matrix_new(result, GrB_BOOL, n, n));                            \
		goto cleanup;                                                               \
	} while (0)

/**
 * @brief Checks whether the selected grammar type requires the plain terminals.
 *
 * @param[in] grammar_type  Grammar variant selector.
 *
 * @return `true` if the grammar uses plain terminals, `false` otherwise.
 */
static inline bool idr_grammar_uses_plain_terms(IdrGrammarType grammar_type) {
	switch (grammar_type) {
		case IDR_ALIAS:
		case IDR_ALIAS_PARITY:
		case IDR_ALIAS_PARITY2:
		case IDR_ALIAS_SE:
		case IDR_ALIAS_EXCLUDE:
		case IDR_ALIAS_PROJECT:
		case IDR_ALIAS_ALL:
			return true;
		default:
			return false;
	}
}

/**
 * @brief Checks whether the selected grammar type includes the Project phase.
 *
 * @param[in] grammar_type  Grammar variant selector.
 *
 * @return `true` if the grammar executes the Project phase, `false` otherwise.
 */
static inline bool idr_grammar_has_project(IdrGrammarType grammar_type) {
	switch (grammar_type) {
		case IDR_PROJECT:
		case IDR_ALL:
		case IDR_ESCD4:
		case IDR_ALIAS_PROJECT:
		case IDR_ALIAS_ALL:
			return true;
		default:
			return false;
	}
}

/**
 * @brief Checks whether the selected grammar type includes the Exclude phase.
 *
 * @param[in] grammar_type  Grammar variant selector.
 *
 * @return `true` if the grammar executes the Exclude phase, `false` otherwise.
 */
static inline bool idr_grammar_has_exclude(IdrGrammarType grammar_type) {
	switch (grammar_type) {
		case IDR_EXCLUDE:
		case IDR_ALL:
		case IDR_ALIAS_EXCLUDE:
		case IDR_ALIAS_ALL:
			return true;
		default:
			return false;
	}
}

/**
 * @brief Computes the element-wise logical intersection of three boolean matrices.
 *
 * Performs `result = A ∧ B ∧ C` using GraphBLAS `GrB_Matrix_eWiseMult_BinaryOp`
 * with the `GrB_LAND` operator. If `C` is `NULL`, computes `A ∧ B`.
 *
 * @param[out] result  Output matrix (newly allocated, n × n, `GrB_BOOL`).
 * @param[in]  A       First input matrix.
 * @param[in]  B       Second input matrix.
 * @param[in]  C       Optional third input matrix; may be `NULL`.
 * @param[in]  n       Dimension of the square matrices.
 *
 * @return `GrB_SUCCESS` on success, or a GraphBLAS error code on failure.
 *         On error, `*result` is set to `NULL` and any temporary allocations
 *         are freed.
 */
static GrB_Info matrix_intersect3(GrB_Matrix *result, GrB_Matrix A, GrB_Matrix B,
								  GrB_Matrix C, GrB_Index n) {
	*result = NULL;

	GrB_Info info = GrB_Matrix_new(result, GrB_BOOL, n, n);
	if (info != GrB_SUCCESS) {
		return info;
	}

	info = GrB_Matrix_eWiseMult_BinaryOp(*result, C, NULL, GrB_LAND, A, B, NULL);
	if (info != GrB_SUCCESS) {
		GrB_Matrix_free(result);
		*result = NULL;
	}

	return info;
}

/**
 * @brief Propagates directed `call`/`ret` `plain` matrices hidden from the `alpha`
 * phase into `alpha_graph`.
 *
 * When `src_graph` provides the full `IdrAliasTerm` layout (`IDR_ALIAS_TERMS_COUNT`)
 * while `alpha` only processed the base terminals (`IDR_ALIAS_BASE_TERMS_COUNT`),
 * this helper expands `alpha_graph->plain` and populates slots
 * `[IDR_ALIAS_BASE_TERMS_COUNT .. IDR_ALIAS_TERMS_COUNT - 1]` by masking each
 * directed matrix in `src_graph` with the union of surviving `alpha_graph`
 * parentheses (`open_par` for `call` and `ret_bar`; `close_par` for `ret` and
 * `call_bar`).
 *
 * No-op if `src_graph` does not contain the directed alias slots or
 * `alpha_n_plain != IDR_ALIAS_BASE_TERMS_COUNT`.
 *
 * @param[in,out] alpha_graph    Graph produced by the `alpha` phase whose `plain`
 *                               array will be expanded.
 * @param[in]     src_graph      Input graph to the `alpha` phase holding the
 *                               directed `call`/`ret` matrices.
 * @param[in]     alpha_n_plain  Number of `plain` terminals processed by the `alpha`
 *                               grammar.
 *
 * @return `GrB_SUCCESS` on success, or a GraphBLAS error code on failure.
 */
static GrB_Info propagate_plain_to_alpha(IdrGraph *alpha_graph,
										 const IdrGraph *src_graph,
										 int64_t alpha_n_plain) {
	if (src_graph->n_plain < IDR_ALIAS_TERMS_COUNT ||
		alpha_n_plain != IDR_ALIAS_BASE_TERMS_COUNT) {
		return GrB_SUCCESS;
	}

	GrB_Info info = GrB_SUCCESS;
	const GrB_Index n = alpha_graph->n;
	GrB_Matrix open_union = NULL;
	GrB_Matrix close_union = NULL;

	GrB_Matrix *expanded_plain =
		(GrB_Matrix *)realloc((void *)alpha_graph->plain,
							  (size_t)IDR_ALIAS_TERMS_COUNT * sizeof(GrB_Matrix));
	if (!expanded_plain) {
		return GrB_OUT_OF_MEMORY;
	}
	alpha_graph->plain = expanded_plain;
	for (int64_t i = IDR_ALIAS_BASE_TERMS_COUNT; i < IDR_ALIAS_TERMS_COUNT; i++) {
		alpha_graph->plain[i] = NULL;
	}
	alpha_graph->n_plain = IDR_ALIAS_TERMS_COUNT;

	GRB_TRY(GrB_Matrix_new(&open_union, GrB_BOOL, n, n));
	GRB_TRY(GrB_Matrix_new(&close_union, GrB_BOOL, n, n));

	for (int64_t i = 0; i < alpha_graph->n_par; i++) {
		if (alpha_graph->open_par[i] != NULL) {
			GRB_TRY(GrB_eWiseAdd(open_union, NULL, NULL, GrB_LOR, open_union,
								 alpha_graph->open_par[i], NULL));
		}
		if (alpha_graph->close_par[i] != NULL) {
			GRB_TRY(GrB_eWiseAdd(close_union, NULL, NULL, GrB_LOR, close_union,
								 alpha_graph->close_par[i], NULL));
		}
	}

	const struct {
		IdrAliasTerm slot;
		GrB_Matrix mask;
	} directed_slots[] = {
		{IDR_ALIAS_CALL, open_union},
		{IDR_ALIAS_CALL_BAR, close_union},
		{IDR_ALIAS_RET, close_union},
		{IDR_ALIAS_RET_BAR, open_union},
	};

	for (size_t s = 0; s < 4; s++) {
		IdrAliasTerm slot = directed_slots[s].slot;
		GRB_TRY(GrB_Matrix_new(&alpha_graph->plain[slot], GrB_BOOL, n, n));
		if (src_graph->plain[slot] != NULL) {
			GRB_TRY(GrB_Matrix_eWiseMult_BinaryOp(
				alpha_graph->plain[slot], NULL, NULL, GrB_LAND,
				src_graph->plain[slot], directed_slots[s].mask, NULL));
		}
	}

cleanup:
	GrB_Matrix_free(&open_union);
	GrB_Matrix_free(&close_union);
	return info;
}

/**
 * @brief Reconstructs `beta_graph` parentheses from surviving directed `call`/`ret`
 * edges.
 *
 * Because custom `beta` grammars match interprocedural flow via aggregated directed
 * `plain` terminals rather than indexed parentheses, the raw `beta` extraction
 * leaves `open_par` and `close_par` empty.  This helper restores them for subsequent
 * refinement iterations by intersecting `alpha_graph` parentheses with the union of
 * surviving directed edges in `beta_graph`:
 * - `beta_graph->open_par[i]  = alpha_graph->open_par[i]  ∧ (call ∪ ret_bar)`
 * - `beta_graph->close_par[i] = alpha_graph->close_par[i] ∧ (ret  ∪ call_bar)`
 *
 * No-op if `beta_graph` does not include the full `IdrAliasTerm` layout or
 * `alpha_n_plain != IDR_ALIAS_BASE_TERMS_COUNT`.
 *
 * @param[in,out] beta_graph     Graph produced by the `beta` phase whose `open_par`
 *                               and `close_par` matrices will be updated in place.
 * @param[in]     alpha_graph    Graph from the preceding `alpha` phase providing the
 *                               candidate parenthesis matrices.
 * @param[in]     alpha_n_plain  Number of `plain` terminals processed by the `alpha`
 *                               grammar.
 *
 * @return `GrB_SUCCESS` on success, or a GraphBLAS error code on failure.
 */
static GrB_Info prune_beta_parens_from_directed(IdrGraph *beta_graph,
												const IdrGraph *alpha_graph,
												int64_t alpha_n_plain) {
	if (beta_graph->n_plain < IDR_ALIAS_TERMS_COUNT ||
		alpha_n_plain != IDR_ALIAS_BASE_TERMS_COUNT) {
		return GrB_SUCCESS;
	}

	GrB_Info info = GrB_SUCCESS;
	const GrB_Index n = beta_graph->n;
	GrB_Matrix valid_open = NULL;
	GrB_Matrix valid_close = NULL;
	GrB_Vector ones = NULL;
	GrB_Matrix identity = NULL;

	GRB_TRY(GrB_Matrix_new(&valid_open, GrB_BOOL, n, n));
	GRB_TRY(GrB_Matrix_new(&valid_close, GrB_BOOL, n, n));

	// open_par[i] = call_i ∪ retbar_i  =>  plain[CALL] ∪ plain[RET_BAR]
	GRB_TRY(GrB_eWiseAdd(valid_open, NULL, NULL, GrB_LOR,
						 beta_graph->plain[IDR_ALIAS_CALL],
						 beta_graph->plain[IDR_ALIAS_RET_BAR], NULL));

	// close_par[i] = ret_i ∪ callbar_i  =>  plain[RET] ∪ plain[CALL_BAR]
	GRB_TRY(GrB_eWiseAdd(valid_close, NULL, NULL, GrB_LOR,
						 beta_graph->plain[IDR_ALIAS_RET],
						 beta_graph->plain[IDR_ALIAS_CALL_BAR], NULL));

	// Preserve self-loops (e.g., on globals) that survived alpha in any paren matrix
	if (alpha_graph->n_par > 0) {
		GRB_TRY(GrB_Vector_new(&ones, GrB_BOOL, n));
		GRB_TRY(GrB_Vector_assign_BOOL(ones, NULL, NULL, true, GrB_ALL, n, NULL));
		GRB_TRY(GrB_Matrix_diag(&identity, ones, 0));
		GrB_Vector_free(&ones);

		for (int64_t i = 0; i < alpha_graph->n_par; i++) {
			if (alpha_graph->open_par[i] != NULL) {
				GRB_TRY(GrB_Matrix_eWiseMult_BinaryOp(
					valid_open, NULL, GrB_LOR, GrB_LAND, alpha_graph->open_par[i],
					identity, NULL));
			}
			if (alpha_graph->close_par[i] != NULL) {
				GRB_TRY(GrB_Matrix_eWiseMult_BinaryOp(
					valid_close, NULL, GrB_LOR, GrB_LAND, alpha_graph->close_par[i],
					identity, NULL));
			}
		}

		GrB_Matrix_free(&identity);
	}

	for (int64_t i = 0; i < alpha_graph->n_par; i++) {
		GRB_TRY(GrB_Matrix_eWiseMult_BinaryOp(beta_graph->open_par[i], NULL, NULL,
											  GrB_LAND, alpha_graph->open_par[i],
											  valid_open, NULL));
		GRB_TRY(GrB_Matrix_eWiseMult_BinaryOp(beta_graph->close_par[i], NULL, NULL,
											  GrB_LAND, alpha_graph->close_par[i],
											  valid_close, NULL));
	}

cleanup:
	GrB_Vector_free(&ones);
	GrB_Matrix_free(&identity);
	GrB_Matrix_free(&valid_open);
	GrB_Matrix_free(&valid_close);
	return info;
}

/**
 * @brief Core mutual-refinement algorithm for a single (non-decomposed) graph.
 *
 * Implements the iterative grammar-based refinement loop:
 * - Executes Alpha, Beta, and optional Project/Exclude phases.
 * - Intersects results from different phases to tighten the approximation.
 * - Checks for convergence (edge count stability) and recurses if needed.
 * - Supports on-demand analysis via `target_path` for early termination.
 * - Applies value-flow post-processing if requested.
 *
 * Uses `run_cfl_step` for each grammar phase and `build_idr_graph` to construct
 * refined graphs from extracted edges.
 *
 * @param[out] result        Output reachability matrix (n × n, `GrB_BOOL`).
 * @param[in]  graph         Input graph to analyze.
 * @param[in]  consume       If `true`, frees input `graph` memory after processing.
 * @param[in]  grammar_type  Grammar variant controlling refinement behavior.
 * @param[in]  valueflow     If `true`, apply value-flow post-processing.
 * @param[in]  filter_empty  If `true`, filter empty parenthesis/bracket pairs.
 * @param[in]  target_path   Optional target path for on-demand analysis.
 * @param[in]  cache         Cache for intermediate CFL results.
 *
 * @return `GrB_SUCCESS` on success, or a GraphBLAS/LAGraph error code on failure.
 */
static GrB_Info mutual_refinement_single(GrB_Matrix *result, const IdrGraph *graph,
										 bool consume, IdrGrammarType grammar_type,
										 const IdrGrammar *custom_grammar,
										 bool valueflow, bool filter_empty,
										 bool all_roots, bool hull_filter,
										 const TargetPath *target_path,
										 MRCache *cache) {
	GrB_Info info = GrB_SUCCESS;

	bool has_normal = (graph->normal != NULL);
	bool use_alias = idr_grammar_uses_plain_terms(grammar_type);

	bool target_found = false;
	const GrB_Index n = graph->n;

	MRGrammar_t alpha_grammar = {0};
	GrB_Matrix alpha_reach = NULL;
	GrB_Matrix *alpha_edges = NULL;
	IdrGraph alpha_graph = {0};

	MRGrammar_t beta_grammar = {0};
	bool beta_owned = false;
	GrB_Matrix beta_reach = NULL;
	GrB_Matrix *beta_edges = NULL;
	IdrGraph beta_graph = {0};

	GrB_Matrix project_reach = NULL;
	GrB_Matrix *project_edges = NULL;
	IdrGraph project_graph = {0};

	GrB_Matrix *exclude_edges = NULL;
	IdrGraph exclude_graph = {0};

	IdrGraph filtered_graph = {0};

	GrB_Matrix hull = NULL;

	GrB_Index initial_edge_count = idr_graph_count_edges(graph);
	if (initial_edge_count == 0) {
		RETURN_EMPTY;
	}

	int64_t alpha_terms_count = 0;
	int64_t beta_terms_count = 0;
	int64_t project_terms_count = 0;
	int64_t exclude_terms_count = 0;

	// Alpha phase
	int64_t graph_n_par = graph->n_par;
	int64_t graph_n_bra = graph->n_bra;
	int64_t alpha_plain_limit =
		(use_alias && graph->n_plain > IDR_ALIAS_BASE_TERMS_COUNT)
			? IDR_ALIAS_BASE_TERMS_COUNT
			: graph->n_plain;

	alpha_grammar = get_alpha_grammar(grammar_type, graph->n_par, graph->n_bra,
									  has_normal, alpha_plain_limit);
	if (!alpha_grammar.rules) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}

	alpha_terms_count = alpha_grammar.terms_count;
	int64_t alpha_n_plain = idr_grammar_plain_count(&alpha_grammar, graph);
	alpha_edges = (GrB_Matrix *)calloc(alpha_terms_count, sizeof(GrB_Matrix));
	if (!alpha_edges) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}

	// with `hull_filter`, only the pairs the parity hull keeps root the side's
	// edges
	const bool use_hull = hull_filter && target_path == NULL;
	if (use_hull) {
		GRB_TRY(parity_hull(&hull, graph, true));
	}
	GRB_TRY(run_cfl_step(graph, alpha_grammar, GRAMMAR_TAG_ALPHA, target_path, cache,
						 hull, &alpha_reach, &alpha_edges, &target_found));
	GrB_Matrix_free(&hull);

	if (target_path != NULL && !target_found) {
		if (consume) {
			idr_graph_free(graph);
		}
		RETURN_EMPTY;
	}

	GRB_TRY(build_idr_graph(&alpha_graph, alpha_edges, graph_n_par, graph_n_bra,
							has_normal, alpha_n_plain, n, filter_empty));
	free((void *)alpha_edges);
	alpha_edges = NULL;

	if (custom_grammar != NULL) {
		GRB_TRY(propagate_plain_to_alpha(&alpha_graph, graph, alpha_n_plain));
	}
	if (consume) {
		idr_graph_free(graph);
	}

	// Beta phase
	int64_t alpha_n_par = alpha_graph.n_par;
	int64_t alpha_n_bra = alpha_graph.n_bra;

	if (custom_grammar != NULL) {
		beta_grammar.config = (MRGrammarConfig){
			.kind = MR_GRAMMAR_BETA,
			.exclude_index = -1,
		};
		beta_grammar.k = 1;
		beta_grammar.nonterms_count = custom_grammar->nonterms_count;
		beta_grammar.terms_count = custom_grammar->terms_count;
		beta_grammar.rules_count = custom_grammar->rules_count;
		beta_grammar.rules = (LAGraph_rule_EWCNF *)custom_grammar->rules;
	} else {
		beta_grammar = get_beta_grammar(grammar_type, alpha_graph.n_par,
										alpha_graph.n_bra, has_normal);
		if (!beta_grammar.rules) {
			info = GrB_OUT_OF_MEMORY;
			goto cleanup;
		}
		beta_owned = true;
	}

	beta_terms_count = beta_grammar.terms_count;
	int64_t beta_n_plain =
		(custom_grammar != NULL)
			? alpha_graph.n_plain
			: idr_grammar_plain_count(&beta_grammar, &alpha_graph);
	beta_edges = (GrB_Matrix *)calloc(beta_terms_count, sizeof(GrB_Matrix));
	if (!beta_edges) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}

	if (use_hull) {
		GRB_TRY(parity_hull(&hull, &alpha_graph, false));
	}
	GRB_TRY(run_cfl_step(&alpha_graph, beta_grammar, GRAMMAR_TAG_BETA, target_path,
						 cache, hull, &beta_reach, &beta_edges, &target_found));
	GrB_Matrix_free(&hull);

	if (target_path != NULL && !target_found) {
		RETURN_EMPTY;
	}

	GRB_TRY(build_idr_graph(&beta_graph, beta_edges, alpha_n_par, alpha_n_bra,
							has_normal, beta_n_plain, n, filter_empty));
	free((void *)beta_edges);
	beta_edges = NULL;

	if (custom_grammar != NULL) {
		GRB_TRY(prune_beta_parens_from_directed(&beta_graph, &alpha_graph,
												alpha_n_plain));
	}
	idr_graph_free(&alpha_graph);

	// Optional: Project phase

	if (idr_grammar_has_project(grammar_type)) {
		int64_t beta_n_par = beta_graph.n_par;
		int64_t beta_n_bra = beta_graph.n_bra;
		int64_t project_plain_limit =
			(use_alias && beta_graph.n_plain > IDR_ALIAS_BASE_TERMS_COUNT)
				? IDR_ALIAS_BASE_TERMS_COUNT
				: beta_graph.n_plain;

		MRGrammar_t project_grammar =
			get_project_grammar(grammar_type, beta_graph.n_par, beta_graph.n_bra,
								has_normal, project_plain_limit);
		if (!project_grammar.rules) {
			info = GrB_OUT_OF_MEMORY;
			goto cleanup;
		}

		project_terms_count = project_grammar.terms_count;
		int64_t project_n_plain =
			idr_grammar_plain_count(&project_grammar, &beta_graph);
		project_edges =
			(GrB_Matrix *)calloc(project_terms_count, sizeof(GrB_Matrix));
		if (!project_edges) {
			grammar_free(&project_grammar);
			info = GrB_OUT_OF_MEMORY;
			goto cleanup;
		}

		GRB_TRY(run_cfl_step(&beta_graph, project_grammar, GRAMMAR_TAG_PROJECT,
							 target_path, cache, NULL, &project_reach,
							 &project_edges, &target_found));
		grammar_free(&project_grammar);

		if (target_path != NULL && !target_found) {
			RETURN_EMPTY;
		}

		GRB_TRY(build_idr_graph(&project_graph, project_edges, beta_n_par,
								beta_n_bra, has_normal, project_n_plain, n,
								filter_empty));

		free((void *)project_edges);
		project_edges = NULL;

		if (custom_grammar != NULL) {
			GRB_TRY(propagate_plain_to_alpha(&project_graph, &beta_graph,
											 project_n_plain));
		}
		idr_graph_free(&beta_graph);
	}

	// Optional: Exclude phase

	const IdrGraph *final_graph =
		(idr_grammar_has_project(grammar_type)) ? &project_graph : &beta_graph;

	if (idr_grammar_has_exclude(grammar_type)) {
		const IdrGraph *cur_graph = final_graph;

		for (int64_t ex_bra = 0; ex_bra < cur_graph->n_bra; ex_bra++) {
			int64_t cur_n_par = cur_graph->n_par;
			int64_t cur_n_bra = cur_graph->n_bra;
			int64_t cur_plain_limit =
				(use_alias && cur_graph->n_plain > IDR_ALIAS_BASE_TERMS_COUNT)
					? IDR_ALIAS_BASE_TERMS_COUNT
					: cur_graph->n_plain;

			MRGrammar_t exclude_grammar =
				get_exclude_grammar(grammar_type, cur_n_par, cur_n_bra, has_normal,
									cur_plain_limit, ex_bra);
			if (!exclude_grammar.rules) {
				info = GrB_OUT_OF_MEMORY;
				goto cleanup;
			}

			exclude_terms_count = exclude_grammar.terms_count;
			int64_t exclude_n_plain =
				idr_grammar_plain_count(&exclude_grammar, cur_graph);
			exclude_edges =
				(GrB_Matrix *)calloc(exclude_terms_count, sizeof(GrB_Matrix));
			if (!exclude_edges) {
				grammar_free(&exclude_grammar);
				info = GrB_OUT_OF_MEMORY;
				goto cleanup;
			}

			GrB_Matrix cur_reach = NULL;

			GRB_TRY(run_cfl_step(cur_graph, exclude_grammar,
								 GRAMMAR_TAG_EXCLUDE_BASE + (uint32_t)ex_bra,
								 target_path, cache, NULL, &cur_reach,
								 &exclude_edges, &target_found));
			grammar_free(&exclude_grammar);
			GrB_Matrix_free(&cur_reach);

			if (target_path != NULL && !target_found) {
				RETURN_EMPTY;
			}

			IdrGraph next_exclude_graph = {0};
			GRB_TRY(build_idr_graph(&next_exclude_graph, exclude_edges, cur_n_par,
									cur_n_bra, has_normal, exclude_n_plain, n,
									filter_empty));

			free((void *)exclude_edges);
			exclude_edges = NULL;

			if (custom_grammar != NULL) {
				info = propagate_plain_to_alpha(&next_exclude_graph, cur_graph,
												exclude_n_plain);
				if (info != GrB_SUCCESS) {
					idr_graph_free(&next_exclude_graph);
					goto cleanup;
				}
			}

			idr_graph_free(&exclude_graph);
			exclude_graph = next_exclude_graph;
			cur_graph = &exclude_graph;
		}
		final_graph = cur_graph;
	}

	if (valueflow) {
		GRB_TRY(
			apply_valueflow_over_approx(&filtered_graph, final_graph, &beta_reach));
		final_graph = &filtered_graph;
	}

	GrB_Index final_edge_count = idr_graph_count_edges(final_graph);

	// Check convergence
	if (final_edge_count == 0 || initial_edge_count == final_edge_count) {
		// Stability has been achieved

		if (target_path) {
			*result = alpha_reach;
			alpha_reach = NULL;
		} else {
			info =
				matrix_intersect3(result, alpha_reach, beta_reach, project_reach, n);
			if (info == GrB_SUCCESS && final_edge_count > 0 && all_roots &&
				!custom_grammar) {
				const MRGrammar_t sides[] = {alpha_grammar, beta_grammar};
				info = idr_all_roots(*result, final_graph, sides, 2);
			}
		}
	} else {
		GrB_Matrix_free(&alpha_reach);
		GrB_Matrix_free(&beta_reach);
		GrB_Matrix_free(&project_reach);

		// Recursive refinement
		GRB_TRY(mutual_refinement(result, final_graph, grammar_type, custom_grammar,
								  valueflow, filter_empty, all_roots, hull_filter,
								  target_path, cache));
	}

cleanup:
	GrB_Matrix_free(&hull);
	idr_graph_free(&filtered_graph);
	if (exclude_edges) {
		for (int64_t i = 0; i < exclude_terms_count; i++) {
			GrB_Matrix_free(&exclude_edges[i]);
		}
		free((void *)exclude_edges);
	}
	idr_graph_free(&exclude_graph);
	GrB_Matrix_free(&project_reach);
	if (project_edges) {
		for (int64_t i = 0; i < project_terms_count; i++) {
			GrB_Matrix_free(&project_edges[i]);
		}
		free((void *)project_edges);
	}
	idr_graph_free(&project_graph);
	GrB_Matrix_free(&beta_reach);
	if (beta_edges) {
		for (int64_t i = 0; i < beta_terms_count; i++) {
			GrB_Matrix_free(&beta_edges[i]);
		}
		free((void *)beta_edges);
	}
	idr_graph_free(&beta_graph);
	if (beta_owned) {
		grammar_free(&beta_grammar);
	}
	GrB_Matrix_free(&alpha_reach);
	if (alpha_edges) {
		for (int64_t i = 0; i < alpha_terms_count; i++) {
			GrB_Matrix_free(&alpha_edges[i]);
		}
		free((void *)alpha_edges);
	}
	idr_graph_free(&alpha_graph);
	grammar_free(&alpha_grammar);

	return info;
}

GrB_Info mutual_refinement_with_components(
	GrB_Matrix *result, IdrGraph *components, GrB_Index **vertex_maps,
	GrB_Index comp_count, GrB_Index global_n, IdrGrammarType grammar_type,
	const IdrGrammar *custom_grammar, bool valueflow, bool filter_empty,
	bool all_roots, bool hull_filter, const TargetPath *target_path,
	MRCache *cache) {
	GrB_Info info = GrB_SUCCESS;

	GrB_Matrix single_path = NULL;
	GrB_Matrix comp_result = NULL;
	IdrGraph reduced_comp = {0};
	bool reduced_owned = false;

	GRB_TRY(GrB_Matrix_new(result, GrB_BOOL, global_n, global_n));

	for (GrB_Index c = 0; c < comp_count; c++) {
		IdrGraph *comp = &components[c];
		GrB_Index *vmap = vertex_maps[c];
		const GrB_Index comp_n = comp->n;

		if (target_path != NULL) {
			// Search for local src/tgt indices in this component

			GrB_Index local_src = GrB_INDEX_MAX;
			GrB_Index local_tgt = GrB_INDEX_MAX;
			for (GrB_Index i = 0; i < comp_n; i++) {
				if (vmap[i] == target_path->src) {
					local_src = i;
				}
				if (vmap[i] == target_path->tgt) {
					local_tgt = i;
				}
				if (local_src != GrB_INDEX_MAX && local_tgt != GrB_INDEX_MAX) {
					break;
				}
			}
			if (local_src == GrB_INDEX_MAX || local_tgt == GrB_INDEX_MAX) {
				continue;
			}

			GRB_TRY(GrB_Matrix_new(&single_path, GrB_BOOL, comp_n, comp_n));
			GRB_TRY(
				GrB_Matrix_setElement_BOOL(single_path, true, local_src, local_tgt));

			const IdrGraph *to_process = comp;
			bool consume = false;
			if (!is_all_pairs(single_path, comp_n)) {
				GRB_TRY(remove_not_path(&reduced_comp, comp, single_path));
				reduced_owned = true;
				to_process = &reduced_comp;
				consume = true;
			}
			GrB_Matrix_free(&single_path);

			TargetPath local_target = {.src = local_src, .tgt = local_tgt};
			GRB_TRY(mutual_refinement_single(&comp_result, to_process, consume,
											 grammar_type, custom_grammar, valueflow,
											 filter_empty, all_roots, hull_filter,
											 &local_target, cache));
			if (reduced_owned) {
				idr_graph_free(&reduced_comp);
				reduced_owned = false;
			}
		} else {
			GRB_TRY(mutual_refinement_single(&comp_result, comp, true, grammar_type,
											 custom_grammar, valueflow, filter_empty,
											 all_roots, hull_filter, NULL, cache));
			idr_graph_free(comp);
		}

		GrB_Index nnz = 0;
		GRB_TRY(GrB_Matrix_nvals(&nnz, comp_result));
		if (nnz > 0) {
			GRB_TRY(GrB_Matrix_assign(*result, NULL, GrB_LOR, comp_result, vmap,
									  comp_n, vmap, comp_n, NULL));
		}
		GrB_Matrix_free(&comp_result);

		if (target_path == NULL) {
			free(vmap);
			vertex_maps[c] = NULL;
		}
	}

cleanup:
	GrB_Matrix_free(&single_path);
	GrB_Matrix_free(&comp_result);
	if (reduced_owned) {
		idr_graph_free(&reduced_comp);
	}
	return info;
}

GrB_Info mutual_refinement(GrB_Matrix *result, const IdrGraph *graph,
						   IdrGrammarType grammar_type,
						   const IdrGrammar *custom_grammar, bool valueflow,
						   bool filter_empty, bool all_roots, bool hull_filter,
						   const TargetPath *target_path, MRCache *cache) {
	GrB_Info info = GrB_SUCCESS;

	IdrGraph *components = NULL;
	GrB_Index **vertex_maps = NULL;
	GrB_Index comp_count = 0;

	GRB_TRY(split_IdrGraph_into_components(graph, &components, &vertex_maps,
										   &comp_count, custom_grammar != NULL));

	GRB_TRY(mutual_refinement_with_components(
		result, components, vertex_maps, comp_count, graph->n, grammar_type,
		custom_grammar, valueflow, filter_empty, all_roots, hull_filter, target_path,
		cache));

cleanup:
	for (GrB_Index c = 0; c < comp_count; c++) {
		idr_graph_free(&components[c]);
		free(vertex_maps[c]);
	}
	free(components);
	free((void *)vertex_maps);
	return info;
}
