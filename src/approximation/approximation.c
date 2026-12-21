#include <GraphBLAS.h>
#include <LAGraph.h>
#include <LAGraphX.h>

#include "cfl_idr.h"
#include "grammar/grammar_analysis_utils.h"
#include "graph/condensate_graph.h"
#include "graph/remove_not_path.h"
#include "graph/split_into_components.h"
#include "graph/valueflow_extensions.h"
#include "idr_graph.h"
#include "internal/grb_utils.h"
#include "mr_cache.h"
#include "mutual_refinement.h"
#include "utils/extract_edges.h"
#include "utils/extract_paths.h"
#include "valueflow_approx.h"

/**
 * @brief Processes a single strongly-connected component to compute its
 * under-approximation of Dyck-reachable paths.
 *
 * This static helper function performs CFL-reachability analysis on an isolated
 * graph component using the `LAGraph_CFL_AllPaths` engine.
 *
 * @param[out] result     Global result matrix (n × n, `GrB_BOOL`) to accumulate
 *                        reachable pairs.
 * @param[in]  comp       Component graph to analyze. Ownership remains with caller.
 * @param[in]  vmap       Vertex mapping array: `vmap[local_idx] → global_idx`.
 * @param[in]  valueflow  If `true`, apply value-flow constraints.
 *
 * @return `GrB_SUCCESS` on success, or a GraphBLAS/LAGraph error code on failure.
 *         Common errors: `GrB_OUT_OF_MEMORY`, `GrB_INVALID_VALUE`.
 */
static GrB_Info process_under_approx_component(GrB_Matrix result, IdrGraph *comp,
											   GrB_Index *vmap, bool valueflow) {
	GrB_Info info = GrB_SUCCESS;
	char msg[LAGRAPH_MSG_LEN];

	GrB_Matrix *reach_matrices = NULL;
	GrB_Matrix *adj_matrices = NULL;
	GrB_Matrix comp_result = NULL;
	MRGrammar_t grammar = {0};

	grammar = get_dyck_grammar(comp->n_par, comp->n_bra, comp->normal != NULL);
	if (!grammar.rules) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}

	MRGrammarConfig dummy_modifier = {.kind = MR_GRAMMAR_ALPHA, .exclude_index = -1};
	GRB_TRY(idr_graph_collect_matrices(&adj_matrices, comp, grammar.nonterms_count,
									   0, &dummy_modifier, grammar.k));

	size_t symbols_amount = (size_t)(grammar.nonterms_count + grammar.terms_count);

	reach_matrices = (GrB_Matrix *)calloc(symbols_amount, sizeof(GrB_Matrix));
	if (!reach_matrices) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}

	GRB_TRY(LAGraph_CFL_reachability_adv(
		reach_matrices, adj_matrices, symbols_amount, grammar.rules,
		grammar.rules_count, msg, OPT_EMPTY | OPT_BLOCK));

	GRB_TRY(GrB_Matrix_new(&comp_result, GrB_BOOL, comp->n, comp->n));
	GRB_TRY(extract_non_trivial_paths(&comp_result, reach_matrices[NT_START]));

	if (valueflow) {
		GRB_TRY(apply_valueflow_under_approx(&comp_result, reach_matrices,
											 adj_matrices, grammar, comp));
	}

	GrB_Index nnz = 0;
	GRB_TRY(GrB_Matrix_nvals(&nnz, comp_result));
	if (nnz > 0) {
		GRB_TRY(GrB_Matrix_assign(result, NULL, GrB_LOR, comp_result, vmap, comp->n,
								  vmap, comp->n, NULL));
	}

cleanup:
	if (adj_matrices) {
		for (int i = 0; i < grammar.nonterms_count; i++) {
			GrB_free(&adj_matrices[i]);
		}
		free((void *)adj_matrices);
	}
	if (reach_matrices) {
		for (size_t i = 0; i < symbols_amount; i++) {
			GrB_free(&reach_matrices[i]);
		}
		free((void *)reach_matrices);
	}
	GrB_Matrix_free(&comp_result);
	grammar_free(&grammar);
	return info;
}

GrB_Info idr_get_under_approx(GrB_Matrix *result, const IdrGraph *graph,
							  bool valueflow) {
	GrB_Info info = GrB_SUCCESS;

	IdrGraph *components = NULL;
	GrB_Index **vertex_maps = NULL;
	GrB_Index comp_count = 0;

	GRB_TRY(GrB_Matrix_new(result, GrB_BOOL, graph->n, graph->n));
	GRB_TRY(split_IdrGraph_into_components(graph, &components, &vertex_maps,
										   &comp_count, false));

	for (GrB_Index c = 0; c < comp_count; c++) {
		info = process_under_approx_component(*result, &components[c],
											  vertex_maps[c], valueflow);
		idr_graph_free(&components[c]);
		free(vertex_maps[c]);
		if (info != GrB_SUCCESS) {
			break;
		}
	}

cleanup:
	free(components);
	free((void *)vertex_maps);
	return info;
}

static GrB_Info validate_custom_grammar(const IdrGrammar *custom_grammar,
										const IdrGraph *graph, bool filter_empty) {
	if (custom_grammar == NULL) {
		return GrB_SUCCESS;
	}
	if (filter_empty || custom_grammar->rules == NULL ||
		custom_grammar->nonterms_count <= 0 || custom_grammar->rules_count <= 0) {
		return GrB_INVALID_VALUE;
	}

	int64_t expected_terms = 2 * graph->n_par + 2 * graph->n_bra +
							 (graph->normal != NULL ? 1 : 0) + graph->n_plain;
	if (custom_grammar->terms_count != expected_terms) {
		return GrB_INVALID_VALUE;
	}
	return GrB_SUCCESS;
}

static GrB_Info over_approx(GrB_Matrix *result, const IdrGraph *graph,
							IdrGrammarType grammar_type,
							const IdrGrammar *custom_grammar,
							GrB_Matrix under_approx, bool valueflow,
							bool filter_empty, bool all_roots, bool hull_filter) {
	if (!result || !graph) {
		return GrB_NULL_POINTER;
	}

	GrB_Info info = GrB_SUCCESS;
	GRB_TRY(validate_custom_grammar(custom_grammar, graph, filter_empty));

	MRCache cache = {0};
	mr_cache_init(&cache);

	CondensationResult cr = {0};
	GrB_Matrix mr_result = NULL;

	if (under_approx == NULL) {
		GRB_TRY(mutual_refinement(result, graph, grammar_type, custom_grammar,
								  valueflow, filter_empty, all_roots, hull_filter,
								  NULL, &cache));
		goto cleanup;
	}

	// Collapse mutually reachable vertices
	GRB_TRY(condensate_from_under_approx(&cr, graph, under_approx));

	GRB_TRY(mutual_refinement(&mr_result, &cr.condensed_graph, grammar_type,
							  custom_grammar, valueflow, filter_empty, all_roots,
							  hull_filter, NULL, &cache));

	GRB_TRY(expand_result(result, mr_result, cr.components, graph->n));

cleanup:
	GrB_Matrix_free(&mr_result);
	condensation_result_free(&cr);
	mr_cache_free(&cache);
	return info;
}

GrB_Info idr_get_over_approx_custom(GrB_Matrix *result, const IdrGraph *graph,
									IdrGrammarType grammar_type,
									const IdrGrammar *custom_grammar,
									GrB_Matrix under_approx, bool valueflow,
									bool filter_empty) {
	return over_approx(result, graph, grammar_type, custom_grammar, under_approx,
					   valueflow, filter_empty, false, false);
}

GrB_Info idr_get_over_approx_refined(GrB_Matrix *result, const IdrGraph *graph,
									 IdrGrammarType grammar_type,
									 GrB_Matrix under_approx, bool valueflow,
									 bool filter_empty, bool all_roots,
									 bool hull_filter) {
	return over_approx(result, graph, grammar_type, NULL, under_approx, valueflow,
					   filter_empty, all_roots, hull_filter);
}

GrB_Info idr_get_over_approx(GrB_Matrix *result, const IdrGraph *graph,
							 IdrGrammarType grammar_type, GrB_Matrix under_approx,
							 bool valueflow, bool filter_empty) {
	return idr_get_over_approx_custom(result, graph, grammar_type, NULL,
									  under_approx, valueflow, filter_empty);
}
