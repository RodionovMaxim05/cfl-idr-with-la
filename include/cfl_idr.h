#pragma once

/**
 * @file cfl_idr.h
 * @brief Public API for CFL-based Dyck-reachability approximation methods.
 */

#include <GraphBLAS.h>
#include <LAGraphX.h>
#include <stdbool.h>
#include <stdint.h>

#if defined(__cplusplus)
extern "C" {
#endif

/**
 * @brief Standard indices into `IdrGraph` plain for alias-analysis terminals.
 *
 * Used by grammars in the `IDR_ALIAS*` family:
 * - Indices `[0 .. IDR_ALIAS_BASE_TERMS_COUNT - 1]` hold base intraprocedural
 *   terminals shared between both refinement phases.
 * - Indices `[IDR_ALIAS_BASE_TERMS_COUNT .. IDR_ALIAS_TERMS_COUNT - 1]` hold
 *   aggregated directed interprocedural edges (`call` / `ret` and their inverses).
 *   These terminals are hidden from the context-sensitive grammar — which models
 *   calls and returns via paired parentheses (`open_par` / `close_par`) — and are
 *   visible only to the field-sensitive phase.
 */
typedef enum {
	IDR_ALIAS_ADDR = 0,			///< Forward address-of edge (`addr`)
	IDR_ALIAS_ADDR_BAR,			///< Reverse address-of edge (`addr_bar`)
	IDR_ALIAS_COPY,				///< Forward copy/assignment edge (`copy`)
	IDR_ALIAS_COPY_BAR,			///< Reverse copy/assignment edge (`copy_bar`)
	IDR_ALIAS_STORE,			///< Forward store edge (`store`)
	IDR_ALIAS_STORE_BAR,		///< Reverse store edge (`store_bar`)
	IDR_ALIAS_LOAD,				///< Forward load edge (`load`)
	IDR_ALIAS_LOAD_BAR,			///< Reverse load edge (`load_bar`)
	IDR_ALIAS_VGEP,				///< Forward variant GEP edge (`vgep`)
	IDR_ALIAS_VGEP_BAR,			///< Reverse variant GEP edge (`vgep_bar`)
	IDR_ALIAS_BASE_TERMS_COUNT, ///< Number of base alias terminal types

	IDR_ALIAS_CALL = IDR_ALIAS_BASE_TERMS_COUNT, ///< Forward call edge (`call`)
	IDR_ALIAS_CALL_BAR,							 ///< Reverse call edge (`call_bar`)
	IDR_ALIAS_RET,								 ///< Forward return edge (`ret`)
	IDR_ALIAS_RET_BAR,							 ///< Reverse return edge (`ret_bar`)
	IDR_ALIAS_TERMS_COUNT ///< Total number of alias terminal types
} IdrAliasTerm;

/**
 * @brief Sparse-matrix representation of a Dyck-reachability graph.
 *
 * The graph encodes labeled and unlabeled edges as separate GraphBLAS matrices:
 * - Each pair of opening / closing matrices corresponds to one parenthesis or
 *   bracket type (indexed `0 … n_par-1` for parentheses, `0 … n_bra-1` for
 *   brackets).
 * - Unlabeled (epsilon) edges are stored in `normal` (may be `NULL` if absent).
 * - Extra ordinary (non-bracket) terminals—such as those indexed by
 *   `IdrAliasTerm` or custom file-defined terminals—are stored in `plain`
 *   (indexed `0 … n_plain-1`).
 */
typedef struct {
	GrB_Index n;		   ///< Number of vertices in the graph
	int64_t n_par;		   ///< Number of parenthesis types ( and )
	GrB_Matrix *open_par;  ///< open_par[i]  - edges labeled `(i`
	GrB_Matrix *close_par; ///< close_par[i] - edges labeled `)i`
	int64_t n_bra;		   ///< Number of bracket types [ and ]
	GrB_Matrix *open_bra;  ///< open_bra[i]  - edges labeled `[i`
	GrB_Matrix *close_bra; ///< close_bra[i] - edges labeled `]i`
	GrB_Matrix normal;	   ///< Unlabeled (epsilon) edges
	int64_t n_plain;	   ///< Number of extra ordinary (non-bracket) terminal types
	GrB_Matrix *plain;	   ///< plain[i]     - edges labeled with i-th plain terminal
} IdrGraph;

/**
 * @brief Grammar types used to control the over-approximation algorithm.
 *
 * Each value selects a different Dyck-CFL grammar, which determines the
 * trade-off between precision and computational cost.
 */
typedef enum {
	IDR_UNKNOWN = -1,  ///< Uninitialized / error sentinel
	IDR_DEFAULT = 0,   ///< Default mutual refinement grammar
	IDR_PARITY,		   ///< PAR: Parity grammar with k=1 - Parity condition
	IDR_PARITY2,	   ///< PAR2: Parity grammar with k=2 - Extended parity condition
	IDR_SE,			   ///< PAR2E: Structured equality grammar - Valid endpoints
	IDR_PROJECT,	   ///< PARUnl: Projection grammar - Projection to an unlabeled
					   ///< Dyck grammar
	IDR_EXCLUDE,	   ///< PARErase: Exclusion grammar - Erasing labels
	IDR_ALL,		   ///< COM: Comprehensive grammar
	IDR_ESCD4,		   ///< COM with the escd4 tree automaton on each side
	IDR_ALIAS,		   ///< Alias grammar (partially balanced alpha + symmetric beta)
	IDR_ALIAS_PARITY,  ///< Alias grammar with bracket parity tracking (k = 1)
	IDR_ALIAS_PARITY2, ///< Alias grammar with bracket parity tracking (k = 2)
	IDR_ALIAS_SE,	   ///< Alias grammar with bracket valid endpoints
	IDR_ALIAS_EXCLUDE, ///< Alias grammar with bracket label exclusion
	IDR_ALIAS_PROJECT, ///< Alias grammar with unlabeled Dyck projection
	IDR_ALIAS_ALL	   ///< Comprehensive alias grammar
} IdrGrammarType;

/**
 * @brief Custom grammar specification in EWCNF format.
 *
 * ### Symbol Numbering in `rules`
 * Every symbol referenced in `LAGraph_rule_EWCNF` is an integer in
 * `[0, nonterms_count + terms_count - 1]`:
 * - **Nonterminals**: `[0 .. nonterms_count - 1]`, where `0` is the start
 *   nonterminal.
 * - **Terminals**: `nonterms_count + term_offset`, where `term_offset` is in
 *   `[0 .. terms_count - 1]`.
 *
 * ### Terminal Offset Layout (`term_offset`)
 * Terminal offsets follow the linear matrix layout of the target `IdrGraph`:
 * - `[0 .. n_par - 1]`                           -> `open_par[0 .. n_par - 1]`
 * - `[n_par .. 2*n_par - 1]`                     -> `close_par[0 .. n_par - 1]`
 * - `[2*n_par .. 2*n_par + n_bra - 1]`           -> `open_bra[0 .. n_bra - 1]`
 * - `[2*n_par + n_bra .. 2*(n_par + n_bra) - 1]` -> `close_bra[0 .. n_bra - 1]`
 * - `[base]` (only if `graph->normal != NULL`)   -> `normal`, where
 *                                                   `base = 2*(n_par + n_bra)`
 * - `[plain_base .. plain_base + n_plain - 1]`   -> `plain[0 .. n_plain - 1]`,
 *   where `plain_base = base + (graph->normal != NULL ? 1 : 0)`
 */
typedef struct {
	int64_t nonterms_count;			 ///< Number of nonterminals (0 is start symbol)
	int64_t terms_count;			 ///< Total number of terminal symbols
	int64_t rules_count;			 ///< Number of production rules
	const LAGraph_rule_EWCNF *rules; ///< Production rules in EWCNF format
} IdrGrammar;

/**
 * @brief Releases all GraphBLAS matrices contained in an `IdrGraph`.
 *
 * Calls `GrB_Matrix_free` on every matrix stored in `g` (`normal`, all elements of
 * `open_par`, `close_par`, `open_bra`, `close_bra`, and `plain`), frees the
 * matrix pointer arrays, and zero-initializes `g`.
 *
 * @param[in] g  Graph whose matrices are to be freed.
 */
void idr_graph_free(IdrGraph *g);

/**
 * @brief Computes an under-approximation f reachable paths in a graph using Dyck
 * language analysis.
 *
 * This function analyzes the input graph to identify paths that are guaranteed to be
 * present (a conservative under-approximation).
 *
 * @param[out] result     On success, a newly allocated `GrB_Matrix` (n × n,
 *                        `GrB_BOOL`) holding the under-approximation.
 * @param[in]  graph      Input graph to analyze.  Must not be NULL.
 * @param[in]  valueflow  If `true`, apply value-flow specific constraints.
 *
 * @return `GrB_SUCCESS` on success, or a GraphBLAS error code otherwise.
 */
GrB_Info idr_get_under_approx(GrB_Matrix *result, const IdrGraph *graph,
							  bool valueflow);

/**
 * @brief Computes a refined over-approximation of reachable paths using mutual
 * refinement (MR) algorithm.
 *
 * This function implements the mutual refinement algorithm to compute a precise
 * over-approximation of reachable paths. It combines graph condensation with
 * iterative grammar-based analysis to refine path approximations.
 *
 * @param[out] result        On success, a newly allocated `GrB_Matrix` (n × n,
 *                           `GrB_BOOL`).
 * @param[in]  graph         Input graph to analyze.  Must not be NULL.
 * @param[in]  grammar_type  Grammar used for refinement (see `IdrGrammarType`).
 * @param[in]  under_approx  Optional under-approximation matrix produced by
 *                           `idr_get_under_approx`.  Pass `NULL` to skip
 *                           condensation.
 * @param[in]  valueflow     If `true`, apply value-flow specific optimizations
 *                           and constraints.
 * @param[in]  filter_empty  If `true`, remove parenthesis / square bracket types
 *                           where one of the matrices (opening/closing matrix) is
 *                           empty (nvals == 0 for one of the matrices).
 *
 * @return `GrB_SUCCESS` on success, or a GraphBLAS error code otherwise.
 */
GrB_Info idr_get_over_approx(GrB_Matrix *result, const IdrGraph *graph,
							 IdrGrammarType grammar_type, GrB_Matrix under_approx,
							 bool valueflow, bool filter_empty);

/**
 * @brief Computes a refined over-approximation using a custom field-sensitive
 * grammar.
 *
 * Behaves like `idr_get_over_approx`, except that when `custom_grammar` is
 * non-`NULL`, the built-in field-sensitive refinement phase is replaced by
 * `custom_grammar` while the context-sensitive phase continues to use
 * `grammar_type`.
 * When `custom_grammar` is `NULL`, this function is identical to
 * `idr_get_over_approx`.
 *
 * @param[out] result          On success, a newly allocated `GrB_Matrix` (n × n,
 *                             `GrB_BOOL`).
 * @param[in]  graph           Input graph to analyze.  Must not be NULL.
 * @param[in]  grammar_type    Grammar variant used for the context-sensitive phases
 *                             (see `IdrGrammarType`).
 * @param[in]  custom_grammar  Optional EWCNF specification overriding the
 *                             field-sensitive grammar (see `IdrGrammar`).
 *                             Pass `NULL` to use the built-in field-sensitive
 *                             grammar associated with `grammar_type`.
 * @param[in]  under_approx    Optional under-approximation matrix produced by
 *                             `idr_get_under_approx`.  Pass `NULL` to skip
 *                             condensation.
 * @param[in]  valueflow       If `true`, apply value-flow specific optimizations
 *                             and constraints.
 * @param[in]  filter_empty    If `true`, remove parenthesis / square bracket
 *                             types where either the opening or closing matrix
 *                             is empty.  Must be `false` when `custom_grammar`
 *                             is non-`NULL` so terminal indices remain aligned
 *                             with `graph`.
 *
 * @return `GrB_SUCCESS` on success, or a GraphBLAS error code otherwise.
 */
GrB_Info idr_get_over_approx_custom(GrB_Matrix *result, const IdrGraph *graph,
									IdrGrammarType grammar_type,
									const IdrGrammar *custom_grammar,
									GrB_Matrix under_approx, bool valueflow,
									bool filter_empty);

/**
 * @brief `idr_get_over_approx`, and with `all_roots` each converged component is
 * refined per pair (`-all-roots`, see `allroots.h`).
 * With `hull_filter`, each side is filtered by the parity hull (`-hull`, see
 * `parity_hull.h`).
 */
GrB_Info idr_get_over_approx_refined(GrB_Matrix *result, const IdrGraph *graph,
									 IdrGrammarType grammar_type,
									 GrB_Matrix under_approx, bool valueflow,
									 bool filter_empty, bool all_roots,
									 bool hull_filter);

/**
 * @brief Filters vertices from the graph that cannot participate in value-flow
 * analysis paths.
 *
 * This function implements a value-flow specific optimization that removes vertices
 * which cannot be part of any valid store-to-load path. In value-flow analysis:
 * - **Store operations** are represented by opening brackets `[i`
 * - **Load operations** are represented by closing brackets `]i`
 *
 * A vertex is retained only if there exists:
 * 1. A reachable path from some store operation to the vertex
 * 2. A reachable path from the vertex to some load operation
 *
 * @param[out] out    Output graph with unreachable vertices removed.
 * @param[in]  graph  Input graph to filter.  Must not be NULL.
 *
 * @return `GrB_SUCCESS` on success, or a GraphBLAS error code otherwise.
 */
GrB_Info idr_remove_valueflow_unreachable(IdrGraph *out, const IdrGraph *graph);

/**
 * @brief Performs on-demand mutual refinement using two-phase grammar analysis.
 *
 * This approach is more efficient than full mutual refinement when only incremental
 * updates are needed.
 *
 * @param[out] result        On success, a newly allocated `GrB_Matrix`
 *                           (n × n, `GrB_BOOL`) with the refined result.
 * @param[in]  graph         Input graph to analyze.  Must not be NULL.
 * @param[in]  under_approx  Current under-approximation (e.g., from
 *                           `idr_get_under_approx`).  Must not be NULL.
 * @param[in]  over_approx   Current over-approximation (e.g., from
 *                           `idr_get_over_approx`).  Must not be NULL.
 * @param[in]  parity_d      If `true`, execute only the first refinement phase
 *                           (PARD).  If `false`, execute both phases (COMD).
 * @param[in]  valueflow     If `true`, apply value-flow specific optimizations
 *                           and constraints.
 * @param[in]  filter_empty  If `true`, remove parenthesis / square bracket types
 *                           where one of the matrices (opening/closing matrix) is
 *                           empty (nvals == 0 for one of the matrix matrices).
 *
 * @return `GrB_SUCCESS` on success, or a GraphBLAS error code otherwise.
 */
GrB_Info idr_get_on_demand(GrB_Matrix *result, const IdrGraph *graph,
						   GrB_Matrix under_approx, GrB_Matrix over_approx,
						   bool parity_d, bool valueflow, bool filter_empty);

/**
 * @brief Opaque execution context for repeated on-demand pair queries.
 */
typedef struct IdrOnDemandContext IdrOnDemandContext;

/**
 * @brief Initializes a persistent on-demand context for a given graph and analysis
 * configuration.
 *
 * @param[out] ctx           Context structure to initialize.
 * @param[in]  graph         Input graph.
 * @param[in]  valueflow     If `true`, apply value-flow specific constraints.
 * @param[in]  filter_empty  If `true`, filter empty parenthesis/bracket pairs during
 *                           graph construction.
 *
 * @return `GrB_SUCCESS` on success, or a GraphBLAS/LAGraph error code on failure.
 */
GrB_Info idr_on_demand_context_init(IdrOnDemandContext **ctx, const IdrGraph *graph,
									bool valueflow, bool filter_empty);

/**
 * @brief Frees all resources associated with an `IdrOnDemandContext`.
 *
 * @param[in,out] ctx  Context structure to destroy.
 */
void idr_on_demand_context_free(IdrOnDemandContext **ctx);

/**
 * @brief Computes on-demand CFL-reachability for a specific set of target vertex
 * pairs using a persistent context to reuse cached refinement results.
 *
 * Unlike `idr_get_on_demand`, which derives candidate pairs from the difference
 * between an over- and under-approximation, this function directly verifies only the
 * vertex pairs specified in `target_pairs`.
 *
 * @param[out]    result        On success, a newly allocated `GrB_Matrix` (n × n,
 *                              `GrB_BOOL`) containing the confirmed reachable pairs
 *                              from `target_pairs`.
 * @param[in,out] ctx           Initialized `IdrOnDemandContext` holding caches and
 *                              graph components.
 * @param[in]     target_pairs  Boolean matrix (`n × n`, `GrB_BOOL`) specifying the
 *                              vertex pairs `(src, tgt)` of interest.
 * @param[in]     parity_d      If `true`, execute only the first refinement phase
 *                              (PARD). If `false`, execute both phases (COMD).
 *
 * @return `GrB_SUCCESS` on success, or a GraphBLAS/LAGraph error code on failure.
 */
GrB_Info idr_get_on_demand_pairs_cached(GrB_Matrix *result, IdrOnDemandContext *ctx,
										GrB_Matrix target_pairs, bool parity_d);

/**
 * @brief Computes on-demand CFL-reachability for a specific set of target vertex
 * pairs.
 *
 * Unlike `idr_get_on_demand`, which derives candidate pairs from the difference
 * between an over- and under-approximation, this function directly verifies only the
 * vertex pairs specified in `target_pairs`.
 *
 * This is a stateless wrapper that creates a temporary `IdrOnDemandContext` for a
 * single call and frees it upon completion. When issuing multiple queries on the
 * same graph, prefer `idr_get_on_demand_pairs_cached` to reuse component
 * decomposition and refinement caches across calls.
 *
 * @param[out] result        On success, a newly allocated `GrB_Matrix` (n × n,
 *                           `GrB_BOOL`) containing the confirmed reachable pairs
 *                           from `target_pairs`.
 * @param[in]  graph         Original input graph.
 * @param[in]  target_pairs  Boolean matrix (`n × n`, `GrB_BOOL`) specifying the
 *                           vertex pairs `(src, tgt)` of interest.
 * @param[in]  parity_d      If `true`, execute only the first refinement phase
 *                           (PARD). If `false`, execute both phases (COMD).
 * @param[in]  valueflow     If `true`, apply value-flow specific constraints.
 * @param[in]  filter_empty  If `true`, filter empty parenthesis/bracket pairs during
 *                           graph construction.
 *
 * @return `GrB_SUCCESS` on success, or a GraphBLAS/LAGraph error code on failure.
 */
GrB_Info idr_get_on_demand_pairs(GrB_Matrix *result, const IdrGraph *graph,
								 GrB_Matrix target_pairs, bool parity_d,
								 bool valueflow, bool filter_empty);

#if defined(__cplusplus)
}
#endif
