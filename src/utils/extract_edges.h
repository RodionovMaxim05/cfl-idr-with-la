#pragma once

#include "grammar/grammar_analysis_utils.h"

/**
 * @brief Specifies a source-target vertex pair for on-demand CFL-reachability
 * analysis.
 *
 * Used to constrain path extraction to a single query pair `(src, tgt)` instead of
 * computing all-pairs results. This enables efficient incremental analysis when
 * only specific reachability questions need to be answered.
 */
/**
 * @brief Lightweight zero-copy HyperCSR view of a nonterminal path matrix.
 *
 * Wraps unpacked GraphBLAS HyperCSR array pointers for hyper-sparse element lookup
 * with optional bucket indexing, and tracks visited matrix entries using a bitset to
 * prevent redundant traversals during DFS.
 */
typedef struct {
	GrB_Matrix mat;	   // Handle to the underlying GraphBLAS matrix
	GrB_Index *Ap;	   // HyperCSR column start pointers array
	GrB_Index *Ah;	   // HyperCSR active row indices array
	GrB_Index *Aj;	   // HyperCSR column indices array
	AllPathsElem *Ax;  // Array of path reconstruction elements
	GrB_Index Ap_size; // Allocated size of column pointers array
	GrB_Index Ah_size; // Allocated size of active row indices array
	GrB_Index Aj_size; // Allocated size of column indices array
	GrB_Index Ax_size; // Allocated size of element values array
	GrB_Index nvec;	   // Number of non-empty rows in the hyper-sparse matrix
	GrB_Index nnz;	   // Total number of non-zero entries in the matrix
	bool iso;		   // True if all non-zero entries share a single iso-value
	bool open;		   // True if the view currently holds unpacked pointers
	uint64_t *visited; // Bitset tracking visited non-zero entries (1 bit per entry)
	uint32_t
		*bstart;	// Array of bucket start indices in Ah for accelerated row lookup
	uint32_t shift; // Bitwise shift amount for bucket index calculation
	GrB_Index nbuckets; // Total number of allocated lookup buckets
} PathsView;

/**
 * @brief Binary rule A -> B C without the left-hand side symbol A (stored grouped by
 * A).
 */
typedef struct {
	int32_t B; // First symbol on the right-hand side
	int32_t C; // Second symbol on the right-hand side
} BinRule;

/**
 * @brief CSR-like index of binary rules grouped by the left-hand nonterminal A.
 *
 * Rules of nonterminal A are located at `rules[offset[A] .. offset[A + 1])`.
 */
typedef struct {
	BinRule *rules; // Binary rules sorted by left-hand nonterminal
	size_t *offset; // nonterms_count + 1 offsets into `rules`
} BinaryIndex;

/**
 * @brief Represents a terminal production rule (A -> a).
 */
typedef struct {
	int32_t term; // Target terminal index (prod_A of the rule)
} TermRule;

/**
 * @brief Lookup entry containing all terminal production rules for a specific
 * nonterminal.
 */
typedef struct {
	TermRule *term_rules; // Array of terminal production rules
	int32_t term_count;	  // Number of terminal rules for this nonterminal
} NontermRules;

NontermRules *build_grammar_index(const MRGrammar_t *g);
void free_grammar_index(NontermRules *idx, int64_t nonterms_count);

GrB_Info paths_view_open(PathsView *v, GrB_Matrix mat, GrB_Index n);
GrB_Info paths_view_close(PathsView *v);
bool paths_view_find_row_range(const PathsView *v, GrB_Index row_idx,
							   GrB_Index *out_l, GrB_Index *out_h);
bool paths_view_find_elem(const PathsView *v, GrB_Index row_idx, GrB_Index col_idx,
						  GrB_Index *out_idx);
GrB_Info build_binary_index(BinaryIndex *bi, const MRGrammar_t *g,
							GrB_Matrix *paths);
void free_binary_index(BinaryIndex *bi);

typedef struct {
	GrB_Index src; // Source vertex index
	GrB_Index tgt; // Target vertex index
} TargetPath;

/**
 * @brief Extracts terminal-labeled edges from CFL-reachability output matrices.
 *
 * This function performs grammar-guided backtracking to recover the concrete edge
 * labels that witness CFL-reachable paths. Given:
 * - `paths[A]`: Matrices indicating which vertex pairs are reachable via nonterminal
 * `A`
 * - `adj_matrices`: Input graph adjacency matrices where terminal `t` is located at
 * index `grammar.nonterms_count + t`
 * - `grammar`: CFG rules in WCNF format defining the Dyck-language constraints
 *
 * The algorithm:
 * 1. Maps interleaved grammar terminal indices to straight output indices based on
 *   layout parity.
 * 2. Builds fast lookup indices:
 *    - Terminal grammar rules index (`A → a`).
 *    - Grouped binary rules index (`BinaryIndex` for `A → B C`).
 *    - Dense row presence bitset matrix for O(1) checks of nonterminal `B` in row
 *      `i`.
 * 3. Initializes an explicit DFS work stack with:
 *    - A single `(src, tgt, NT_START)` tuple for on-demand analysis, or
 *    - All non-reflexive pairs from `paths[NT_START]` for all-pairs extraction.
 * 4. Performs DFS over the derivation forest:
 *    - For terminal rules `A → t`: checks if edge `(i, j)` exists in
 *      `adj_matrices[nonterms_count + t]` and sets `out[straight_idx](i, j) = true`.
 *    - For binary rules `A → B C`:checks subpaths `(i, mid)` via `B` and `(mid, j)`
 *      via `C`, then pushes unvisited subproblems onto the stack.
 *
 * @param[out] out           Array of `grammar.terms_count` output matrices
 *                           (`GrB_BOOL`, n × n). Each `out[t]` receives edges
 *                           labeled with terminal `t`. Must be pre-allocated by
 *                           caller or set to `NULL` pointers.
 * @param[in]  paths         Array of `grammar.nonterms_count` CFL-reachability
 *                           result matrices from `LAGraph_CFL_AllPaths`.
 * @param[in]  adj_matrices  Input adjacency matrices for each terminal symbol.
 * @param[in]  grammar       Grammar specification.
 * @param[in]  n             Number of vertices (matrix dimension).
 * @param[in]  n_par         Number of parenthesis types.
 * @param[in]  n_bra         Number of bracket types.
 * @param[in]  config        Grammar configuration specifying layout strategy and
 *                           exclusions.
 * @param[in]  target_path   Optional query pair for on-demand analysis. Pass `NULL`
 *                           for all-pairs extraction.
 *
 * @return `GrB_SUCCESS` on success, or a GraphBLAS error code on failure.
 */
GrB_Info extract_edges_from_outputs(GrB_Matrix *out, GrB_Matrix *paths,
									GrB_Matrix *adj_matrices, MRGrammar_t grammar,
									GrB_Index n, int64_t n_par, int64_t n_bra,
									const MRGrammarConfig *config,
									const TargetPath *target_path);
