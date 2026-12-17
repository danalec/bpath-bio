// bpath_bio.h -- Public C99 API for bpath-bio: Network Medicine, Drug
// Repurposing, In-Silico Perturbation / Synthetic Lethality, and Exact
// Parallel Brandes Betweenness powered by bpath (include/bpath.h).
//
// Edge weights follow the maximum-likelihood signaling transform:
//   p(e) in (0, 1]  -->  w(e) = -ln(p(e)) >= 0
// so minimizing additive path weight equals maximizing joint pathway
// confidence prod_{e in P} p(e), and a bpath distance budget B = -ln(tau)
// prunes all pathways with joint confidence < tau in O(|E_B| + |V_B|) time.

#ifndef BPATH_BIO_H
#define BPATH_BIO_H

#include "bpath.h"

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
  BPATH_BIO_OK = 0,
  BPATH_BIO_ERR_NULL_ARG,
  BPATH_BIO_ERR_EMPTY,
  BPATH_BIO_ERR_BAD_PROB,
  BPATH_BIO_ERR_BAD_NODE,
  BPATH_BIO_ERR_ALLOC,
  BPATH_BIO_ERR_ENGINE,
  BPATH_BIO_ERR_IO,
  BPATH_BIO_ERR_TRUNCATED,
  BPATH_BIO_ERR_THREAD,
  BPATH_BIO_ERR_DUPLICATE,
  BPATH_BIO_ERR_OVERFLOW,
  BPATH_BIO_ERR_BAD_OPT
} bpath_bio_status;

const char *bpath_bio_status_str(bpath_bio_status st);

// Biological interactome wrapping bpath's CSRGraph plus:
//   * reverse-edge index (for O(deg(u)) in-place dynamic knockouts);
//   * reverse CSR (when directed, for single-call Guney proximity);
//   * degree-stratified node bins (Guney et al., Nat. Commun. 2016) for
//     unbiased degree-preserving Monte Carlo permutation Z-scores;
//   * optional symbol table mapping node_t -> HGNC gene symbol with O(1) lookup.
typedef struct {
  CSRGraph csr;
  CSRGraph rev_csr;      // populated when is_undirected == 0 (otherwise zeroed)
  node_t *rev_offset;    // length n + 1
  node_t *rev_edge_idx;  // length m: indices into csr.edges[] whose .v == u
  uint32_t *degree;      // out-degree of each node (length n)
  uint32_t num_bins;     // number of degree bins
  uint32_t *bin_of;      // length n: bin index for each node
  node_t *bin_offset;    // length num_bins + 1
  node_t *bin_nodes;     // length n: nodes grouped by degree bin
  char **names;          // optional length n array of heap strings (may be NULL)
  node_t *name_ht;       // open-addressing hash table for O(1) symbol lookup
  size_t name_ht_mask;   // hash table capacity - 1 (0 if names == NULL)
  uint8_t is_undirected; // 1 if built with undirected != 0, else 0
  uint8_t has_zero_weight; // 1 if any arc has weight == 0.0 (p == 1.0)
} bpath_bio_graph;

// Build an interactome from edge list (u[i], v[i], prob[i] in (0, 1]).
// If undirected != 0, adds both u->v and v->u (deduplicating parallel arcs by
// keeping the highest interaction probability, i.e., lowest -ln(p)).
bpath_bio_status bpath_bio_graph_build(node_t n, const node_t *u,
                                       const node_t *v, const double *prob,
                                       size_t num_edges, int undirected,
                                       bpath_bio_graph *out);

// Load binary interactome (BPBIO001 little-endian format) from memory buffer.
bpath_bio_status bpath_bio_graph_load_mem(const uint8_t *data, size_t size,
                                          bpath_bio_graph *out);

// Load binary interactome produced by tools/fetch_string.py from disk.
bpath_bio_status bpath_bio_graph_load_bin(const char *path,
                                          bpath_bio_graph *out);

// Lookup node ID by exact symbol name (O(1) hash lookup; NODE_MAX if absent).
node_t bpath_bio_find_node(const bpath_bio_graph *g, const char *symbol);

void bpath_bio_graph_free(bpath_bio_graph *g);

// ---------------------------------------------------------------------------
// 1. Affinity-Weighted Drug-Disease Network Proximity & Permutation Z-Score
// ---------------------------------------------------------------------------

typedef enum {
  // Exact Guney et al. (Nat. Commun. 2016) closest distance:
  //   d_c(D, T) = (1 / |T|) * sum_{t in T} (d0(t) + min_{s in D} d(t, s))
  // Computed in a single multi-source bpath_solve_ws call seeded from D
  // (on g->csr when undirected, or g->rev_csr when directed).
  BPATH_BIO_DC_GUNEY = 0,

  // Disease-centric variant:
  //   d_c'(T, D) = (1 / |D|) * sum_{s in D} min_{t in T} (d0(t) + d(t, s))
  // Computed in a single multi-source bpath_solve_ws call seeded from T
  // with optional signed seed potentials d0(t).
  BPATH_BIO_DC_DISEASE_CENTRIC = 1
} bpath_bio_proximity_mode;

typedef struct {
  uint32_t num_perms;       // Monte Carlo trials (e.g. 1000; 0 skips null)
  uint32_t num_threads;     // 0 = auto (up to hardware concurrency)
  uint64_t seed;            // deterministic SplitMix64 master seed
  double min_confidence;    // 0.0 = unbounded; else (0, 1] -> B = -ln(tau)
  double unreached_penalty; // finite distance used for unreachable vertices
  uint32_t bpath_flags;     // optional bpath_flags override (0 = adaptive)
  bpath_bio_proximity_mode mode; // default: BPATH_BIO_DC_GUNEY
} bpath_bio_proximity_opts;

static inline bpath_bio_proximity_opts bpath_bio_proximity_opts_default(void) {
  bpath_bio_proximity_opts o;
  o.num_perms = 1000;
  o.num_threads = 0;
  o.seed = 0xB9A7B10ULL;
  o.min_confidence = 0.0;
  o.unreached_penalty = 20.0; // exp(-20) ~ 2e-9 pathway probability floor
  o.bpath_flags = 0u;
  o.mode = BPATH_BIO_DC_GUNEY;
  return o;
}

typedef struct {
  double d_c;             // observed mean closest distance
  double mean_null;       // degree-preserving null mean
  double std_null;        // degree-preserving null std deviation
  double z_score;         // (d_c - mean_null) / std_null (negative = closer)
  double empirical_p;     // (1 + #{null <= d_c}) / (1 + num_perms)
  node_t reached_count;   // reached targets (GUNEY) or disease genes (DISEASE_CENTRIC)
  node_t total_count;     // len_targets (GUNEY) or len_disease (DISEASE_CENTRIC)
  node_t reached_disease; // legacy alias (= reached_count)
  node_t total_disease;   // legacy alias (= total_count)
  double elapsed_ms;      // wall-clock time for observed + all permutations
} bpath_bio_proximity_result;

// Computes drug-disease closest proximity with optional signed binding-affinity
// potentials target_potentials (NULL -> all 0.0), plus parallel degree-matched
// permutation Z-score (bit-identical across any thread count).
//
// Input sets `targets` and `disease` must contain distinct valid node IDs
// (duplicates return BPATH_BIO_ERR_DUPLICATE).
//
// Optional output arrays:
//   * In BPATH_BIO_DC_GUNEY mode: length len_targets. closest_dist_out[i] is
//     d0(t_i) + min_{s in D} d(t_i, s) (or WEIGHT_MAX if unreached), and
//     closest_match_out[i] is the winning disease gene s* in D (or NODE_MAX).
//   * In BPATH_BIO_DC_DISEASE_CENTRIC mode: length len_disease.
//     closest_dist_out[i] is min_{t in T} (d0(t) + d(t, s_i)), and
//     closest_match_out[i] is the winning drug target t* in T (or NODE_MAX).
bpath_bio_status bpath_bio_proximity(
    const bpath_bio_graph *g, const node_t *targets,
    const weight_t *target_potentials, node_t len_targets,
    const node_t *disease, node_t len_disease,
    const bpath_bio_proximity_opts *opts, bpath_bio_proximity_result *res_out,
    weight_t *closest_dist_out, node_t *closest_match_out);

// ---------------------------------------------------------------------------
// 2. In-Silico Knockout Perturbation, Bypass Pathways & Synthetic Lethality
// ---------------------------------------------------------------------------

typedef struct {
  node_t knocked_out;     // vertex knocked out
  double base_dist;       // mean signaling distance S -> D before knockout
  double ko_dist;         // mean signaling distance S -> D after knockout
  double delta;           // ko_dist - base_dist (>= 0)
  node_t base_reached;    // D genes reached before knockout
  node_t ko_reached;      // D genes reached after knockout
  node_t lost_targets;    // base_reached - ko_reached
} bpath_bio_ko_score;

typedef struct {
  node_t u;
  node_t v;
  double delta_u;    // single knockout disruption of u
  double delta_v;    // single knockout disruption of v
  double delta_uv;   // joint knockout disruption of {u, v}
  double synergy;    // delta_uv - (delta_u + delta_v) (> 0 = synthetic lethal)
  node_t ko_reached; // D genes still reached under joint knockout {u, v}
} bpath_bio_sl_pair;

// Screen every candidate node in candidates[0..len_cand) for single-target
// signaling disruption from upstream sources S to downstream effectors D.
// sources, effectors, and candidates must each contain distinct valid node IDs.
bpath_bio_status bpath_bio_screen_knockouts(
    const bpath_bio_graph *g, const node_t *sources, node_t len_sources,
    const node_t *effectors, node_t len_effectors, const node_t *candidates,
    node_t len_cand, double min_confidence, double unreached_penalty,
    uint32_t num_threads, bpath_bio_ko_score *out_scores);

// Reconstruct exact maximum-likelihood signaling path from sources S to a
// specific effector dst with optional knocked-out vertices ko[0..len_ko).
// Writes vertex sequence [src, ..., dst] into path_out[0..min(len, path_cap))
// and sets *path_len_out = len (the full required path length).
// Returns BPATH_BIO_ERR_TRUNCATED if dst is reachable and len > path_cap (or
// path_out == NULL while len > 0).
bpath_bio_status bpath_bio_reconstruct_path(
    const bpath_bio_graph *g, const node_t *sources, node_t len_sources,
    node_t dst, const node_t *ko, node_t len_ko, double min_confidence,
    node_t *path_out, node_t path_cap, node_t *path_len_out,
    weight_t *dist_out);

// Screen all C(len_cand, 2) pairwise combinations for synthetic lethality /
// non-additive pathway collapse in parallel across num_threads pthreads.
// out_pairs must have capacity >= len_cand * (len_cand - 1) / 2; returns
// pairs sorted descending by synergy (tie-broken by delta_uv descending).
bpath_bio_status bpath_bio_synthetic_lethality(
    const bpath_bio_graph *g, const node_t *sources, node_t len_sources,
    const node_t *effectors, node_t len_effectors, const node_t *candidates,
    node_t len_cand, double min_confidence, double unreached_penalty,
    uint32_t num_threads, bpath_bio_ko_score *single_out,
    bpath_bio_sl_pair *pairs_out, size_t *num_pairs_out);

// ---------------------------------------------------------------------------
// 3. Exact Parallel Brandes Betweenness Centrality (powered by bpath sparse)
// ---------------------------------------------------------------------------

// Computes exact shortest-path betweenness centrality over sources[0..len_src)
// (if sources == NULL, runs over all vertices 0..g->csr.n-1) in parallel across
// num_threads pthreads using bpath_query_sparse_ws monotone extraction order.
// Results are bit-identical across any thread count (fixed-tile deterministic
// reduction).
//
// Requires strictly positive edge weights (p in (0, 1)); returns
// BPATH_BIO_ERR_BAD_PROB if g->has_zero_weight != 0.
// If min_confidence > 0, restricts to pathways with joint probability >= tau
// (budget B = -ln(min_confidence)). If undirected != 0, halves scores.
bpath_bio_status bpath_bio_betweenness(const bpath_bio_graph *g,
                                       const node_t *sources, node_t len_src,
                                       double min_confidence, int undirected,
                                       uint32_t num_threads,
                                       double *centrality_out);

#ifdef __cplusplus
}
#endif

#endif // BPATH_BIO_H
