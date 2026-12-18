// bpath_bio.h -- Public C99 API for bpath-bio: Network Medicine, Drug
// Repurposing, In-Silico Perturbation / Synthetic Lethality, Exact Parallel
// Brandes Betweenness, 8 B/arc Compact Voronoi Modules, Bi-ALT Landmarks /
// Network Separation, Interface-Constrained Turn Pathways, and Periodic FIFO
// Circadian / Temporal Signaling powered by bpath (include/bpath.h).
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

// Returns the runtime auto-detected SIMD kernel tier used by bpath
// ("avx512", "avx2", "simd128", "swar_pipe", "swar", or "scalar").
const char *bpath_bio_detected_kernel_str(void);

// Biological interactome wrapping bpath's CSRGraph plus:
//   * 8 B/arc float32 SWAR compact graph for low-RAM / high-speed
//     Monte Carlo proximity and interactome Voronoi partitioning;
//   * reverse-edge index (for O(deg(u)) in-place dynamic knockouts);
//   * reverse CSR (when directed, for single-call Guney proximity);
//   * degree-stratified node bins (Guney et al., Nat. Commun. 2016) for
//     unbiased degree-preserving Monte Carlo permutation Z-scores;
//   * optional symbol table mapping node_t -> HGNC gene symbol with O(1) lookup.
typedef struct {
  CSRGraph csr;
  CSRGraph rev_csr; // populated when is_undirected == 0 (otherwise zeroed)
  bpath_compact_graph compact_csr;     // 8 B/arc float32 SWAR graph
  bpath_compact_graph compact_rev_csr; // populated when is_undirected == 0
  node_t *rev_offset;                  // length n + 1
  node_t *rev_edge_idx; // length m: indices into csr.edges[] whose .v == u
  uint32_t *degree;     // out-degree of each node (length n)
  uint32_t num_bins;    // number of degree bins
  uint32_t *bin_of;     // length n: bin index for each node
  node_t *bin_offset;   // length num_bins + 1
  node_t *bin_nodes;    // length n: nodes grouped by degree bin
  char **names;         // optional length n array of heap strings (may be NULL)
  node_t *name_ht;      // open-addressing hash table for O(1) symbol lookup
  size_t name_ht_mask;  // hash table capacity - 1 (0 if names == NULL)
  uint8_t is_undirected;   // 1 if built with undirected != 0, else 0
  uint8_t has_zero_weight; // 1 if any arc has weight == 0.0 (p == 1.0)
  uint8_t has_compact;     // 1 if compact_csr is populated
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

// Exact memory footprints (bytes) of the 64-bit CSR vs. 8 B/arc compact CSR.
size_t bpath_bio_graph_csr_bytes(const bpath_bio_graph *g);
size_t bpath_bio_graph_compact_bytes(const bpath_bio_graph *g);

void bpath_bio_graph_free(bpath_bio_graph *g);

// ---------------------------------------------------------------------------
// 1. Affinity-Weighted Drug-Disease Network Proximity & Permutation Z-Score
// ---------------------------------------------------------------------------

typedef enum {
  // Exact Guney et al. (Nat. Commun. 2016) closest distance:
  //   d_c(D, T) = (1 / |T|) * sum_{t in T} (d0(t) + min_{s in D} d(t, s))
  // Computed in a single multi-source bpath_solve_ws (or bpath_solve_compact)
  // call seeded from D (on g->csr when undirected, or g->rev_csr when directed).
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
  int use_compact_f32; // 1 = use 8 B/arc float32 Radix16F32 compact solver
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
  o.use_compact_f32 = 0;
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

bpath_bio_status bpath_bio_screen_knockouts(
    const bpath_bio_graph *g, const node_t *sources, node_t len_sources,
    const node_t *effectors, node_t len_effectors, const node_t *candidates,
    node_t len_cand, double min_confidence, double unreached_penalty,
    uint32_t num_threads, bpath_bio_ko_score *out_scores);

// Reconstruct exact maximum-likelihood signaling path from sources S to dst
// with optional knocked-out vertices ko[0..len_ko). When len_ko == 0 and
// len_sources == 1, dispatches directly to bpath's sublinear
// bpath_shortest_path_ws with zero Edge[] copy.
bpath_bio_status bpath_bio_reconstruct_path(
    const bpath_bio_graph *g, const node_t *sources, node_t len_sources,
    node_t dst, const node_t *ko, node_t len_ko, double min_confidence,
    node_t *path_out, node_t path_cap, node_t *path_len_out,
    weight_t *dist_out);

bpath_bio_status bpath_bio_synthetic_lethality(
    const bpath_bio_graph *g, const node_t *sources, node_t len_sources,
    const node_t *effectors, node_t len_effectors, const node_t *candidates,
    node_t len_cand, double min_confidence, double unreached_penalty,
    uint32_t num_threads, bpath_bio_ko_score *single_out,
    bpath_bio_sl_pair *pairs_out, size_t *num_pairs_out);

// ---------------------------------------------------------------------------
// 3. Exact Parallel Brandes Betweenness Centrality (powered by bpath sparse)
// ---------------------------------------------------------------------------

bpath_bio_status bpath_bio_betweenness(const bpath_bio_graph *g,
                                       const node_t *sources, node_t len_src,
                                       double min_confidence, int undirected,
                                       uint32_t num_threads,
                                       double *centrality_out);

// ---------------------------------------------------------------------------
// 4. Polypharmacology / Receptor Voronoi Interactome Partitioning
// ---------------------------------------------------------------------------

typedef struct {
  node_t protein;      // settled vertex v
  node_t closest_seed; // winning seed root in seeds[]
  node_t parent;       // predecessor along shortest pathway (NODE_MAX for seeds)
  double dist;         // additive -ln(p) distance from closest_seed
  double pathway_prob; // exp(-dist) in (0, 1]
} bpath_bio_voronoi_cell;

// Partitions all proteins reachable within joint confidence >= min_confidence
// (0.0 = unbounded) into disjoint influence territories of seeds[0..len_seeds)
// in monotone distance order via bpath's 8 B/arc compact Voronoi solver.
// If out_cells == NULL && cell_cap == 0, counts settled proteins in *out_len.
// If out_cells != NULL && cell_cap < settled, fills cell_cap entries, sets
// *out_len = settled, and returns BPATH_BIO_ERR_TRUNCATED.
bpath_bio_status bpath_bio_voronoi(const bpath_bio_graph *g,
                                   const node_t *seeds, node_t len_seeds,
                                   double min_confidence,
                                   bpath_bio_voronoi_cell *out_cells,
                                   node_t cell_cap, node_t *out_len);

// ---------------------------------------------------------------------------
// 5. Peripheral Landmarks (Bi-ALT) & Menche/Cheng Module Separation s_AB
// ---------------------------------------------------------------------------

typedef struct {
  bpath_bi_graph bi;
  bpath_landmarks lm;
  node_t n;
  node_t k;
} bpath_bio_landmarks;

// Precomputes k farthest-point peripheral landmarks over the interactome (e.g.
// k = 16) with finite disconnected-component caps for NaN/INF-free Bi-ALT.
bpath_bio_status bpath_bio_landmarks_build(const bpath_bio_graph *g, node_t k,
                                           bpath_bio_landmarks *out);
void bpath_bio_landmarks_free(bpath_bio_landmarks *lm);

// Goal-directed point-to-point maximum-likelihood pathway (start -> goal),
// accelerated by symmetric Goldberg-Harrelson Bi-ALT when `lm != NULL`.
bpath_bio_status bpath_bio_shortest_pathway(
    const bpath_bio_graph *g, const bpath_bio_landmarks *lm, node_t start,
    node_t goal, double min_confidence, node_t *path_out, node_t path_cap,
    node_t *path_len_out, weight_t *dist_out);

typedef struct {
  double d_aa; // leave-one-out mean closest intra-module distance in A
  double d_bb; // leave-one-out mean closest intra-module distance in B
  double d_ab; // Menche symmetric mean closest cross-module distance <d_AB>
  double s_ab; // network separation: d_ab - 0.5 * (d_aa + d_bb)
  double elapsed_ms;
} bpath_bio_separation_result;

// Computes Menche et al. (Science 2015) / Cheng et al. (Nat. Commun. 2019)
// network separation s_AB between modules A and B (where s_AB < 0 indicates
// topologically overlapping modules and s_AB >= 0 indicates separated modules),
// using sublinear early-stopped leave-one-out queries for <d_AA> and <d_BB>.
bpath_bio_status bpath_bio_separation(const bpath_bio_graph *g,
                                      const node_t *mod_a, node_t len_a,
                                      const node_t *mod_b, node_t len_b,
                                      double min_confidence,
                                      double unreached_penalty,
                                      bpath_bio_separation_result *res_out);

// ---------------------------------------------------------------------------
// 6. Interface-Constrained Pathways (Arc-State Turn Restrictions, Zero Blowup)
// ---------------------------------------------------------------------------

typedef struct {
  node_t u;
  node_t v;
  node_t w;
  double penalty; // WEIGHT_MAX / INFINITY = forbidden u -> v -> w transition
                  // (e.g. mutually exclusive binding domain on hub v);
                  // finite >= 0.0 = energetic switching cost (-ln(factor))
} bpath_bio_triplet_rule;

// Finds the exact maximum-likelihood pathway from `start` to `goal` subject to
// 2-hop protein triplet constraints `rules[0..num_rules)` and optional immediate
// backtracking prohibition (`forbid_backtrack != 0` forbids u -> v -> u) using
// bpath's arc-state turn solver (zero O(sum deg^2) line-graph blowup).
bpath_bio_status bpath_bio_reconstruct_path_constrained(
    const bpath_bio_graph *g, node_t start, node_t goal,
    const bpath_bio_triplet_rule *rules, size_t num_rules, int forbid_backtrack,
    double min_confidence, node_t *path_out, node_t path_cap,
    node_t *path_len_out, weight_t *dist_out);

// ---------------------------------------------------------------------------
// 7. Periodic FIFO Circadian / Temporal Signaling Pathways
// ---------------------------------------------------------------------------

typedef struct {
  node_t protein;                 // target protein v whose incoming edge cost is modulated
  const bpath_profile_point *pts; // sorted (t, extra_cost >= 0) control points
  size_t num_pts;                 // >= 2
  double period;                  // > 0.0 for periodic (e.g. 24.0 h circadian); 0.0 aperiodic
} bpath_bio_temporal_gene;

// Computes exact FIFO time-dependent signaling pathway from `start` to `goal`
// departing at `depart_time >= 0.0`, where traversing arc (u -> v) at time t
// costs `-ln(p(u, v)) + delta_v(t)` and each gene profile `delta_v` is
// validated for non-negativity and the FIFO non-overtaking property
// (`slope >= -1.0` across interior and wrap-around segments).
// Writes total pathway cost (`arrival_time - depart_time`) to `*cost_out`.
bpath_bio_status bpath_bio_temporal_pathway(
    const bpath_bio_graph *g, node_t start, node_t goal, double depart_time,
    const bpath_bio_temporal_gene *genes, size_t num_genes, node_t *path_out,
    node_t path_cap, node_t *path_len_out, weight_t *cost_out);

#ifdef __cplusplus
}
#endif

#endif // BPATH_BIO_H
