// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-Commercial
// bpath_bio.h -- C99 interactome proximity, perturbation, centrality, Voronoi,
// separation, turn-constrained, and FIFO temporal signaling over bpath.
//
// Interaction probabilities p(e) in (0, 1] map to w(e) = -ln(p(e)) >= 0 so
// shortest paths maximize prod_{e in P} p(e), and budget B = -ln(tau) prunes
// pathways with joint confidence < tau.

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
const char *bpath_bio_detected_kernel_str(void);

typedef struct {
  CSRGraph csr;
  CSRGraph rev_csr; // populated only when !is_undirected (offset aliases rev_offset)
  bpath_compact_graph compact_csr;
  bpath_compact_graph compact_rev_csr;
  node_t *rev_offset;
  node_t *rev_edge_idx; // indices into csr.edges[] whose .v == u
  uint32_t *degree;
  uint32_t num_bins;
  uint32_t *bin_of;
  node_t *bin_offset;
  node_t *bin_nodes;
  char **names;
  node_t *name_ht;
  size_t name_ht_mask;
  uint8_t is_undirected;
  uint8_t has_zero_weight; // 1 if any arc has p == 1.0 (disallowed by Brandes)
  uint8_t has_compact;
} bpath_bio_graph;

// Parallel arcs are deduplicated by keeping highest p (smallest -ln(p));
// self-loops are dropped.
bpath_bio_status bpath_bio_graph_build(node_t n, const node_t *u,
                                       const node_t *v, const double *prob,
                                       size_t num_edges, int undirected,
                                       bpath_bio_graph *out);

bpath_bio_status bpath_bio_graph_load_mem(const uint8_t *data, size_t size,
                                          bpath_bio_graph *out);
bpath_bio_status bpath_bio_graph_load_bin(const char *path,
                                          bpath_bio_graph *out);

// Returns NODE_MAX when absent or when g has no symbol table.
node_t bpath_bio_find_node(const bpath_bio_graph *g, const char *symbol);

size_t bpath_bio_graph_csr_bytes(const bpath_bio_graph *g);
size_t bpath_bio_graph_compact_bytes(const bpath_bio_graph *g);
void bpath_bio_graph_free(bpath_bio_graph *g);

typedef enum {
  // Guney et al. (Nat. Commun. 2016): (1/|T|) * sum_{t in T} (d0(t) + min_{s in D} d(t, s))
  BPATH_BIO_DC_GUNEY = 0,
  // Disease-centric: (1/|D|) * sum_{s in D} min_{t in T} (d0(t) + d(t, s))
  BPATH_BIO_DC_DISEASE_CENTRIC = 1
} bpath_bio_proximity_mode;

typedef struct {
  uint32_t num_perms;    // 0 skips null permutations
  uint32_t num_threads;  // 0 = hardware concurrency
  uint64_t seed;
  double min_confidence; // 0.0 = unbounded; else (0, 1] -> B = -ln(tau)
  double unreached_penalty;
  uint32_t bpath_flags;
  bpath_bio_proximity_mode mode;
  int use_compact_f32;
} bpath_bio_proximity_opts;

static inline bpath_bio_proximity_opts bpath_bio_proximity_opts_default(void) {
  bpath_bio_proximity_opts o;
  o.num_perms = 1000;
  o.num_threads = 0;
  o.seed = 0xB9A7B10ULL;
  o.min_confidence = 0.0;
  o.unreached_penalty = 20.0;
  o.bpath_flags = 0u;
  o.mode = BPATH_BIO_DC_GUNEY;
  o.use_compact_f32 = 0;
  return o;
}

typedef struct {
  double d_c;
  double mean_null;
  double std_null;
  double z_score;
  double empirical_p;
  node_t reached_count;
  node_t total_count;
  node_t reached_disease; // alias of reached_count
  node_t total_disease;   // alias of total_count
  double elapsed_ms;
} bpath_bio_proximity_result;

bpath_bio_status bpath_bio_proximity(
    const bpath_bio_graph *g, const node_t *targets,
    const weight_t *target_potentials, node_t len_targets,
    const node_t *disease, node_t len_disease,
    const bpath_bio_proximity_opts *opts, bpath_bio_proximity_result *res_out,
    weight_t *closest_dist_out, node_t *closest_match_out);

typedef struct {
  node_t knocked_out;
  double base_dist;
  double ko_dist;
  double delta;
  node_t base_reached;
  node_t ko_reached;
  node_t lost_targets;
} bpath_bio_ko_score;

typedef struct {
  node_t u;
  node_t v;
  double delta_u;
  double delta_v;
  double delta_uv;
  double synergy; // delta_uv - (delta_u + delta_v)
  node_t ko_reached;
} bpath_bio_sl_pair;

bpath_bio_status bpath_bio_screen_knockouts(
    const bpath_bio_graph *g, const node_t *sources, node_t len_sources,
    const node_t *effectors, node_t len_effectors, const node_t *candidates,
    node_t len_cand, double min_confidence, double unreached_penalty,
    uint32_t num_threads, bpath_bio_ko_score *out_scores);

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

bpath_bio_status bpath_bio_betweenness(const bpath_bio_graph *g,
                                       const node_t *sources, node_t len_src,
                                       double min_confidence, int undirected,
                                       uint32_t num_threads,
                                       double *centrality_out);

typedef struct {
  node_t protein;
  node_t closest_seed;
  node_t parent; // NODE_MAX for seeds
  double dist;
  double pathway_prob;
} bpath_bio_voronoi_cell;

// Pass out_cells == NULL && cell_cap == 0 to query the settled count in *out_len.
// Returns BPATH_BIO_ERR_TRUNCATED (still writing *out_len) when cell_cap < settled.
bpath_bio_status bpath_bio_voronoi(const bpath_bio_graph *g,
                                   const node_t *seeds, node_t len_seeds,
                                   double min_confidence,
                                   bpath_bio_voronoi_cell *out_cells,
                                   node_t cell_cap, node_t *out_len);

typedef struct {
  bpath_bi_graph bi;
  bpath_landmarks lm;
  node_t n;
  node_t k;
} bpath_bio_landmarks;

bpath_bio_status bpath_bio_landmarks_build(const bpath_bio_graph *g, node_t k,
                                           bpath_bio_landmarks *out);
void bpath_bio_landmarks_free(bpath_bio_landmarks *lm);

bpath_bio_status bpath_bio_shortest_pathway(
    const bpath_bio_graph *g, const bpath_bio_landmarks *lm, node_t start,
    node_t goal, double min_confidence, node_t *path_out, node_t path_cap,
    node_t *path_len_out, weight_t *dist_out);

typedef struct {
  double d_aa;
  double d_bb;
  double d_ab;
  double s_ab; // d_ab - 0.5 * (d_aa + d_bb)
  double elapsed_ms;
} bpath_bio_separation_result;

bpath_bio_status bpath_bio_separation(const bpath_bio_graph *g,
                                      const node_t *mod_a, node_t len_a,
                                      const node_t *mod_b, node_t len_b,
                                      double min_confidence,
                                      double unreached_penalty,
                                      bpath_bio_separation_result *res_out);

typedef struct {
  node_t u;
  node_t v;
  node_t w;
  double penalty; // INFINITY / WEIGHT_MAX forbids u -> v -> w; >= 0 adds switching cost
} bpath_bio_triplet_rule;

bpath_bio_status bpath_bio_reconstruct_path_constrained(
    const bpath_bio_graph *g, node_t start, node_t goal,
    const bpath_bio_triplet_rule *rules, size_t num_rules, int forbid_backtrack,
    double min_confidence, node_t *path_out, node_t path_cap,
    node_t *path_len_out, weight_t *dist_out);

typedef struct {
  node_t protein;
  const bpath_profile_point *pts;
  size_t num_pts;
  double period; // > 0.0 periodic (e.g. 24.0 h); 0.0 aperiodic
} bpath_bio_temporal_gene;

// Profiles must be non-negative and satisfy FIFO (slope >= -1.0 including wrap-around).
// *cost_out receives net traversal cost (arrival_time - depart_time).
bpath_bio_status bpath_bio_temporal_pathway(
    const bpath_bio_graph *g, node_t start, node_t goal, double depart_time,
    const bpath_bio_temporal_gene *genes, size_t num_genes, node_t *path_out,
    node_t path_cap, node_t *path_len_out, weight_t *cost_out);

#ifdef __cplusplus
}
#endif

#endif // BPATH_BIO_H
