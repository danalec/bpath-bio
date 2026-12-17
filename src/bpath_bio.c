#define _POSIX_C_SOURCE 200809L

#include "bpath_bio.h"

#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#define BPATH_BIO_BLOCK_W ((weight_t)1e6)
#define BPATH_BIO_BLOCK_BUDGET ((weight_t)5e5)
#define BPATH_BIO_MAGIC "BPBIO001"

const char *bpath_bio_status_str(bpath_bio_status st) {
  switch (st) {
  case BPATH_BIO_OK:
    return "OK";
  case BPATH_BIO_ERR_NULL_ARG:
    return "NULL argument";
  case BPATH_BIO_ERR_EMPTY:
    return "empty graph or input set";
  case BPATH_BIO_ERR_BAD_PROB:
    return "edge probability outside (0, 1]";
  case BPATH_BIO_ERR_BAD_NODE:
    return "node index out of range";
  case BPATH_BIO_ERR_ALLOC:
    return "memory allocation failed";
  case BPATH_BIO_ERR_ENGINE:
    return "underlying bpath engine error";
  case BPATH_BIO_ERR_IO:
    return "file I/O or format error";
  }
  return "unknown status";
}

static double now_ms(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

static uint32_t resolve_threads(uint32_t requested, size_t work_items) {
  uint32_t t = requested;
  if (t == 0) {
    long nc = sysconf(_SC_NPROCESSORS_ONLN);
    t = (nc > 0) ? (uint32_t)nc : 1u;
  }
  if (t < 1u)
    t = 1u;
  if (work_items > 0 && (size_t)t > work_items)
    t = (uint32_t)work_items;
  return t;
}

// Deterministic SplitMix64 PRNG (independent per trial -> thread-invariant).
static inline uint64_t splitmix64(uint64_t *state) {
  uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

static inline uint64_t rand_below64(uint64_t *state, uint64_t bound) {
  if (bound <= 1ULL)
    return 0ULL;
  uint64_t threshold = (0ULL - bound) % bound;
  for (;;) {
    uint64_t r = splitmix64(state);
    if (r >= threshold)
      return r % bound;
  }
}

// ---------------------------------------------------------------------------
// Graph construction, degree binning, binary loader
// ---------------------------------------------------------------------------

typedef struct {
  node_t u;
  node_t v;
  weight_t w;
} raw_arc;

static int cmp_raw_arc(const void *a, const void *b) {
  const raw_arc *x = (const raw_arc *)a;
  const raw_arc *y = (const raw_arc *)b;
  if (x->u != y->u)
    return (x->u < y->u) ? -1 : 1;
  if (x->v != y->v)
    return (x->v < y->v) ? -1 : 1;
  if (x->w != y->w)
    return (x->w < y->w) ? -1 : 1;
  return 0;
}

typedef struct {
  node_t id;
  uint32_t deg;
} node_deg;

static int cmp_node_deg(const void *a, const void *b) {
  const node_deg *x = (const node_deg *)a;
  const node_deg *y = (const node_deg *)b;
  if (x->deg != y->deg)
    return (x->deg < y->deg) ? -1 : 1;
  return (x->id < y->id) ? -1 : (x->id > y->id ? 1 : 0);
}

static bpath_bio_status build_degree_bins(bpath_bio_graph *g) {
  const node_t n = g->csr.n;
  node_deg *order = (node_deg *)malloc(sizeof(node_deg) * (size_t)n);
  if (!order)
    return BPATH_BIO_ERR_ALLOC;
  for (node_t i = 0; i < n; i++) {
    order[i].id = i;
    order[i].deg = g->degree[i];
  }
  qsort(order, (size_t)n, sizeof(node_deg), cmp_node_deg);

  // Target bin size >= 100 on real human interactomes (Guney et al. 2016),
  // scaled down cleanly for small unit-test graphs.
  node_t min_bin = (n >= 500) ? 100u : (n >= 40 ? 10u : n);
  if (min_bin < 1u)
    min_bin = 1u;

  uint32_t cap_bins = (uint32_t)(n / min_bin) + 2u;
  g->bin_offset = (node_t *)malloc(sizeof(node_t) * ((size_t)cap_bins + 1u));
  g->bin_nodes = (node_t *)malloc(sizeof(node_t) * (size_t)n);
  g->bin_of = (uint32_t *)malloc(sizeof(uint32_t) * (size_t)n);
  if (!g->bin_offset || !g->bin_nodes || !g->bin_of) {
    free(order);
    return BPATH_BIO_ERR_ALLOC;
  }

  uint32_t nb = 0;
  node_t pos = 0;
  g->bin_offset[0] = 0;
  while (pos < n) {
    node_t end = pos + min_bin;
    if (end > n)
      end = n;
    // Extend to include all ties at boundary degree so equal-degree nodes stay
    // in one bin unless that leaves a tiny tail (< min_bin / 2).
    while (end < n && order[end].deg == order[end - 1].deg)
      end++;
    if (n - end > 0 && n - end < min_bin / 2u)
      end = n;
    for (node_t j = pos; j < end; j++) {
      g->bin_nodes[j] = order[j].id;
      g->bin_of[order[j].id] = nb;
    }
    nb++;
    g->bin_offset[nb] = end;
    pos = end;
  }
  g->num_bins = nb;
  free(order);
  return BPATH_BIO_OK;
}

bpath_bio_status bpath_bio_graph_build(node_t n, const node_t *u,
                                       const node_t *v, const double *prob,
                                       size_t num_edges, int undirected,
                                       bpath_bio_graph *out) {
  if (!out)
    return BPATH_BIO_ERR_NULL_ARG;
  memset(out, 0, sizeof(*out));
  if (n == 0)
    return BPATH_BIO_ERR_EMPTY;
  if (num_edges > 0 && (!u || !v || !prob))
    return BPATH_BIO_ERR_NULL_ARG;

  size_t raw_cap = undirected ? (num_edges * 2u) : num_edges;
  raw_arc *arcs = NULL;
  size_t raw_len = 0;
  if (raw_cap > 0) {
    arcs = (raw_arc *)malloc(sizeof(raw_arc) * raw_cap);
    if (!arcs)
      return BPATH_BIO_ERR_ALLOC;
  }

  for (size_t i = 0; i < num_edges; i++) {
    if (u[i] >= n || v[i] >= n) {
      free(arcs);
      return BPATH_BIO_ERR_BAD_NODE;
    }
    double p = prob[i];
    if (isnan(p) || p <= 0.0 || p > 1.0) {
      free(arcs);
      return BPATH_BIO_ERR_BAD_PROB;
    }
    if (u[i] == v[i])
      continue; // ignore self-loops
    weight_t w = (p >= 1.0) ? (weight_t)0.0 : (weight_t)(-log(p));
    arcs[raw_len].u = u[i];
    arcs[raw_len].v = v[i];
    arcs[raw_len].w = w;
    raw_len++;
    if (undirected) {
      arcs[raw_len].u = v[i];
      arcs[raw_len].v = u[i];
      arcs[raw_len].w = w;
      raw_len++;
    }
  }

  if (raw_len > 1)
    qsort(arcs, raw_len, sizeof(raw_arc), cmp_raw_arc);

  // Deduplicate parallel (u, v) arcs keeping smallest weight (highest prob).
  size_t uniq = 0;
  for (size_t i = 0; i < raw_len; i++) {
    if (uniq > 0 && arcs[i].u == arcs[uniq - 1].u &&
        arcs[i].v == arcs[uniq - 1].v)
      continue;
    arcs[uniq++] = arcs[i];
  }

  out->csr.n = n;
  out->csr.m = (node_t)uniq;
  out->csr.offset = (node_t *)calloc((size_t)n + 1u, sizeof(node_t));
  out->csr.edges =
      (Edge *)malloc(sizeof(Edge) * (uniq > 0 ? uniq : 1u));
  out->rev_offset = (node_t *)calloc((size_t)n + 1u, sizeof(node_t));
  out->rev_edge_idx =
      (node_t *)malloc(sizeof(node_t) * (uniq > 0 ? uniq : 1u));
  out->degree = (uint32_t *)calloc((size_t)n, sizeof(uint32_t));
  if (!out->csr.offset || !out->csr.edges || !out->rev_offset ||
      !out->rev_edge_idx || !out->degree) {
    free(arcs);
    bpath_bio_graph_free(out);
    return BPATH_BIO_ERR_ALLOC;
  }

  for (size_t i = 0; i < uniq; i++) {
    out->csr.offset[arcs[i].u + 1]++;
    out->rev_offset[arcs[i].v + 1]++;
  }
  for (node_t i = 0; i < n; i++) {
    out->degree[i] = (uint32_t)out->csr.offset[i + 1];
    out->csr.offset[i + 1] += out->csr.offset[i];
    out->rev_offset[i + 1] += out->rev_offset[i];
  }

  node_t *rev_cur = (node_t *)malloc(sizeof(node_t) * ((size_t)n + 1u));
  if (!rev_cur) {
    free(arcs);
    bpath_bio_graph_free(out);
    return BPATH_BIO_ERR_ALLOC;
  }
  memcpy(rev_cur, out->rev_offset, sizeof(node_t) * ((size_t)n + 1u));

  double sum_w = 0.0;
  for (size_t i = 0; i < uniq; i++) {
    out->csr.edges[i].v = arcs[i].v;
    out->csr.edges[i].w = arcs[i].w;
    sum_w += (double)arcs[i].w;
    node_t dst = arcs[i].v;
    out->rev_edge_idx[rev_cur[dst]++] = (node_t)i;
  }
  out->csr.mean_weight = (uniq > 0) ? (weight_t)(sum_w / (double)uniq) : 0.0;
  free(rev_cur);
  free(arcs);

  bpath_bio_status st = build_degree_bins(out);
  if (st != BPATH_BIO_OK) {
    bpath_bio_graph_free(out);
    return st;
  }
  return BPATH_BIO_OK;
}

bpath_bio_status bpath_bio_graph_load_bin(const char *path,
                                          bpath_bio_graph *out) {
  if (!path || !out)
    return BPATH_BIO_ERR_NULL_ARG;
  memset(out, 0, sizeof(*out));
  FILE *f = fopen(path, "rb");
  if (!f)
    return BPATH_BIO_ERR_IO;

  char magic[8];
  uint32_t n32 = 0, flags = 0;
  uint64_t m64 = 0;
  if (fread(magic, 1, 8, f) != 8 || memcmp(magic, BPATH_BIO_MAGIC, 8) != 0 ||
      fread(&n32, sizeof(uint32_t), 1, f) != 1 ||
      fread(&m64, sizeof(uint64_t), 1, f) != 1 ||
      fread(&flags, sizeof(uint32_t), 1, f) != 1) {
    fclose(f);
    return BPATH_BIO_ERR_IO;
  }

  uint32_t *u32 = NULL;
  uint32_t *v32 = NULL;
  double *probs = NULL;
  if (m64 > 0) {
    u32 = (uint32_t *)malloc(sizeof(uint32_t) * (size_t)m64);
    v32 = (uint32_t *)malloc(sizeof(uint32_t) * (size_t)m64);
    probs = (double *)malloc(sizeof(double) * (size_t)m64);
    if (!u32 || !v32 || !probs) {
      free(u32);
      free(v32);
      free(probs);
      fclose(f);
      return BPATH_BIO_ERR_ALLOC;
    }
    if (fread(u32, sizeof(uint32_t), (size_t)m64, f) != (size_t)m64 ||
        fread(v32, sizeof(uint32_t), (size_t)m64, f) != (size_t)m64 ||
        fread(probs, sizeof(double), (size_t)m64, f) != (size_t)m64) {
      free(u32);
      free(v32);
      free(probs);
      fclose(f);
      return BPATH_BIO_ERR_IO;
    }
  }

  node_t *un = NULL;
  node_t *vn = NULL;
  if (m64 > 0) {
    un = (node_t *)malloc(sizeof(node_t) * (size_t)m64);
    vn = (node_t *)malloc(sizeof(node_t) * (size_t)m64);
    if (!un || !vn) {
      free(u32);
      free(v32);
      free(probs);
      free(un);
      free(vn);
      fclose(f);
      return BPATH_BIO_ERR_ALLOC;
    }
    for (uint64_t i = 0; i < m64; i++) {
      un[i] = (node_t)u32[i];
      vn[i] = (node_t)v32[i];
    }
  }
  free(u32);
  free(v32);

  int undirected = (flags & 2u) ? 1 : 0;
  bpath_bio_status st = bpath_bio_graph_build((node_t)n32, un, vn, probs,
                                              (size_t)m64, undirected, out);
  free(un);
  free(vn);
  free(probs);
  if (st != BPATH_BIO_OK) {
    fclose(f);
    return st;
  }

  if (flags & 1u) {
    out->names = (char **)calloc((size_t)n32, sizeof(char *));
    if (!out->names) {
      fclose(f);
      bpath_bio_graph_free(out);
      return BPATH_BIO_ERR_ALLOC;
    }
    for (uint32_t i = 0; i < n32; i++) {
      uint16_t slen = 0;
      if (fread(&slen, sizeof(uint16_t), 1, f) != 1) {
        fclose(f);
        bpath_bio_graph_free(out);
        return BPATH_BIO_ERR_IO;
      }
      out->names[i] = (char *)malloc((size_t)slen + 1u);
      if (!out->names[i]) {
        fclose(f);
        bpath_bio_graph_free(out);
        return BPATH_BIO_ERR_ALLOC;
      }
      if (slen > 0 && fread(out->names[i], 1, slen, f) != slen) {
        fclose(f);
        bpath_bio_graph_free(out);
        return BPATH_BIO_ERR_IO;
      }
      out->names[i][slen] = '\0';
    }
  }

  fclose(f);
  return BPATH_BIO_OK;
}

node_t bpath_bio_find_node(const bpath_bio_graph *g, const char *symbol) {
  if (!g || !g->names || !symbol)
    return NODE_MAX;
  for (node_t i = 0; i < g->csr.n; i++) {
    if (g->names[i] && strcmp(g->names[i], symbol) == 0)
      return i;
  }
  return NODE_MAX;
}

void bpath_bio_graph_free(bpath_bio_graph *g) {
  if (!g)
    return;
  free(g->csr.offset);
  free(g->csr.edges);
  free(g->rev_offset);
  free(g->rev_edge_idx);
  free(g->degree);
  free(g->bin_of);
  free(g->bin_offset);
  free(g->bin_nodes);
  if (g->names) {
    for (node_t i = 0; i < g->csr.n; i++)
      free(g->names[i]);
    free(g->names);
  }
  memset(g, 0, sizeof(*g));
}

// ---------------------------------------------------------------------------
// Internal helpers: degree-matched sampling & single proximity evaluation
// ---------------------------------------------------------------------------

static void sample_degree_matched(const bpath_bio_graph *g,
                                  const node_t *orig_set, node_t len,
                                  uint64_t *rng, uint8_t *used,
                                  node_t *out_set) {
  for (node_t i = 0; i < len; i++) {
    uint32_t b = g->bin_of[orig_set[i]];
    node_t lo = g->bin_offset[b];
    node_t hi = g->bin_offset[b + 1];
    node_t sz = hi - lo;
    node_t pick = NODE_MAX;

    // Rejection sampling inside matching degree bin
    for (uint32_t attempt = 0; attempt < 32u; attempt++) {
      node_t cand = g->bin_nodes[lo + (node_t)rand_below64(rng, sz)];
      if (!used[cand]) {
        pick = cand;
        break;
      }
    }
    if (pick == NODE_MAX) {
      // Deterministic linear scan inside bin, then neighbor bins if saturated
      for (node_t j = 0; j < sz; j++) {
        node_t cand = g->bin_nodes[lo + j];
        if (!used[cand]) {
          pick = cand;
          break;
        }
      }
    }
    if (pick == NODE_MAX) {
      for (node_t j = 0; j < g->csr.n; j++) {
        if (!used[j]) {
          pick = j;
          break;
        }
      }
    }
    used[pick] = 1u;
    out_set[i] = pick;
  }
  for (node_t i = 0; i < len; i++)
    used[out_set[i]] = 0u;
}

static bpath_bio_status eval_proximity_once(
    bpath_workspace *ws, const CSRGraph *csr, const node_t *targets,
    const weight_t *target_potentials, node_t len_targets,
    const node_t *disease, node_t len_disease, double budget,
    double unreached_penalty, uint32_t flags, weight_t *d_buf,
    node_t *root_buf, double *dc_out, node_t *reached_out) {
  bpath_opts bopts = bpath_opts_default();
  bopts.budget = (budget > 0.0 && budget < (double)BPATH_UNBOUNDED)
                     ? (weight_t)budget
                     : BPATH_UNBOUNDED;
  bopts.flags = flags;

  bpath_status st =
      bpath_solve_ws(ws, csr, targets, target_potentials, len_targets, &bopts,
                     d_buf, NULL, root_buf, NULL);
  if (st != BPATH_OK)
    return BPATH_BIO_ERR_ENGINE;

  double sum = 0.0;
  node_t reached = 0;
  for (node_t i = 0; i < len_disease; i++) {
    weight_t dv = d_buf[disease[i]];
    if (dv < WEIGHT_MAX && (bopts.budget == BPATH_UNBOUNDED || dv <= bopts.budget)) {
      sum += (double)dv;
      reached++;
    } else {
      sum += unreached_penalty;
    }
  }
  *dc_out = sum / (double)len_disease;
  if (reached_out)
    *reached_out = reached;
  return BPATH_BIO_OK;
}

// ---------------------------------------------------------------------------
// 1. Parallel Affinity-Weighted Network Proximity & Permutation Z-Score
// ---------------------------------------------------------------------------

typedef struct {
  const bpath_bio_graph *g;
  const node_t *targets;
  const weight_t *target_potentials;
  node_t len_targets;
  const node_t *disease;
  node_t len_disease;
  double budget;
  double unreached_penalty;
  uint32_t flags;
  uint64_t seed;
  uint32_t start_perm;
  uint32_t end_perm;
  double *null_vals;
  bpath_bio_status status;
} prox_worker_ctx;

static void *prox_worker(void *arg) {
  prox_worker_ctx *c = (prox_worker_ctx *)arg;
  bpath_workspace *ws = bpath_workspace_create();
  weight_t *d_buf = (weight_t *)malloc(sizeof(weight_t) * (size_t)c->g->csr.n);
  uint8_t *used = (uint8_t *)calloc((size_t)c->g->csr.n, sizeof(uint8_t));
  node_t *rand_t = (node_t *)malloc(sizeof(node_t) * (size_t)c->len_targets);
  node_t *rand_d = (node_t *)malloc(sizeof(node_t) * (size_t)c->len_disease);
  if (!ws || !d_buf || !used || !rand_t || !rand_d) {
    c->status = BPATH_BIO_ERR_ALLOC;
    free(d_buf);
    free(used);
    free(rand_t);
    free(rand_d);
    if (ws)
      bpath_workspace_destroy(ws);
    return NULL;
  }

  c->status = BPATH_BIO_OK;
  for (uint32_t r = c->start_perm; r < c->end_perm; r++) {
    uint64_t rng = c->seed ^ ((uint64_t)(r + 1u) * 0x9E3779B97F4A7C15ULL);
    sample_degree_matched(c->g, c->targets, c->len_targets, &rng, used, rand_t);
    sample_degree_matched(c->g, c->disease, c->len_disease, &rng, used, rand_d);
    double dc = 0.0;
    bpath_bio_status st = eval_proximity_once(
        ws, &c->g->csr, rand_t, c->target_potentials, c->len_targets, rand_d,
        c->len_disease, c->budget, c->unreached_penalty, c->flags, d_buf, NULL,
        &dc, NULL);
    if (st != BPATH_BIO_OK) {
      c->status = st;
      break;
    }
    c->null_vals[r] = dc;
  }

  free(d_buf);
  free(used);
  free(rand_t);
  free(rand_d);
  bpath_workspace_destroy(ws);
  return NULL;
}

bpath_bio_status bpath_bio_proximity(
    const bpath_bio_graph *g, const node_t *targets,
    const weight_t *target_potentials, node_t len_targets,
    const node_t *disease, node_t len_disease,
    const bpath_bio_proximity_opts *opts_in,
    bpath_bio_proximity_result *res_out, weight_t *closest_dist_out,
    node_t *closest_target_out) {
  if (!g || !targets || !disease || !res_out)
    return BPATH_BIO_ERR_NULL_ARG;
  if (g->csr.n == 0 || len_targets == 0 || len_disease == 0)
    return BPATH_BIO_ERR_EMPTY;
  for (node_t i = 0; i < len_targets; i++)
    if (targets[i] >= g->csr.n)
      return BPATH_BIO_ERR_BAD_NODE;
  for (node_t i = 0; i < len_disease; i++)
    if (disease[i] >= g->csr.n)
      return BPATH_BIO_ERR_BAD_NODE;

  bpath_bio_proximity_opts opts =
      opts_in ? *opts_in : bpath_bio_proximity_opts_default();
  double budget = 0.0;
  if (opts.min_confidence > 0.0) {
    if (opts.min_confidence > 1.0)
      return BPATH_BIO_ERR_BAD_PROB;
    budget = -log(opts.min_confidence);
  }

  double t0 = now_ms();
  memset(res_out, 0, sizeof(*res_out));
  res_out->total_disease = len_disease;

  // 1. Observed exact proximity (single multi-source bpath_solve_ws call)
  bpath_workspace *ws = bpath_workspace_create();
  weight_t *d_buf = (weight_t *)malloc(sizeof(weight_t) * (size_t)g->csr.n);
  node_t *root_buf =
      closest_target_out
          ? (node_t *)malloc(sizeof(node_t) * (size_t)g->csr.n)
          : NULL;
  if (!ws || !d_buf || (closest_target_out && !root_buf)) {
    free(d_buf);
    free(root_buf);
    if (ws)
      bpath_workspace_destroy(ws);
    return BPATH_BIO_ERR_ALLOC;
  }

  bpath_bio_status st = eval_proximity_once(
      ws, &g->csr, targets, target_potentials, len_targets, disease,
      len_disease, budget, opts.unreached_penalty, opts.bpath_flags, d_buf,
      root_buf, &res_out->d_c, &res_out->reached_disease);
  if (st == BPATH_BIO_OK) {
    for (node_t i = 0; i < len_disease; i++) {
      if (closest_dist_out)
        closest_dist_out[i] = d_buf[disease[i]];
      if (closest_target_out)
        closest_target_out[i] = root_buf[disease[i]];
    }
  }
  free(d_buf);
  free(root_buf);
  bpath_workspace_destroy(ws);
  if (st != BPATH_BIO_OK)
    return st;

  // 2. Parallel degree-preserving permutation null distribution
  if (opts.num_perms > 0) {
    double *null_vals = (double *)malloc(sizeof(double) * opts.num_perms);
    if (!null_vals)
      return BPATH_BIO_ERR_ALLOC;

    uint32_t nt = resolve_threads(opts.num_threads, opts.num_perms);
    pthread_t *threads = (pthread_t *)malloc(sizeof(pthread_t) * nt);
    prox_worker_ctx *ctxs =
        (prox_worker_ctx *)malloc(sizeof(prox_worker_ctx) * nt);
    if (!threads || !ctxs) {
      free(null_vals);
      free(threads);
      free(ctxs);
      return BPATH_BIO_ERR_ALLOC;
    }

    uint32_t chunk = opts.num_perms / nt;
    uint32_t rem = opts.num_perms % nt;
    uint32_t cur = 0;
    for (uint32_t t = 0; t < nt; t++) {
      uint32_t len = chunk + (t < rem ? 1u : 0u);
      ctxs[t].g = g;
      ctxs[t].targets = targets;
      ctxs[t].target_potentials = target_potentials;
      ctxs[t].len_targets = len_targets;
      ctxs[t].disease = disease;
      ctxs[t].len_disease = len_disease;
      ctxs[t].budget = budget;
      ctxs[t].unreached_penalty = opts.unreached_penalty;
      ctxs[t].flags = opts.bpath_flags;
      ctxs[t].seed = opts.seed;
      ctxs[t].start_perm = cur;
      ctxs[t].end_perm = cur + len;
      ctxs[t].null_vals = null_vals;
      ctxs[t].status = BPATH_BIO_OK;
      cur += len;
      pthread_create(&threads[t], NULL, prox_worker, &ctxs[t]);
    }
    for (uint32_t t = 0; t < nt; t++) {
      pthread_join(threads[t], NULL);
      if (ctxs[t].status != BPATH_BIO_OK && st == BPATH_BIO_OK)
        st = ctxs[t].status;
    }
    free(threads);
    free(ctxs);
    if (st != BPATH_BIO_OK) {
      free(null_vals);
      return st;
    }

    // Deterministic reduction in fixed trial order 0..num_perms-1
    double sum = 0.0;
    uint32_t le_cnt = 0;
    for (uint32_t r = 0; r < opts.num_perms; r++) {
      sum += null_vals[r];
      if (null_vals[r] <= res_out->d_c + 1e-12)
        le_cnt++;
    }
    double mean = sum / (double)opts.num_perms;
    double var = 0.0;
    for (uint32_t r = 0; r < opts.num_perms; r++) {
      double diff = null_vals[r] - mean;
      var += diff * diff;
    }
    double sd = (opts.num_perms > 1u)
                    ? sqrt(var / (double)(opts.num_perms - 1u))
                    : 0.0;
    res_out->mean_null = mean;
    res_out->std_null = sd;
    res_out->z_score = (sd > 1e-12) ? ((res_out->d_c - mean) / sd) : 0.0;
    res_out->empirical_p =
        (double)(1u + le_cnt) / (double)(1u + opts.num_perms);
    free(null_vals);
  }

  res_out->elapsed_ms = now_ms() - t0;
  return BPATH_BIO_OK;
}

// ---------------------------------------------------------------------------
// 2. Dynamic Knockout Perturbation, Bypass Pathways & Synthetic Lethality
// ---------------------------------------------------------------------------

typedef struct {
  node_t edge_idx;
  weight_t old_w;
} saved_edge;

typedef struct {
  saved_edge *items;
  size_t len;
  size_t cap;
} edge_undo;

static int undo_push(edge_undo *u, node_t idx, weight_t w) {
  if (u->len == u->cap) {
    size_t nc = (u->cap == 0) ? 256u : (u->cap * 2u);
    saved_edge *p = (saved_edge *)realloc(u->items, sizeof(saved_edge) * nc);
    if (!p)
      return 0;
    u->items = p;
    u->cap = nc;
  }
  u->items[u->len].edge_idx = idx;
  u->items[u->len].old_w = w;
  u->len++;
  return 1;
}

static int block_vertex_edges(const bpath_bio_graph *g, Edge *local_edges,
                              node_t v, edge_undo *undo) {
  for (node_t e = g->csr.offset[v]; e < g->csr.offset[v + 1]; e++) {
    if (local_edges[e].w < BPATH_BIO_BLOCK_W) {
      if (!undo_push(undo, e, local_edges[e].w))
        return 0;
      local_edges[e].w = BPATH_BIO_BLOCK_W;
    }
  }
  for (node_t r = g->rev_offset[v]; r < g->rev_offset[v + 1]; r++) {
    node_t e = g->rev_edge_idx[r];
    if (local_edges[e].w < BPATH_BIO_BLOCK_W) {
      if (!undo_push(undo, e, local_edges[e].w))
        return 0;
      local_edges[e].w = BPATH_BIO_BLOCK_W;
    }
  }
  return 1;
}

static void restore_edges(Edge *local_edges, edge_undo *undo) {
  while (undo->len > 0) {
    undo->len--;
    local_edges[undo->items[undo->len].edge_idx].w =
        undo->items[undo->len].old_w;
  }
}

static int node_in_list(node_t x, const node_t *list, node_t len) {
  for (node_t i = 0; i < len; i++)
    if (list[i] == x)
      return 1;
  return 0;
}

static bpath_bio_status eval_knockout_set(
    bpath_workspace *ws, const bpath_bio_graph *g, CSRGraph *local_csr,
    edge_undo *undo, const node_t *sources, node_t len_sources,
    const node_t *effectors, node_t len_effectors, const node_t *ko,
    node_t len_ko, double conf_budget, double unreached_penalty,
    node_t *active_src, weight_t *d_buf, node_t *pr_buf, double *mean_dist_out,
    node_t *reached_out) {
  for (node_t k = 0; k < len_ko; k++) {
    if (!block_vertex_edges(g, local_csr->edges, ko[k], undo)) {
      restore_edges(local_csr->edges, undo);
      return BPATH_BIO_ERR_ALLOC;
    }
  }

  node_t n_act = 0;
  for (node_t i = 0; i < len_sources; i++) {
    if (!node_in_list(sources[i], ko, len_ko))
      active_src[n_act++] = sources[i];
  }

  bpath_bio_status status = BPATH_BIO_OK;
  if (n_act == 0) {
    for (node_t i = 0; i < g->csr.n; i++) {
      d_buf[i] = WEIGHT_MAX;
      if (pr_buf)
        pr_buf[i] = NODE_MAX;
    }
    *mean_dist_out = unreached_penalty;
    *reached_out = 0;
  } else {
    bpath_opts bopts = bpath_opts_default();
    weight_t eff_budget = BPATH_BIO_BLOCK_BUDGET;
    if (conf_budget > 0.0 && conf_budget < (double)eff_budget)
      eff_budget = (weight_t)conf_budget;
    bopts.budget = eff_budget;
    // BPATH_FORCE_RADIX16 handles arbitrary dynamic edge penalties in O(1)
    // without rescanning O(m) graph stats on each knockout.
    bopts.flags = BPATH_FORCE_RADIX16;

    bpath_status bst = bpath_solve_ws(ws, local_csr, active_src, NULL, n_act,
                                      &bopts, d_buf, pr_buf, NULL, NULL);
    if (bst != BPATH_OK) {
      status = BPATH_BIO_ERR_ENGINE;
    } else {
      double sum = 0.0;
      node_t reached = 0;
      for (node_t i = 0; i < len_effectors; i++) {
        node_t e = effectors[i];
        weight_t dv = d_buf[e];
        if (!node_in_list(e, ko, len_ko) && dv < WEIGHT_MAX &&
            dv <= eff_budget) {
          sum += (double)dv;
          reached++;
        } else {
          sum += unreached_penalty;
        }
      }
      *mean_dist_out = sum / (double)len_effectors;
      *reached_out = reached;
    }
  }

  restore_edges(local_csr->edges, undo);
  return status;
}

typedef struct {
  const bpath_bio_graph *g;
  const node_t *sources;
  node_t len_sources;
  const node_t *effectors;
  node_t len_effectors;
  const node_t *candidates;
  double conf_budget;
  double unreached_penalty;
  double base_dist;
  node_t base_reached;
  node_t start_idx;
  node_t end_idx;
  bpath_bio_ko_score *out_scores;
  bpath_bio_status status;
} ko_worker_ctx;

static void *ko_worker(void *arg) {
  ko_worker_ctx *c = (ko_worker_ctx *)arg;
  bpath_workspace *ws = bpath_workspace_create();
  size_t m_cnt = (c->g->csr.m > 0) ? (size_t)c->g->csr.m : 1u;
  Edge *local_edges = (Edge *)malloc(sizeof(Edge) * m_cnt);
  weight_t *d_buf = (weight_t *)malloc(sizeof(weight_t) * (size_t)c->g->csr.n);
  node_t *act_src = (node_t *)malloc(sizeof(node_t) * (size_t)c->len_sources);
  edge_undo undo = {NULL, 0, 0};

  if (!ws || !local_edges || !d_buf || !act_src) {
    c->status = BPATH_BIO_ERR_ALLOC;
    free(local_edges);
    free(d_buf);
    free(act_src);
    if (ws)
      bpath_workspace_destroy(ws);
    return NULL;
  }
  if (c->g->csr.m > 0)
    memcpy(local_edges, c->g->csr.edges, sizeof(Edge) * (size_t)c->g->csr.m);
  CSRGraph local_csr = c->g->csr;
  local_csr.edges = local_edges;

  c->status = BPATH_BIO_OK;
  for (node_t i = c->start_idx; i < c->end_idx; i++) {
    node_t ko_node = c->candidates[i];
    double kd = 0.0;
    node_t kr = 0;
    bpath_bio_status st = eval_knockout_set(
        ws, c->g, &local_csr, &undo, c->sources, c->len_sources, c->effectors,
        c->len_effectors, &ko_node, 1u, c->conf_budget, c->unreached_penalty,
        act_src, d_buf, NULL, &kd, &kr);
    if (st != BPATH_BIO_OK) {
      c->status = st;
      break;
    }
    bpath_bio_ko_score *sc = &c->out_scores[i];
    sc->knocked_out = ko_node;
    sc->base_dist = c->base_dist;
    sc->ko_dist = kd;
    sc->delta = kd - c->base_dist;
    sc->base_reached = c->base_reached;
    sc->ko_reached = kr;
    sc->lost_targets = (c->base_reached >= kr) ? (c->base_reached - kr) : 0u;
  }

  free(undo.items);
  free(local_edges);
  free(d_buf);
  free(act_src);
  bpath_workspace_destroy(ws);
  return NULL;
}

bpath_bio_status bpath_bio_screen_knockouts(
    const bpath_bio_graph *g, const node_t *sources, node_t len_sources,
    const node_t *effectors, node_t len_effectors, const node_t *candidates,
    node_t len_cand, double min_confidence, double unreached_penalty,
    uint32_t num_threads, bpath_bio_ko_score *out_scores) {
  if (!g || !sources || !effectors || !candidates || !out_scores)
    return BPATH_BIO_ERR_NULL_ARG;
  if (g->csr.n == 0 || len_sources == 0 || len_effectors == 0 || len_cand == 0)
    return BPATH_BIO_ERR_EMPTY;
  for (node_t i = 0; i < len_sources; i++)
    if (sources[i] >= g->csr.n)
      return BPATH_BIO_ERR_BAD_NODE;
  for (node_t i = 0; i < len_effectors; i++)
    if (effectors[i] >= g->csr.n)
      return BPATH_BIO_ERR_BAD_NODE;
  for (node_t i = 0; i < len_cand; i++)
    if (candidates[i] >= g->csr.n)
      return BPATH_BIO_ERR_BAD_NODE;

  double conf_budget = 0.0;
  if (min_confidence > 0.0) {
    if (min_confidence > 1.0)
      return BPATH_BIO_ERR_BAD_PROB;
    conf_budget = -log(min_confidence);
  }

  // Baseline S -> D distance without any knockout
  double base_dist = 0.0;
  node_t base_reached = 0;
  {
    bpath_workspace *ws = bpath_workspace_create();
    weight_t *d_buf = (weight_t *)malloc(sizeof(weight_t) * (size_t)g->csr.n);
    node_t *act_src = (node_t *)malloc(sizeof(node_t) * (size_t)len_sources);
    if (!ws || !d_buf || !act_src) {
      free(d_buf);
      free(act_src);
      if (ws)
        bpath_workspace_destroy(ws);
      return BPATH_BIO_ERR_ALLOC;
    }
    CSRGraph base_csr = g->csr;
    edge_undo dummy = {NULL, 0, 0};
    bpath_bio_status st = eval_knockout_set(
        ws, g, &base_csr, &dummy, sources, len_sources, effectors,
        len_effectors, NULL, 0u, conf_budget, unreached_penalty, act_src, d_buf,
        NULL, &base_dist, &base_reached);
    free(d_buf);
    free(act_src);
    bpath_workspace_destroy(ws);
    if (st != BPATH_BIO_OK)
      return st;
  }

  uint32_t nt = resolve_threads(num_threads, len_cand);
  pthread_t *threads = (pthread_t *)malloc(sizeof(pthread_t) * nt);
  ko_worker_ctx *ctxs = (ko_worker_ctx *)malloc(sizeof(ko_worker_ctx) * nt);
  if (!threads || !ctxs) {
    free(threads);
    free(ctxs);
    return BPATH_BIO_ERR_ALLOC;
  }

  node_t chunk = len_cand / nt;
  node_t rem = len_cand % nt;
  node_t cur = 0;
  for (uint32_t t = 0; t < nt; t++) {
    node_t len = chunk + (t < rem ? 1u : 0u);
    ctxs[t].g = g;
    ctxs[t].sources = sources;
    ctxs[t].len_sources = len_sources;
    ctxs[t].effectors = effectors;
    ctxs[t].len_effectors = len_effectors;
    ctxs[t].candidates = candidates;
    ctxs[t].conf_budget = conf_budget;
    ctxs[t].unreached_penalty = unreached_penalty;
    ctxs[t].base_dist = base_dist;
    ctxs[t].base_reached = base_reached;
    ctxs[t].start_idx = cur;
    ctxs[t].end_idx = cur + len;
    ctxs[t].out_scores = out_scores;
    ctxs[t].status = BPATH_BIO_OK;
    cur += len;
    pthread_create(&threads[t], NULL, ko_worker, &ctxs[t]);
  }
  bpath_bio_status st = BPATH_BIO_OK;
  for (uint32_t t = 0; t < nt; t++) {
    pthread_join(threads[t], NULL);
    if (ctxs[t].status != BPATH_BIO_OK && st == BPATH_BIO_OK)
      st = ctxs[t].status;
  }
  free(threads);
  free(ctxs);
  return st;
}

bpath_bio_status bpath_bio_reconstruct_path(
    const bpath_bio_graph *g, const node_t *sources, node_t len_sources,
    node_t dst, const node_t *ko, node_t len_ko, double min_confidence,
    node_t *path_out, node_t path_cap, node_t *path_len_out,
    weight_t *dist_out) {
  if (!g || !sources || !path_len_out || !dist_out)
    return BPATH_BIO_ERR_NULL_ARG;
  if (g->csr.n == 0 || len_sources == 0)
    return BPATH_BIO_ERR_EMPTY;
  if (dst >= g->csr.n)
    return BPATH_BIO_ERR_BAD_NODE;
  for (node_t i = 0; i < len_sources; i++)
    if (sources[i] >= g->csr.n)
      return BPATH_BIO_ERR_BAD_NODE;
  for (node_t i = 0; i < len_ko; i++)
    if (ko[i] >= g->csr.n)
      return BPATH_BIO_ERR_BAD_NODE;

  double conf_budget = 0.0;
  if (min_confidence > 0.0) {
    if (min_confidence > 1.0)
      return BPATH_BIO_ERR_BAD_PROB;
    conf_budget = -log(min_confidence);
  }

  bpath_workspace *ws = bpath_workspace_create();
  size_t m_cnt = (g->csr.m > 0) ? (size_t)g->csr.m : 1u;
  Edge *local_edges = (Edge *)malloc(sizeof(Edge) * m_cnt);
  weight_t *d_buf = (weight_t *)malloc(sizeof(weight_t) * (size_t)g->csr.n);
  node_t *pr_buf = (node_t *)malloc(sizeof(node_t) * (size_t)g->csr.n);
  node_t *act_src = (node_t *)malloc(sizeof(node_t) * (size_t)len_sources);
  edge_undo undo = {NULL, 0, 0};
  if (!ws || !local_edges || !d_buf || !pr_buf || !act_src) {
    free(local_edges);
    free(d_buf);
    free(pr_buf);
    free(act_src);
    if (ws)
      bpath_workspace_destroy(ws);
    return BPATH_BIO_ERR_ALLOC;
  }
  if (g->csr.m > 0)
    memcpy(local_edges, g->csr.edges, sizeof(Edge) * (size_t)g->csr.m);
  CSRGraph local_csr = g->csr;
  local_csr.edges = local_edges;

  double md = 0.0;
  node_t rc = 0;
  bpath_bio_status st = eval_knockout_set(
      ws, g, &local_csr, &undo, sources, len_sources, &dst, 1u, ko, len_ko,
      conf_budget, (double)WEIGHT_MAX, act_src, d_buf, pr_buf, &md, &rc);

  *path_len_out = 0;
  *dist_out = WEIGHT_MAX;
  if (st == BPATH_BIO_OK && rc == 1u && d_buf[dst] < WEIGHT_MAX) {
    *dist_out = d_buf[dst];
    node_t *rev = (node_t *)malloc(sizeof(node_t) * (size_t)g->csr.n);
    if (!rev) {
      st = BPATH_BIO_ERR_ALLOC;
    } else {
      node_t len = 0;
      node_t cur = dst;
      while (cur != NODE_MAX && len < g->csr.n) {
        rev[len++] = cur;
        cur = pr_buf[cur];
      }
      node_t out_n = (len < path_cap) ? len : path_cap;
      if (path_out && out_n > 0) {
        for (node_t i = 0; i < out_n; i++)
          path_out[i] = rev[len - 1u - i];
      }
      *path_len_out = out_n;
      free(rev);
    }
  }

  free(undo.items);
  free(local_edges);
  free(d_buf);
  free(pr_buf);
  free(act_src);
  bpath_workspace_destroy(ws);
  return st;
}

typedef struct {
  const bpath_bio_graph *g;
  const node_t *sources;
  node_t len_sources;
  const node_t *effectors;
  node_t len_effectors;
  const node_t *candidates;
  const bpath_bio_ko_score *singles;
  double conf_budget;
  double unreached_penalty;
  double base_dist;
  size_t start_pair;
  size_t end_pair;
  const size_t *pair_i;
  const size_t *pair_j;
  bpath_bio_sl_pair *out_pairs;
  bpath_bio_status status;
} sl_worker_ctx;

static void *sl_worker(void *arg) {
  sl_worker_ctx *c = (sl_worker_ctx *)arg;
  bpath_workspace *ws = bpath_workspace_create();
  size_t m_cnt = (c->g->csr.m > 0) ? (size_t)c->g->csr.m : 1u;
  Edge *local_edges = (Edge *)malloc(sizeof(Edge) * m_cnt);
  weight_t *d_buf = (weight_t *)malloc(sizeof(weight_t) * (size_t)c->g->csr.n);
  node_t *act_src = (node_t *)malloc(sizeof(node_t) * (size_t)c->len_sources);
  edge_undo undo = {NULL, 0, 0};
  if (!ws || !local_edges || !d_buf || !act_src) {
    c->status = BPATH_BIO_ERR_ALLOC;
    free(local_edges);
    free(d_buf);
    free(act_src);
    if (ws)
      bpath_workspace_destroy(ws);
    return NULL;
  }
  if (c->g->csr.m > 0)
    memcpy(local_edges, c->g->csr.edges, sizeof(Edge) * (size_t)c->g->csr.m);
  CSRGraph local_csr = c->g->csr;
  local_csr.edges = local_edges;

  c->status = BPATH_BIO_OK;
  for (size_t p = c->start_pair; p < c->end_pair; p++) {
    size_t ii = c->pair_i[p];
    size_t jj = c->pair_j[p];
    node_t ko[2] = {c->candidates[ii], c->candidates[jj]};
    double kd = 0.0;
    node_t kr = 0;
    bpath_bio_status st = eval_knockout_set(
        ws, c->g, &local_csr, &undo, c->sources, c->len_sources, c->effectors,
        c->len_effectors, ko, 2u, c->conf_budget, c->unreached_penalty, act_src,
        d_buf, NULL, &kd, &kr);
    if (st != BPATH_BIO_OK) {
      c->status = st;
      break;
    }
    double du = c->singles[ii].delta;
    double dv = c->singles[jj].delta;
    double duv = kd - c->base_dist;
    bpath_bio_sl_pair *out = &c->out_pairs[p];
    out->u = ko[0];
    out->v = ko[1];
    out->delta_u = du;
    out->delta_v = dv;
    out->delta_uv = duv;
    out->synergy = duv - (du + dv);
    out->ko_reached = kr;
  }

  free(undo.items);
  free(local_edges);
  free(d_buf);
  free(act_src);
  bpath_workspace_destroy(ws);
  return NULL;
}

static int cmp_sl_pair_desc(const void *a, const void *b) {
  const bpath_bio_sl_pair *x = (const bpath_bio_sl_pair *)a;
  const bpath_bio_sl_pair *y = (const bpath_bio_sl_pair *)b;
  if (fabs(x->synergy - y->synergy) > 1e-12)
    return (x->synergy > y->synergy) ? -1 : 1;
  if (fabs(x->delta_uv - y->delta_uv) > 1e-12)
    return (x->delta_uv > y->delta_uv) ? -1 : 1;
  if (x->u != y->u)
    return (x->u < y->u) ? -1 : 1;
  return (x->v < y->v) ? -1 : (x->v > y->v ? 1 : 0);
}

bpath_bio_status bpath_bio_synthetic_lethality(
    const bpath_bio_graph *g, const node_t *sources, node_t len_sources,
    const node_t *effectors, node_t len_effectors, const node_t *candidates,
    node_t len_cand, double min_confidence, double unreached_penalty,
    uint32_t num_threads, bpath_bio_ko_score *single_out,
    bpath_bio_sl_pair *pairs_out, size_t *num_pairs_out) {
  if (!g || !sources || !effectors || !candidates || !pairs_out ||
      !num_pairs_out)
    return BPATH_BIO_ERR_NULL_ARG;
  if (len_cand < 2u) {
    *num_pairs_out = 0;
    return BPATH_BIO_ERR_EMPTY;
  }

  bpath_bio_ko_score *singles =
      single_out ? single_out
                 : (bpath_bio_ko_score *)malloc(sizeof(bpath_bio_ko_score) *
                                                (size_t)len_cand);
  if (!singles)
    return BPATH_BIO_ERR_ALLOC;

  bpath_bio_status st = bpath_bio_screen_knockouts(
      g, sources, len_sources, effectors, len_effectors, candidates, len_cand,
      min_confidence, unreached_penalty, num_threads, singles);
  if (st != BPATH_BIO_OK) {
    if (!single_out)
      free(singles);
    return st;
  }

  double conf_budget = (min_confidence > 0.0) ? -log(min_confidence) : 0.0;
  size_t total_pairs = ((size_t)len_cand * ((size_t)len_cand - 1u)) / 2u;
  size_t *pi = (size_t *)malloc(sizeof(size_t) * total_pairs);
  size_t *pj = (size_t *)malloc(sizeof(size_t) * total_pairs);
  if (!pi || !pj) {
    free(pi);
    free(pj);
    if (!single_out)
      free(singles);
    return BPATH_BIO_ERR_ALLOC;
  }
  size_t idx = 0;
  for (size_t i = 0; i < (size_t)len_cand; i++) {
    for (size_t j = i + 1u; j < (size_t)len_cand; j++) {
      pi[idx] = i;
      pj[idx] = j;
      idx++;
    }
  }

  uint32_t nt = resolve_threads(num_threads, total_pairs);
  pthread_t *threads = (pthread_t *)malloc(sizeof(pthread_t) * nt);
  sl_worker_ctx *ctxs = (sl_worker_ctx *)malloc(sizeof(sl_worker_ctx) * nt);
  if (!threads || !ctxs) {
    free(pi);
    free(pj);
    free(threads);
    free(ctxs);
    if (!single_out)
      free(singles);
    return BPATH_BIO_ERR_ALLOC;
  }

  size_t chunk = total_pairs / nt;
  size_t rem = total_pairs % nt;
  size_t cur = 0;
  for (uint32_t t = 0; t < nt; t++) {
    size_t len = chunk + (t < rem ? 1u : 0u);
    ctxs[t].g = g;
    ctxs[t].sources = sources;
    ctxs[t].len_sources = len_sources;
    ctxs[t].effectors = effectors;
    ctxs[t].len_effectors = len_effectors;
    ctxs[t].candidates = candidates;
    ctxs[t].singles = singles;
    ctxs[t].conf_budget = conf_budget;
    ctxs[t].unreached_penalty = unreached_penalty;
    ctxs[t].base_dist = singles[0].base_dist;
    ctxs[t].start_pair = cur;
    ctxs[t].end_pair = cur + len;
    ctxs[t].pair_i = pi;
    ctxs[t].pair_j = pj;
    ctxs[t].out_pairs = pairs_out;
    ctxs[t].status = BPATH_BIO_OK;
    cur += len;
    pthread_create(&threads[t], NULL, sl_worker, &ctxs[t]);
  }
  for (uint32_t t = 0; t < nt; t++) {
    pthread_join(threads[t], NULL);
    if (ctxs[t].status != BPATH_BIO_OK && st == BPATH_BIO_OK)
      st = ctxs[t].status;
  }
  free(pi);
  free(pj);
  free(threads);
  free(ctxs);
  if (!single_out)
    free(singles);
  if (st != BPATH_BIO_OK)
    return st;

  qsort(pairs_out, total_pairs, sizeof(bpath_bio_sl_pair), cmp_sl_pair_desc);
  *num_pairs_out = total_pairs;
  return BPATH_BIO_OK;
}

// ---------------------------------------------------------------------------
// 3. Exact Parallel Brandes Betweenness Centrality via bpath_query_sparse_ws
// ---------------------------------------------------------------------------

typedef struct {
  const bpath_bio_graph *g;
  const node_t *sources; // NULL -> [start_idx, end_idx)
  node_t start_idx;
  node_t end_idx;
  double budget;
  double *local_bc;
  bpath_bio_status status;
} bc_worker_ctx;

static void *bc_worker(void *arg) {
  bc_worker_ctx *c = (bc_worker_ctx *)arg;
  const node_t n = c->g->csr.n;
  bpath_workspace *ws = bpath_workspace_create();
  bpath_entry *settled = (bpath_entry *)malloc(sizeof(bpath_entry) * (size_t)n);
  weight_t *dist = (weight_t *)malloc(sizeof(weight_t) * (size_t)n);
  uint32_t *stamp = (uint32_t *)calloc((size_t)n, sizeof(uint32_t));
  node_t *rank = (node_t *)malloc(sizeof(node_t) * (size_t)n);
  double *sigma = (double *)malloc(sizeof(double) * (size_t)n);
  double *delta = (double *)malloc(sizeof(double) * (size_t)n);
  c->local_bc = (double *)calloc((size_t)n, sizeof(double));

  if (!ws || !settled || !dist || !stamp || !rank || !sigma || !delta ||
      !c->local_bc) {
    c->status = BPATH_BIO_ERR_ALLOC;
    free(settled);
    free(dist);
    free(stamp);
    free(rank);
    free(sigma);
    free(delta);
    free(c->local_bc);
    c->local_bc = NULL;
    if (ws)
      bpath_workspace_destroy(ws);
    return NULL;
  }

  bpath_opts bopts = bpath_opts_default();
  bopts.budget =
      (c->budget > 0.0) ? (weight_t)c->budget : BPATH_UNBOUNDED;

  uint32_t gen = 0;
  c->status = BPATH_BIO_OK;
  for (node_t idx = c->start_idx; idx < c->end_idx; idx++) {
    node_t s = c->sources ? c->sources[idx] : idx;
    node_t count = 0;
    bpath_status bst = bpath_query_sparse_ws(ws, &c->g->csr, &s, NULL, 1u,
                                             &bopts, settled, n, &count, NULL);
    if (bst != BPATH_OK) {
      c->status = BPATH_BIO_ERR_ENGINE;
      break;
    }

    gen++;
    if (gen == 0) {
      memset(stamp, 0, sizeof(uint32_t) * (size_t)n);
      gen = 1u;
    }

    // settled[0..count) is in exact monotone non-decreasing distance order.
    for (node_t i = 0; i < count; i++) {
      node_t v = settled[i].v;
      stamp[v] = gen;
      dist[v] = settled[i].d;
      rank[v] = i;
      sigma[v] = 0.0;
      delta[v] = 0.0;
    }
    sigma[s] = 1.0;

    // Forward DAG shortest-path count pass
    for (node_t i = 0; i < count; i++) {
      node_t u = settled[i].v;
      double du = (double)settled[i].d;
      double su = sigma[u];
      for (node_t e = c->g->csr.offset[u]; e < c->g->csr.offset[u + 1]; e++) {
        node_t w = c->g->csr.edges[e].v;
        if (stamp[w] != gen || rank[w] <= i)
          continue;
        double dw = (double)dist[w];
        double nd = du + (double)c->g->csr.edges[e].w;
        if (fabs(nd - dw) <= 1e-9 * (1.0 + dw))
          sigma[w] += su;
      }
    }

    // Backward Brandes dependency accumulation pass
    for (node_t ri = count; ri > 0; ri--) {
      node_t i = ri - 1u;
      node_t u = settled[i].v;
      double du = (double)settled[i].d;
      double su = sigma[u];
      double dep = 0.0;
      for (node_t e = c->g->csr.offset[u]; e < c->g->csr.offset[u + 1]; e++) {
        node_t w = c->g->csr.edges[e].v;
        if (stamp[w] != gen || rank[w] <= i)
          continue;
        double dw = (double)dist[w];
        double nd = du + (double)c->g->csr.edges[e].w;
        if (fabs(nd - dw) <= 1e-9 * (1.0 + dw) && sigma[w] > 0.0)
          dep += (su / sigma[w]) * (1.0 + delta[w]);
      }
      delta[u] = dep;
      if (u != s)
        c->local_bc[u] += dep;
    }
  }

  free(settled);
  free(dist);
  free(stamp);
  free(rank);
  free(sigma);
  free(delta);
  bpath_workspace_destroy(ws);
  return NULL;
}

bpath_bio_status bpath_bio_betweenness(const bpath_bio_graph *g,
                                       const node_t *sources, node_t len_src,
                                       double min_confidence, int undirected,
                                       uint32_t num_threads,
                                       double *centrality_out) {
  if (!g || !centrality_out)
    return BPATH_BIO_ERR_NULL_ARG;
  if (g->csr.n == 0)
    return BPATH_BIO_ERR_EMPTY;

  node_t total_src = sources ? len_src : g->csr.n;
  if (total_src == 0)
    return BPATH_BIO_ERR_EMPTY;
  if (sources) {
    for (node_t i = 0; i < total_src; i++)
      if (sources[i] >= g->csr.n)
        return BPATH_BIO_ERR_BAD_NODE;
  }

  double budget = 0.0;
  if (min_confidence > 0.0) {
    if (min_confidence > 1.0)
      return BPATH_BIO_ERR_BAD_PROB;
    budget = -log(min_confidence);
  }

  uint32_t nt = resolve_threads(num_threads, total_src);
  pthread_t *threads = (pthread_t *)malloc(sizeof(pthread_t) * nt);
  bc_worker_ctx *ctxs = (bc_worker_ctx *)malloc(sizeof(bc_worker_ctx) * nt);
  if (!threads || !ctxs) {
    free(threads);
    free(ctxs);
    return BPATH_BIO_ERR_ALLOC;
  }

  node_t chunk = total_src / nt;
  node_t rem = total_src % nt;
  node_t cur = 0;
  for (uint32_t t = 0; t < nt; t++) {
    node_t len = chunk + (t < rem ? 1u : 0u);
    ctxs[t].g = g;
    ctxs[t].sources = sources;
    ctxs[t].start_idx = cur;
    ctxs[t].end_idx = cur + len;
    ctxs[t].budget = budget;
    ctxs[t].local_bc = NULL;
    ctxs[t].status = BPATH_BIO_OK;
    cur += len;
    pthread_create(&threads[t], NULL, bc_worker, &ctxs[t]);
  }

  bpath_bio_status st = BPATH_BIO_OK;
  for (node_t i = 0; i < g->csr.n; i++)
    centrality_out[i] = 0.0;

  for (uint32_t t = 0; t < nt; t++) {
    pthread_join(threads[t], NULL);
    if (ctxs[t].status != BPATH_BIO_OK && st == BPATH_BIO_OK)
      st = ctxs[t].status;
    if (ctxs[t].local_bc) {
      for (node_t i = 0; i < g->csr.n; i++)
        centrality_out[i] += ctxs[t].local_bc[i];
      free(ctxs[t].local_bc);
    }
  }
  free(threads);
  free(ctxs);

  if (st == BPATH_BIO_OK && undirected) {
    for (node_t i = 0; i < g->csr.n; i++)
      centrality_out[i] *= 0.5;
  }
  return st;
}
