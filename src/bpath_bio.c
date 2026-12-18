#define _POSIX_C_SOURCE 200809L

#include "bpath_bio.h"

#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#ifdef BPATH_WEIGHT_FLOAT
#define BPATH_BIO_BLOCK_W ((weight_t)1e6f)
#define BPATH_BIO_BLOCK_BUDGET ((weight_t)5e5f)
#else
#define BPATH_BIO_BLOCK_W ((weight_t)1e12)
#define BPATH_BIO_BLOCK_BUDGET ((weight_t)5e11)
#endif

#define BPATH_BIO_MAGIC "BPBIO001"
#define BPATH_BIO_HEADER_BYTES 24u
#define BPATH_BIO_BC_WAVE_BYTES ((size_t)32u * 1024u * 1024u)

const char *bpath_bio_status_str(bpath_bio_status st) {
  switch (st) {
  case BPATH_BIO_OK:
    return "OK";
  case BPATH_BIO_ERR_NULL_ARG:
    return "NULL argument";
  case BPATH_BIO_ERR_EMPTY:
    return "empty graph or input set";
  case BPATH_BIO_ERR_BAD_PROB:
    return "invalid probability or zero-weight edge";
  case BPATH_BIO_ERR_BAD_NODE:
    return "node index out of range";
  case BPATH_BIO_ERR_ALLOC:
    return "memory allocation failed";
  case BPATH_BIO_ERR_ENGINE:
    return "underlying bpath engine error";
  case BPATH_BIO_ERR_IO:
    return "file I/O or format error";
  case BPATH_BIO_ERR_TRUNCATED:
    return "output buffer too small (truncated)";
  case BPATH_BIO_ERR_THREAD:
    return "thread creation failed";
  case BPATH_BIO_ERR_DUPLICATE:
    return "duplicate node ID in input set";
  case BPATH_BIO_ERR_OVERFLOW:
    return "integer or size overflow";
  case BPATH_BIO_ERR_BAD_OPT:
    return "invalid option or non-finite numeric parameter";
  }
  return "unknown status";
}

const char *bpath_bio_detected_kernel_str(void) {
  return bpath_kernel_str(bpath_detected_kernel());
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

// Validate node set: all IDs < n and no duplicates.
static bpath_bio_status validate_node_set(const node_t *arr, node_t len,
                                          node_t n) {
  for (node_t i = 0; i < len; i++) {
    if (arr[i] >= n)
      return BPATH_BIO_ERR_BAD_NODE;
  }
  if (len > n)
    return BPATH_BIO_ERR_DUPLICATE;
  if (len <= 64u) {
    for (node_t i = 0; i < len; i++) {
      for (node_t j = i + 1u; j < len; j++) {
        if (arr[i] == arr[j])
          return BPATH_BIO_ERR_DUPLICATE;
      }
    }
    return BPATH_BIO_OK;
  }
  uint8_t *seen = (uint8_t *)calloc((size_t)n, sizeof(uint8_t));
  if (!seen)
    return BPATH_BIO_ERR_ALLOC;
  bpath_bio_status st = BPATH_BIO_OK;
  for (node_t i = 0; i < len; i++) {
    if (seen[arr[i]]) {
      st = BPATH_BIO_ERR_DUPLICATE;
      break;
    }
    seen[arr[i]] = 1u;
  }
  free(seen);
  return st;
}

static bpath_bio_status parse_min_confidence(double min_confidence,
                                             int *has_budget_out,
                                             double *budget_out) {
  if (isnan(min_confidence) || min_confidence < 0.0 || min_confidence > 1.0)
    return BPATH_BIO_ERR_BAD_PROB;
  if (min_confidence == 0.0) {
    *has_budget_out = 0;
    *budget_out = 0.0;
  } else {
    *has_budget_out = 1;
    *budget_out = (min_confidence >= 1.0) ? 0.0 : -log(min_confidence);
  }
  return BPATH_BIO_OK;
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

// FNV-1a 64-bit hash for symbol table lookup.
static uint64_t fnv1a_str(const char *s) {
  uint64_t h = 14695981039346656037ULL;
  for (const unsigned char *p = (const unsigned char *)s; *p; p++) {
    h ^= (uint64_t)(*p);
    h *= 1099511628211ULL;
  }
  return h;
}

static bpath_bio_status build_name_hash_table(bpath_bio_graph *g) {
  if (!g->names || g->csr.n == 0)
    return BPATH_BIO_OK;
  size_t cap = 16u;
  size_t target = (size_t)g->csr.n;
  if (target > SIZE_MAX / 4u)
    return BPATH_BIO_ERR_OVERFLOW;
  target *= 2u;
  while (cap < target) {
    if (cap > SIZE_MAX / 2u)
      return BPATH_BIO_ERR_OVERFLOW;
    cap <<= 1;
  }
  if (cap > SIZE_MAX / sizeof(node_t))
    return BPATH_BIO_ERR_OVERFLOW;

  node_t *ht = (node_t *)malloc(sizeof(node_t) * cap);
  if (!ht)
    return BPATH_BIO_ERR_ALLOC;
  for (size_t i = 0; i < cap; i++)
    ht[i] = NODE_MAX;

  size_t mask = cap - 1u;
  for (node_t i = 0; i < g->csr.n; i++) {
    if (!g->names[i])
      continue;
    size_t slot = (size_t)(fnv1a_str(g->names[i]) & (uint64_t)mask);
    while (ht[slot] != NODE_MAX) {
      if (strcmp(g->names[ht[slot]], g->names[i]) == 0)
        break; // keep first ID for duplicate symbol names
      slot = (slot + 1u) & mask;
    }
    if (ht[slot] == NODE_MAX)
      ht[slot] = i;
  }

  g->name_ht = ht;
  g->name_ht_mask = mask;
  return BPATH_BIO_OK;
}

// ---------------------------------------------------------------------------
// Portable little-endian decoding helpers
// ---------------------------------------------------------------------------

static inline uint16_t decode_u16_le(const uint8_t *p) {
  return (uint16_t)((uint16_t)p[0] | ((uint16_t)p[1] << 8));
}

static inline uint32_t decode_u32_le(const uint8_t *p) {
  return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) |
         ((uint32_t)p[3] << 24);
}

static inline uint64_t decode_u64_le(const uint8_t *p) {
  return (uint64_t)p[0] | ((uint64_t)p[1] << 8) | ((uint64_t)p[2] << 16) |
         ((uint64_t)p[3] << 24) | ((uint64_t)p[4] << 32) |
         ((uint64_t)p[5] << 40) | ((uint64_t)p[6] << 48) |
         ((uint64_t)p[7] << 56);
}

static inline double decode_f64_le(const uint8_t *p) {
  uint64_t bits = decode_u64_le(p);
  double val = 0.0;
  memcpy(&val, &bits, sizeof(val));
  return val;
}

// ---------------------------------------------------------------------------
// Graph construction, degree binning, compact representation, binary loader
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
  size_t n_sz = (size_t)n;
  size_t max_n = SIZE_MAX / sizeof(node_t) - 1u;
  if (n_sz >= max_n)
    return BPATH_BIO_ERR_OVERFLOW;

  if (undirected && num_edges > SIZE_MAX / 2u)
    return BPATH_BIO_ERR_OVERFLOW;
  size_t raw_cap = undirected ? (num_edges * 2u) : num_edges;
  if (raw_cap > SIZE_MAX / sizeof(raw_arc))
    return BPATH_BIO_ERR_OVERFLOW;

  raw_arc *arcs = NULL;
  size_t raw_len = 0;
  if (num_edges > 0) {
    arcs = (raw_arc *)malloc(sizeof(raw_arc) * raw_cap);
    if (!arcs)
      return BPATH_BIO_ERR_ALLOC;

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

  if (uniq > (size_t)NODE_MAX || uniq > SIZE_MAX / sizeof(Edge)) {
    free(arcs);
    return BPATH_BIO_ERR_OVERFLOW;
  }

  out->is_undirected = undirected ? 1u : 0u;
  out->csr.n = n;
  out->csr.m = (node_t)uniq;
  out->csr.offset = (node_t *)calloc((size_t)n + 1u, sizeof(node_t));
  out->csr.edges = (Edge *)malloc(sizeof(Edge) * (uniq > 0 ? uniq : 1u));
  out->rev_offset = (node_t *)calloc((size_t)n + 1u, sizeof(node_t));
  out->rev_edge_idx = (node_t *)malloc(sizeof(node_t) * (uniq > 0 ? uniq : 1u));
  out->degree = (uint32_t *)calloc((size_t)n, sizeof(uint32_t));
  if (!undirected) {
    out->rev_csr.edges = (Edge *)malloc(sizeof(Edge) * (uniq > 0 ? uniq : 1u));
  }
  if (!out->csr.offset || !out->csr.edges || !out->rev_offset ||
      !out->rev_edge_idx || !out->degree ||
      (!undirected && !out->rev_csr.edges)) {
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
  uint8_t has_zero = 0u;
  for (size_t i = 0; i < uniq; i++) {
    out->csr.edges[i].v = arcs[i].v;
    out->csr.edges[i].w = arcs[i].w;
    if (arcs[i].w <= (weight_t)0.0)
      has_zero = 1u;
    sum_w += (double)arcs[i].w;
    node_t dst = arcs[i].v;
    node_t rpos = rev_cur[dst]++;
    out->rev_edge_idx[rpos] = (node_t)i;
    if (!undirected) {
      out->rev_csr.edges[rpos].v = arcs[i].u;
      out->rev_csr.edges[rpos].w = arcs[i].w;
    }
  }
  out->has_zero_weight = has_zero;
  out->csr.mean_weight = (uniq > 0) ? (weight_t)(sum_w / (double)uniq) : 0.0;
  if (!undirected) {
    out->rev_csr.n = n;
    out->rev_csr.m = (node_t)uniq;
    out->rev_csr.offset = out->rev_offset;
    out->rev_csr.mean_weight = out->csr.mean_weight;
  }
  free(rev_cur);
  free(arcs);

  // Build 8 B/arc float32 SWAR compact CSR when n, m fit in u32.
  uint64_t n64 = (uint64_t)n;
  uint64_t m64 = (uint64_t)uniq;
  uint64_t u32_lim = (uint64_t)UINT32_MAX;
  if (n64 < u32_lim && m64 <= u32_lim) {
    if (bpath_compact_graph_from_csr(&out->csr, &out->compact_csr) !=
        BPATH_OK) {
      bpath_bio_graph_free(out);
      return BPATH_BIO_ERR_ENGINE;
    }
    if (!undirected) {
      if (bpath_compact_graph_from_csr(&out->rev_csr, &out->compact_rev_csr) !=
          BPATH_OK) {
        bpath_bio_graph_free(out);
        return BPATH_BIO_ERR_ENGINE;
      }
    }
    out->has_compact = 1u;
  }

  bpath_bio_status st = build_degree_bins(out);
  if (st != BPATH_BIO_OK) {
    bpath_bio_graph_free(out);
    return st;
  }
  return BPATH_BIO_OK;
}

bpath_bio_status bpath_bio_graph_load_mem(const uint8_t *data, size_t size,
                                          bpath_bio_graph *out) {
  if (!data || !out)
    return BPATH_BIO_ERR_NULL_ARG;
  memset(out, 0, sizeof(*out));
  if (size < BPATH_BIO_HEADER_BYTES)
    return BPATH_BIO_ERR_IO;
  if (memcmp(data, BPATH_BIO_MAGIC, 8) != 0)
    return BPATH_BIO_ERR_IO;

  uint32_t n32 = decode_u32_le(data + 8);
  uint64_t m64 = decode_u64_le(data + 12);
  uint32_t flags = decode_u32_le(data + 20);
  if ((flags & ~3u) != 0u)
    return BPATH_BIO_ERR_IO;
  if (n32 == 0)
    return BPATH_BIO_ERR_EMPTY;

  size_t rem = size - BPATH_BIO_HEADER_BYTES;
  if (m64 > (uint64_t)(rem / 16u))
    return BPATH_BIO_ERR_IO;
  // Prevent OOM bombs from tiny nameless headers claiming billions of isolated
  // vertices (named graphs already require >= 2 bytes per vertex below).
  if ((flags & 1u) == 0u && (uint64_t)n32 > (m64 * 2u) + 65536u)
    return BPATH_BIO_ERR_IO;
  size_t m = (size_t)m64;
  if (m > SIZE_MAX / sizeof(double) || m > SIZE_MAX / sizeof(node_t))
    return BPATH_BIO_ERR_OVERFLOW;

  int undirected = (flags & 2u) ? 1 : 0;
  if (undirected && m > SIZE_MAX / 2u)
    return BPATH_BIO_ERR_OVERFLOW;

  size_t pos = BPATH_BIO_HEADER_BYTES;
  node_t *un = NULL;
  node_t *vn = NULL;
  double *probs = NULL;
  if (m > 0) {
    un = (node_t *)malloc(sizeof(node_t) * m);
    vn = (node_t *)malloc(sizeof(node_t) * m);
    probs = (double *)malloc(sizeof(double) * m);
    if (!un || !vn || !probs) {
      free(un);
      free(vn);
      free(probs);
      return BPATH_BIO_ERR_ALLOC;
    }
    const uint8_t *pu = data + pos;
    const uint8_t *pv = pu + (m * 4u);
    const uint8_t *pp = pv + (m * 4u);
    for (size_t i = 0; i < m; i++) {
      un[i] = (node_t)decode_u32_le(pu + i * 4u);
      vn[i] = (node_t)decode_u32_le(pv + i * 4u);
      probs[i] = decode_f64_le(pp + i * 8u);
    }
    pos += m * 16u;
  }

  if (flags & 1u) {
    size_t scan = pos;
    if ((uint64_t)(size - scan) < (uint64_t)n32 * 2u) {
      free(un);
      free(vn);
      free(probs);
      return BPATH_BIO_ERR_IO;
    }
    for (uint32_t i = 0; i < n32; i++) {
      if (size - scan < 2u) {
        free(un);
        free(vn);
        free(probs);
        return BPATH_BIO_ERR_IO;
      }
      uint16_t slen = decode_u16_le(data + scan);
      scan += 2u;
      if (size - scan < (size_t)slen) {
        free(un);
        free(vn);
        free(probs);
        return BPATH_BIO_ERR_IO;
      }
      if (slen > 0 && memchr(data + scan, '\0', slen) != NULL) {
        free(un);
        free(vn);
        free(probs);
        return BPATH_BIO_ERR_IO;
      }
      scan += (size_t)slen;
    }
    if (scan != size) {
      free(un);
      free(vn);
      free(probs);
      return BPATH_BIO_ERR_IO;
    }
  } else if (pos != size) {
    free(un);
    free(vn);
    free(probs);
    return BPATH_BIO_ERR_IO;
  }

  bpath_bio_status st =
      bpath_bio_graph_build((node_t)n32, un, vn, probs, m, undirected, out);
  free(un);
  free(vn);
  free(probs);
  if (st != BPATH_BIO_OK)
    return st;

  if (flags & 1u) {
    out->names = (char **)calloc((size_t)n32, sizeof(char *));
    if (!out->names) {
      bpath_bio_graph_free(out);
      return BPATH_BIO_ERR_ALLOC;
    }
    for (uint32_t i = 0; i < n32; i++) {
      uint16_t slen = decode_u16_le(data + pos);
      pos += 2u;
      out->names[i] = (char *)malloc((size_t)slen + 1u);
      if (!out->names[i]) {
        bpath_bio_graph_free(out);
        return BPATH_BIO_ERR_ALLOC;
      }
      if (slen > 0)
        memcpy(out->names[i], data + pos, slen);
      out->names[i][slen] = '\0';
      pos += (size_t)slen;
    }
    st = build_name_hash_table(out);
    if (st != BPATH_BIO_OK) {
      bpath_bio_graph_free(out);
      return st;
    }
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

  struct stat fst;
  if (fstat(fileno(f), &fst) != 0 || !S_ISREG(fst.st_mode) ||
      fst.st_size < (off_t)BPATH_BIO_HEADER_BYTES) {
    fclose(f);
    return BPATH_BIO_ERR_IO;
  }
  uint64_t fsz64 = (uint64_t)fst.st_size;
  uint64_t max_sz64 = (uint64_t)SIZE_MAX;
  if (fsz64 > max_sz64) {
    fclose(f);
    return BPATH_BIO_ERR_OVERFLOW;
  }
  size_t fsz = (size_t)fsz64;
  uint8_t *buf = (uint8_t *)malloc(fsz);
  if (!buf) {
    fclose(f);
    return BPATH_BIO_ERR_ALLOC;
  }
  size_t nread = fread(buf, 1, fsz, f);
  fclose(f);
  if (nread != fsz) {
    free(buf);
    return BPATH_BIO_ERR_IO;
  }

  bpath_bio_status st = bpath_bio_graph_load_mem(buf, fsz, out);
  free(buf);
  return st;
}

node_t bpath_bio_find_node(const bpath_bio_graph *g, const char *symbol) {
  if (!g || !g->names || !symbol)
    return NODE_MAX;
  if (g->name_ht && g->name_ht_mask > 0) {
    size_t slot = (size_t)(fnv1a_str(symbol) & (uint64_t)g->name_ht_mask);
    while (g->name_ht[slot] != NODE_MAX) {
      node_t id = g->name_ht[slot];
      if (g->names[id] && strcmp(g->names[id], symbol) == 0)
        return id;
      slot = (slot + 1u) & g->name_ht_mask;
    }
    return NODE_MAX;
  }
  for (node_t i = 0; i < g->csr.n; i++) {
    if (g->names[i] && strcmp(g->names[i], symbol) == 0)
      return i;
  }
  return NODE_MAX;
}

size_t bpath_bio_graph_csr_bytes(const bpath_bio_graph *g) {
  if (!g || g->csr.n == 0)
    return 0u;
  return ((size_t)g->csr.n + 1u) * sizeof(node_t) +
         (size_t)g->csr.m * sizeof(Edge);
}

size_t bpath_bio_graph_compact_bytes(const bpath_bio_graph *g) {
  if (!g || !g->has_compact)
    return 0u;
  return bpath_compact_graph_memory_bytes(&g->compact_csr);
}

void bpath_bio_graph_free(bpath_bio_graph *g) {
  if (!g)
    return;
  bpath_compact_graph_free(&g->compact_csr);
  bpath_compact_graph_free(&g->compact_rev_csr);
  free(g->csr.offset);
  free(g->csr.edges);
  // rev_csr.offset aliases rev_offset when directed; only free rev_csr.edges.
  free(g->rev_csr.edges);
  free(g->rev_offset);
  free(g->rev_edge_idx);
  free(g->degree);
  free(g->bin_of);
  free(g->bin_offset);
  free(g->bin_nodes);
  free(g->name_ht);
  if (g->names) {
    for (node_t i = 0; i < g->csr.n; i++)
      free(g->names[i]);
    free((void *)g->names);
  }
  memset(g, 0, sizeof(*g));
}

// ---------------------------------------------------------------------------
// Internal helpers: degree-matched sampling & proximity evaluation (f64 + f32)
// ---------------------------------------------------------------------------

static int sample_degree_matched(const bpath_bio_graph *g,
                                 const node_t *orig_set, node_t len,
                                 uint64_t *rng, uint8_t *used,
                                 node_t *out_set) {
  if (len > g->csr.n)
    return 0;
  for (node_t i = 0; i < len; i++) {
    uint32_t b = g->bin_of[orig_set[i]];
    node_t lo = g->bin_offset[b];
    node_t hi = g->bin_offset[b + 1];
    node_t sz = hi - lo;
    node_t pick = NODE_MAX;

    for (uint32_t attempt = 0; attempt < 32u; attempt++) {
      node_t cand = g->bin_nodes[lo + (node_t)rand_below64(rng, sz)];
      if (!used[cand]) {
        pick = cand;
        break;
      }
    }
    if (pick == NODE_MAX) {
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
    if (pick == NODE_MAX) {
      for (node_t k = 0; k < i; k++)
        used[out_set[k]] = 0u;
      return 0;
    }
    used[pick] = 1u;
    out_set[i] = pick;
  }
  for (node_t i = 0; i < len; i++)
    used[out_set[i]] = 0u;
  return 1;
}

static bpath_bio_status eval_proximity_once(
    bpath_workspace *ws, const bpath_bio_graph *g, const node_t *targets,
    const weight_t *target_potentials, node_t len_targets,
    const node_t *disease, node_t len_disease, int has_budget, double budget,
    double unreached_penalty, uint32_t flags, bpath_bio_proximity_mode mode,
    weight_t *d_buf, node_t *root_buf, double *dc_out, node_t *reached_out,
    weight_t *closest_dist_out, node_t *closest_match_out) {
  bpath_opts bopts = bpath_opts_default();
  bopts.budget = has_budget ? (weight_t)budget : BPATH_UNBOUNDED;
  bopts.flags = flags;

  if (mode == BPATH_BIO_DC_GUNEY) {
    const CSRGraph *solve_csr = g->is_undirected ? &g->csr : &g->rev_csr;
    bpath_status st = bpath_solve_ws(ws, solve_csr, disease, NULL, len_disease,
                                     &bopts, d_buf, NULL, root_buf, NULL);
    if (st != BPATH_OK)
      return BPATH_BIO_ERR_ENGINE;

    double sum = 0.0;
    node_t reached = 0;
    for (node_t i = 0; i < len_targets; i++) {
      node_t t = targets[i];
      weight_t dv = d_buf[t];
      if (dv < WEIGHT_MAX && (!has_budget || dv <= bopts.budget)) {
        weight_t pot = target_potentials ? target_potentials[i] : (weight_t)0.0;
        weight_t eff = dv + pot;
        sum += (double)eff;
        reached++;
        if (closest_dist_out)
          closest_dist_out[i] = eff;
        if (closest_match_out && root_buf)
          closest_match_out[i] = root_buf[t];
      } else {
        sum += unreached_penalty;
        if (closest_dist_out)
          closest_dist_out[i] = WEIGHT_MAX;
        if (closest_match_out)
          closest_match_out[i] = NODE_MAX;
      }
    }
    *dc_out = sum / (double)len_targets;
    if (reached_out)
      *reached_out = reached;
    return BPATH_BIO_OK;
  }

  bpath_status st =
      bpath_solve_ws(ws, &g->csr, targets, target_potentials, len_targets,
                     &bopts, d_buf, NULL, root_buf, NULL);
  if (st != BPATH_OK)
    return BPATH_BIO_ERR_ENGINE;

  double sum = 0.0;
  node_t reached = 0;
  for (node_t i = 0; i < len_disease; i++) {
    node_t s = disease[i];
    weight_t dv = d_buf[s];
    if (dv < WEIGHT_MAX && (!has_budget || dv <= bopts.budget)) {
      sum += (double)dv;
      reached++;
      if (closest_dist_out)
        closest_dist_out[i] = dv;
      if (closest_match_out && root_buf)
        closest_match_out[i] = root_buf[s];
    } else {
      sum += unreached_penalty;
      if (closest_dist_out)
        closest_dist_out[i] = WEIGHT_MAX;
      if (closest_match_out)
        closest_match_out[i] = NODE_MAX;
    }
  }
  *dc_out = sum / (double)len_disease;
  if (reached_out)
    *reached_out = reached;
  return BPATH_BIO_OK;
}

static bpath_bio_status eval_proximity_compact_once(
    bpath_compact_workspace *cws, const bpath_bio_graph *g,
    const node_t *targets, const weight_t *target_potentials,
    node_t len_targets, const node_t *disease, node_t len_disease,
    int has_budget, double budget, double unreached_penalty,
    bpath_bio_proximity_mode mode, uint32_t *seeds_u32, float *d_f32,
    double *dc_out, node_t *reached_out, weight_t *closest_dist_out) {
  float fb = has_budget ? (float)budget : (float)INFINITY;

  if (mode == BPATH_BIO_DC_GUNEY) {
    const bpath_compact_graph *cg =
        g->is_undirected ? &g->compact_csr : &g->compact_rev_csr;
    for (node_t i = 0; i < len_disease; i++)
      seeds_u32[i] = (uint32_t)disease[i];
    bpath_status st = bpath_solve_compact(cws, cg, seeds_u32,
                                          (uint32_t)len_disease, d_f32, NULL,
                                          NULL);
    if (st != BPATH_OK)
      return BPATH_BIO_ERR_ENGINE;

    double sum = 0.0;
    node_t reached = 0;
    for (node_t i = 0; i < len_targets; i++) {
      float dv = d_f32[targets[i]];
      if (isfinite(dv) && (!has_budget || dv <= fb)) {
        double pot = target_potentials ? (double)target_potentials[i] : 0.0;
        double eff = (double)dv + pot;
        sum += eff;
        reached++;
        if (closest_dist_out)
          closest_dist_out[i] = (weight_t)eff;
      } else {
        sum += unreached_penalty;
        if (closest_dist_out)
          closest_dist_out[i] = WEIGHT_MAX;
      }
    }
    *dc_out = sum / (double)len_targets;
    if (reached_out)
      *reached_out = reached;
    return BPATH_BIO_OK;
  }

  for (node_t i = 0; i < len_targets; i++)
    seeds_u32[i] = (uint32_t)targets[i];
  bpath_status st = bpath_solve_compact(cws, &g->compact_csr, seeds_u32,
                                        (uint32_t)len_targets, d_f32, NULL,
                                        NULL);
  if (st != BPATH_OK)
    return BPATH_BIO_ERR_ENGINE;

  double sum = 0.0;
  node_t reached = 0;
  for (node_t i = 0; i < len_disease; i++) {
    float dv = d_f32[disease[i]];
    if (isfinite(dv) && (!has_budget || dv <= fb)) {
      sum += (double)dv;
      reached++;
      if (closest_dist_out)
        closest_dist_out[i] = (weight_t)dv;
    } else {
      sum += unreached_penalty;
      if (closest_dist_out)
        closest_dist_out[i] = WEIGHT_MAX;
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
  int has_budget;
  double budget;
  double unreached_penalty;
  uint32_t flags;
  bpath_bio_proximity_mode mode;
  int use_compact_f32;
  uint64_t seed;
  uint32_t start_perm;
  uint32_t end_perm;
  double *null_vals;
  bpath_bio_status status;
} prox_worker_ctx;

static void *prox_worker(void *arg) {
  prox_worker_ctx *c = (prox_worker_ctx *)arg;
  uint8_t *used = (uint8_t *)calloc((size_t)c->g->csr.n, sizeof(uint8_t));
  node_t *rand_t = (node_t *)malloc(sizeof(node_t) * (size_t)c->len_targets);
  node_t *rand_d = (node_t *)malloc(sizeof(node_t) * (size_t)c->len_disease);
  if (!used || !rand_t || !rand_d) {
    c->status = BPATH_BIO_ERR_ALLOC;
    free(used);
    free(rand_t);
    free(rand_d);
    return NULL;
  }

  if (c->use_compact_f32) {
    bpath_compact_workspace *cws = bpath_compact_workspace_create();
    float *d_f32 = (float *)malloc(sizeof(float) * (size_t)c->g->csr.n);
    node_t max_seeds =
        (c->len_targets > c->len_disease) ? c->len_targets : c->len_disease;
    uint32_t *seeds_u32 =
        (uint32_t *)malloc(sizeof(uint32_t) * (size_t)max_seeds);
    if (!cws || !d_f32 || !seeds_u32) {
      c->status = BPATH_BIO_ERR_ALLOC;
      free(d_f32);
      free(seeds_u32);
      if (cws)
        bpath_compact_workspace_destroy(cws);
      free(used);
      free(rand_t);
      free(rand_d);
      return NULL;
    }

    c->status = BPATH_BIO_OK;
    for (uint32_t r = c->start_perm; r < c->end_perm; r++) {
      uint64_t rng = c->seed ^ ((uint64_t)(r + 1u) * 0x9E3779B97F4A7C15ULL);
      if (!sample_degree_matched(c->g, c->targets, c->len_targets, &rng, used,
                                 rand_t) ||
          !sample_degree_matched(c->g, c->disease, c->len_disease, &rng, used,
                                 rand_d)) {
        c->status = BPATH_BIO_ERR_BAD_NODE;
        break;
      }
      double dc = 0.0;
      bpath_bio_status st = eval_proximity_compact_once(
          cws, c->g, rand_t, c->target_potentials, c->len_targets, rand_d,
          c->len_disease, c->has_budget, c->budget, c->unreached_penalty,
          c->mode, seeds_u32, d_f32, &dc, NULL, NULL);
      if (st != BPATH_BIO_OK) {
        c->status = st;
        break;
      }
      c->null_vals[r] = dc;
    }

    free(d_f32);
    free(seeds_u32);
    bpath_compact_workspace_destroy(cws);
  } else {
    bpath_workspace *ws = bpath_workspace_create();
    weight_t *d_buf =
        (weight_t *)malloc(sizeof(weight_t) * (size_t)c->g->csr.n);
    if (!ws || !d_buf) {
      c->status = BPATH_BIO_ERR_ALLOC;
      free(d_buf);
      if (ws)
        bpath_workspace_destroy(ws);
      free(used);
      free(rand_t);
      free(rand_d);
      return NULL;
    }

    c->status = BPATH_BIO_OK;
    for (uint32_t r = c->start_perm; r < c->end_perm; r++) {
      uint64_t rng = c->seed ^ ((uint64_t)(r + 1u) * 0x9E3779B97F4A7C15ULL);
      if (!sample_degree_matched(c->g, c->targets, c->len_targets, &rng, used,
                                 rand_t) ||
          !sample_degree_matched(c->g, c->disease, c->len_disease, &rng, used,
                                 rand_d)) {
        c->status = BPATH_BIO_ERR_BAD_NODE;
        break;
      }
      double dc = 0.0;
      bpath_bio_status st = eval_proximity_once(
          ws, c->g, rand_t, c->target_potentials, c->len_targets, rand_d,
          c->len_disease, c->has_budget, c->budget, c->unreached_penalty,
          c->flags, c->mode, d_buf, NULL, &dc, NULL, NULL, NULL);
      if (st != BPATH_BIO_OK) {
        c->status = st;
        break;
      }
      c->null_vals[r] = dc;
    }

    free(d_buf);
    bpath_workspace_destroy(ws);
  }

  free(used);
  free(rand_t);
  free(rand_d);
  return NULL;
}

bpath_bio_status bpath_bio_proximity(
    const bpath_bio_graph *g, const node_t *targets,
    const weight_t *target_potentials, node_t len_targets,
    const node_t *disease, node_t len_disease,
    const bpath_bio_proximity_opts *opts_in,
    bpath_bio_proximity_result *res_out, weight_t *closest_dist_out,
    node_t *closest_match_out) {
  if (!g || !targets || !disease || !res_out)
    return BPATH_BIO_ERR_NULL_ARG;
  if (g->csr.n == 0 || len_targets == 0 || len_disease == 0)
    return BPATH_BIO_ERR_EMPTY;

  bpath_bio_status st = validate_node_set(targets, len_targets, g->csr.n);
  if (st != BPATH_BIO_OK)
    return st;
  st = validate_node_set(disease, len_disease, g->csr.n);
  if (st != BPATH_BIO_OK)
    return st;

  if (target_potentials) {
    for (node_t i = 0; i < len_targets; i++) {
      if (!isfinite((double)target_potentials[i]))
        return BPATH_BIO_ERR_BAD_OPT;
    }
  }

  bpath_bio_proximity_opts opts =
      opts_in ? *opts_in : bpath_bio_proximity_opts_default();
  if (opts.mode != BPATH_BIO_DC_GUNEY &&
      opts.mode != BPATH_BIO_DC_DISEASE_CENTRIC)
    return BPATH_BIO_ERR_BAD_OPT;
  if (!isfinite(opts.unreached_penalty))
    return BPATH_BIO_ERR_BAD_OPT;
  if (opts.use_compact_f32) {
    if (!g->has_compact)
      return BPATH_BIO_ERR_OVERFLOW;
    if (opts.mode == BPATH_BIO_DC_DISEASE_CENTRIC && target_potentials != NULL)
      return BPATH_BIO_ERR_BAD_OPT;
  }

  int has_budget = 0;
  double budget = 0.0;
  st = parse_min_confidence(opts.min_confidence, &has_budget, &budget);
  if (st != BPATH_BIO_OK)
    return st;

  double t0 = now_ms();
  memset(res_out, 0, sizeof(*res_out));
  node_t total_items =
      (opts.mode == BPATH_BIO_DC_GUNEY) ? len_targets : len_disease;
  res_out->total_count = total_items;
  res_out->total_disease = total_items;

  // 1. Observed exact proximity (single multi-source call)
  if (opts.use_compact_f32) {
    bpath_compact_workspace *cws = bpath_compact_workspace_create();
    float *d_f32 = (float *)malloc(sizeof(float) * (size_t)g->csr.n);
    node_t max_seeds =
        (len_targets > len_disease) ? len_targets : len_disease;
    uint32_t *seeds_u32 =
        (uint32_t *)malloc(sizeof(uint32_t) * (size_t)max_seeds);
    if (!cws || !d_f32 || !seeds_u32) {
      free(d_f32);
      free(seeds_u32);
      if (cws)
        bpath_compact_workspace_destroy(cws);
      return BPATH_BIO_ERR_ALLOC;
    }
    st = eval_proximity_compact_once(
        cws, g, targets, target_potentials, len_targets, disease, len_disease,
        has_budget, budget, opts.unreached_penalty, opts.mode, seeds_u32, d_f32,
        &res_out->d_c, &res_out->reached_count, closest_dist_out);
    free(d_f32);
    free(seeds_u32);
    bpath_compact_workspace_destroy(cws);
    if (st != BPATH_BIO_OK)
      return st;

    if (closest_match_out) {
      bpath_workspace *ws = bpath_workspace_create();
      weight_t *d_buf = (weight_t *)malloc(sizeof(weight_t) * (size_t)g->csr.n);
      node_t *root_buf = (node_t *)malloc(sizeof(node_t) * (size_t)g->csr.n);
      if (!ws || !d_buf || !root_buf) {
        free(d_buf);
        free(root_buf);
        if (ws)
          bpath_workspace_destroy(ws);
        return BPATH_BIO_ERR_ALLOC;
      }
      double dummy_dc = 0.0;
      st = eval_proximity_once(ws, g, targets, target_potentials, len_targets,
                               disease, len_disease, has_budget, budget,
                               opts.unreached_penalty, opts.bpath_flags,
                               opts.mode, d_buf, root_buf, &dummy_dc, NULL,
                               NULL, closest_match_out);
      free(d_buf);
      free(root_buf);
      bpath_workspace_destroy(ws);
      if (st != BPATH_BIO_OK)
        return st;
    }
  } else {
    bpath_workspace *ws = bpath_workspace_create();
    weight_t *d_buf = (weight_t *)malloc(sizeof(weight_t) * (size_t)g->csr.n);
    node_t *root_buf =
        closest_match_out ? (node_t *)malloc(sizeof(node_t) * (size_t)g->csr.n)
                          : NULL;
    if (!ws || !d_buf || (closest_match_out && !root_buf)) {
      free(d_buf);
      free(root_buf);
      if (ws)
        bpath_workspace_destroy(ws);
      return BPATH_BIO_ERR_ALLOC;
    }

    st = eval_proximity_once(ws, g, targets, target_potentials, len_targets,
                             disease, len_disease, has_budget, budget,
                             opts.unreached_penalty, opts.bpath_flags,
                             opts.mode, d_buf, root_buf, &res_out->d_c,
                             &res_out->reached_count, closest_dist_out,
                             closest_match_out);
    free(d_buf);
    free(root_buf);
    bpath_workspace_destroy(ws);
    if (st != BPATH_BIO_OK)
      return st;
  }
  res_out->reached_disease = res_out->reached_count;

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
      ctxs[t].has_budget = has_budget;
      ctxs[t].budget = budget;
      ctxs[t].unreached_penalty = opts.unreached_penalty;
      ctxs[t].flags = opts.bpath_flags;
      ctxs[t].mode = opts.mode;
      ctxs[t].use_compact_f32 = opts.use_compact_f32;
      ctxs[t].seed = opts.seed;
      ctxs[t].start_perm = cur;
      ctxs[t].end_perm = cur + len;
      ctxs[t].null_vals = null_vals;
      ctxs[t].status = BPATH_BIO_OK;
      cur += len;
    }

    if (nt == 1u) {
      prox_worker(&ctxs[0]);
      st = ctxs[0].status;
    } else {
      uint32_t created = 0;
      for (uint32_t t = 0; t < nt; t++) {
        if (pthread_create(&threads[t], NULL, prox_worker, &ctxs[t]) != 0) {
          st = BPATH_BIO_ERR_THREAD;
          break;
        }
        created++;
      }
      for (uint32_t t = 0; t < created; t++) {
        pthread_join(threads[t], NULL);
        if (ctxs[t].status != BPATH_BIO_OK && st == BPATH_BIO_OK)
          st = ctxs[t].status;
      }
    }
    free(threads);
    free(ctxs);
    if (st != BPATH_BIO_OK) {
      free(null_vals);
      return st;
    }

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
    if (nc < u->cap || nc > SIZE_MAX / sizeof(saved_edge))
      return 0;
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
    node_t len_ko, int has_conf_budget, double conf_budget,
    double unreached_penalty, node_t *active_src, weight_t *d_buf,
    node_t *pr_buf, double *mean_dist_out, node_t *reached_out) {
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
    if (has_conf_budget && conf_budget < (double)eff_budget)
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
  int has_conf_budget;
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
  Edge *local_edges = (Edge *)calloc(m_cnt, sizeof(Edge));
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
        c->len_effectors, &ko_node, 1u, c->has_conf_budget, c->conf_budget,
        c->unreached_penalty, act_src, d_buf, NULL, &kd, &kr);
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
  if (!isfinite(unreached_penalty) || unreached_penalty < 0.0)
    return BPATH_BIO_ERR_BAD_OPT;

  bpath_bio_status st = validate_node_set(sources, len_sources, g->csr.n);
  if (st != BPATH_BIO_OK)
    return st;
  st = validate_node_set(effectors, len_effectors, g->csr.n);
  if (st != BPATH_BIO_OK)
    return st;
  st = validate_node_set(candidates, len_cand, g->csr.n);
  if (st != BPATH_BIO_OK)
    return st;

  int has_conf_budget = 0;
  double conf_budget = 0.0;
  st = parse_min_confidence(min_confidence, &has_conf_budget, &conf_budget);
  if (st != BPATH_BIO_OK)
    return st;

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
    st = eval_knockout_set(ws, g, &base_csr, &dummy, sources, len_sources,
                           effectors, len_effectors, NULL, 0u, has_conf_budget,
                           conf_budget, unreached_penalty, act_src, d_buf, NULL,
                           &base_dist, &base_reached);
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
    ctxs[t].has_conf_budget = has_conf_budget;
    ctxs[t].conf_budget = conf_budget;
    ctxs[t].unreached_penalty = unreached_penalty;
    ctxs[t].base_dist = base_dist;
    ctxs[t].base_reached = base_reached;
    ctxs[t].start_idx = cur;
    ctxs[t].end_idx = cur + len;
    ctxs[t].out_scores = out_scores;
    ctxs[t].status = BPATH_BIO_OK;
    cur += len;
  }

  st = BPATH_BIO_OK;
  if (nt == 1u) {
    ko_worker(&ctxs[0]);
    st = ctxs[0].status;
  } else {
    uint32_t created = 0;
    for (uint32_t t = 0; t < nt; t++) {
      if (pthread_create(&threads[t], NULL, ko_worker, &ctxs[t]) != 0) {
        st = BPATH_BIO_ERR_THREAD;
        break;
      }
      created++;
    }
    for (uint32_t t = 0; t < created; t++) {
      pthread_join(threads[t], NULL);
      if (ctxs[t].status != BPATH_BIO_OK && st == BPATH_BIO_OK)
        st = ctxs[t].status;
    }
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
  if (len_ko > 0 && !ko)
    return BPATH_BIO_ERR_NULL_ARG;
  if (g->csr.n == 0 || len_sources == 0)
    return BPATH_BIO_ERR_EMPTY;
  if (dst >= g->csr.n)
    return BPATH_BIO_ERR_BAD_NODE;

  bpath_bio_status st = validate_node_set(sources, len_sources, g->csr.n);
  if (st != BPATH_BIO_OK)
    return st;

  // Zero-copy sublinear P2P fast path when no vertices are
  // knocked out and a single source is queried: avoids copying O(m) edges.
  if (len_ko == 0u && len_sources == 1u) {
    return bpath_bio_shortest_pathway(g, NULL, sources[0], dst, min_confidence,
                                      path_out, path_cap, path_len_out,
                                      dist_out);
  }

  if (len_ko > 0) {
    st = validate_node_set(ko, len_ko, g->csr.n);
    if (st != BPATH_BIO_OK)
      return st;
  }

  int has_conf_budget = 0;
  double conf_budget = 0.0;
  st = parse_min_confidence(min_confidence, &has_conf_budget, &conf_budget);
  if (st != BPATH_BIO_OK)
    return st;

  bpath_workspace *ws = bpath_workspace_create();
  size_t m_cnt = (g->csr.m > 0) ? (size_t)g->csr.m : 1u;
  Edge *local_edges = (Edge *)calloc(m_cnt, sizeof(Edge));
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
  st = eval_knockout_set(ws, g, &local_csr, &undo, sources, len_sources, &dst,
                         1u, ko, len_ko, has_conf_budget, conf_budget,
                         (double)WEIGHT_MAX, act_src, d_buf, pr_buf, &md, &rc);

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
      *path_len_out = len;
      node_t out_n = (len < path_cap) ? len : path_cap;
      if (path_out && out_n > 0) {
        for (node_t i = 0; i < out_n; i++)
          path_out[i] = rev[len - 1u - i];
      }
      if (len > path_cap || (!path_out && len > 0))
        st = BPATH_BIO_ERR_TRUNCATED;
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
  int has_conf_budget;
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
  Edge *local_edges = (Edge *)calloc(m_cnt, sizeof(Edge));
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
        c->len_effectors, ko, 2u, c->has_conf_budget, c->conf_budget,
        c->unreached_penalty, act_src, d_buf, NULL, &kd, &kr);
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

  size_t fa = (size_t)len_cand;
  size_t fb = fa - 1u;
  if ((fa % 2u) == 0u)
    fa /= 2u;
  else
    fb /= 2u;
  if (fa > 0 && fb > SIZE_MAX / fa)
    return BPATH_BIO_ERR_OVERFLOW;
  size_t total_pairs = fa * fb;
  if (total_pairs == 0)
    return BPATH_BIO_ERR_EMPTY;
  if (total_pairs > SIZE_MAX / sizeof(size_t))
    return BPATH_BIO_ERR_OVERFLOW;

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

  int has_conf_budget = 0;
  double conf_budget = 0.0;
  st = parse_min_confidence(min_confidence, &has_conf_budget, &conf_budget);
  if (st != BPATH_BIO_OK) {
    if (!single_out)
      free(singles);
    return st;
  }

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
    ctxs[t].has_conf_budget = has_conf_budget;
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
  }

  st = BPATH_BIO_OK;
  if (nt == 1u) {
    sl_worker(&ctxs[0]);
    st = ctxs[0].status;
  } else {
    uint32_t created = 0;
    for (uint32_t t = 0; t < nt; t++) {
      if (pthread_create(&threads[t], NULL, sl_worker, &ctxs[t]) != 0) {
        st = BPATH_BIO_ERR_THREAD;
        break;
      }
      created++;
    }
    for (uint32_t t = 0; t < created; t++) {
      pthread_join(threads[t], NULL);
      if (ctxs[t].status != BPATH_BIO_OK && st == BPATH_BIO_OK)
        st = ctxs[t].status;
    }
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
//    (Fixed-tile dynamic scheduling -> bit-identical across any thread count)
// ---------------------------------------------------------------------------

typedef struct {
  const bpath_bio_graph *g;
  const node_t *sources; // NULL -> 0..total_src-1
  node_t total_src;
  node_t tile_size;
  size_t wave_start_tile;
  size_t wave_num_tiles;
  int has_budget;
  double budget;
  double *tile_buf; // [wave_num_tiles * g->csr.n], pre-zeroed
  pthread_mutex_t lock;
  size_t next_tile;
} bc_wave_shared;

typedef struct {
  bc_wave_shared *shared;
  bpath_bio_status status;
} bc_worker_ctx;

static void *bc_worker(void *arg) {
  bc_worker_ctx *c = (bc_worker_ctx *)arg;
  bc_wave_shared *sh = c->shared;
  const node_t n = sh->g->csr.n;

  bpath_workspace *ws = bpath_workspace_create();
  bpath_entry *settled = (bpath_entry *)malloc(sizeof(bpath_entry) * (size_t)n);
  weight_t *dist = (weight_t *)malloc(sizeof(weight_t) * (size_t)n);
  uint32_t *stamp = (uint32_t *)calloc((size_t)n, sizeof(uint32_t));
  node_t *rank = (node_t *)malloc(sizeof(node_t) * (size_t)n);
  double *sigma = (double *)malloc(sizeof(double) * (size_t)n);
  double *delta = (double *)malloc(sizeof(double) * (size_t)n);

  if (!ws || !settled || !dist || !stamp || !rank || !sigma || !delta) {
    c->status = BPATH_BIO_ERR_ALLOC;
    free(settled);
    free(dist);
    free(stamp);
    free(rank);
    free(sigma);
    free(delta);
    if (ws)
      bpath_workspace_destroy(ws);
    return NULL;
  }

  bpath_opts bopts = bpath_opts_default();
  bopts.budget = sh->has_budget ? (weight_t)sh->budget : BPATH_UNBOUNDED;

  uint32_t gen = 0;
  c->status = BPATH_BIO_OK;

  for (;;) {
    pthread_mutex_lock(&sh->lock);
    size_t local_t = sh->next_tile;
    if (local_t < sh->wave_num_tiles)
      sh->next_tile = local_t + 1u;
    pthread_mutex_unlock(&sh->lock);
    if (local_t >= sh->wave_num_tiles)
      break;

    size_t global_t = sh->wave_start_tile + local_t;
    node_t start_idx = (node_t)(global_t * (size_t)sh->tile_size);
    size_t end_sz = (size_t)start_idx + (size_t)sh->tile_size;
    node_t end_idx =
        (end_sz < (size_t)sh->total_src) ? (node_t)end_sz : sh->total_src;
    double *acc = sh->tile_buf + local_t * (size_t)n;

    for (node_t idx = start_idx; idx < end_idx; idx++) {
      node_t s = sh->sources ? sh->sources[idx] : idx;
      node_t count = 0;
      bpath_status bst = bpath_query_sparse_ws(ws, &sh->g->csr, &s, NULL, 1u,
                                               &bopts, settled, n, &count, NULL);
      if (bst != BPATH_OK) {
        c->status = BPATH_BIO_ERR_ENGINE;
        goto cleanup;
      }

      gen++;
      if (gen == 0) {
        memset(stamp, 0, sizeof(uint32_t) * (size_t)n);
        gen = 1u;
      }

      for (node_t i = 0; i < count; i++) {
        node_t v = settled[i].v;
        stamp[v] = gen;
        dist[v] = settled[i].d;
        rank[v] = i;
        sigma[v] = 0.0;
        delta[v] = 0.0;
      }
      sigma[s] = 1.0;

      for (node_t i = 0; i < count; i++) {
        node_t u = settled[i].v;
        double du = (double)settled[i].d;
        double su = sigma[u];
        for (node_t e = sh->g->csr.offset[u]; e < sh->g->csr.offset[u + 1];
             e++) {
          node_t w = sh->g->csr.edges[e].v;
          if (stamp[w] != gen || rank[w] <= i)
            continue;
          double dw = (double)dist[w];
          double nd = du + (double)sh->g->csr.edges[e].w;
          if (fabs(nd - dw) <= 1e-9 * (1.0 + dw))
            sigma[w] += su;
        }
      }

      for (node_t ri = count; ri > 0; ri--) {
        node_t i = ri - 1u;
        node_t u = settled[i].v;
        double du = (double)settled[i].d;
        double su = sigma[u];
        double dep = 0.0;
        for (node_t e = sh->g->csr.offset[u]; e < sh->g->csr.offset[u + 1];
             e++) {
          node_t w = sh->g->csr.edges[e].v;
          if (stamp[w] != gen || rank[w] <= i)
            continue;
          double dw = (double)dist[w];
          double nd = du + (double)sh->g->csr.edges[e].w;
          if (fabs(nd - dw) <= 1e-9 * (1.0 + dw) && sigma[w] > 0.0)
            dep += (su / sigma[w]) * (1.0 + delta[w]);
        }
        delta[u] = dep;
        if (u != s)
          acc[u] += dep;
      }
    }
  }

cleanup:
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
  if (g->has_zero_weight)
    return BPATH_BIO_ERR_BAD_PROB;

  node_t total_src = sources ? len_src : g->csr.n;
  if (total_src == 0)
    return BPATH_BIO_ERR_EMPTY;
  if (sources) {
    bpath_bio_status vst = validate_node_set(sources, total_src, g->csr.n);
    if (vst != BPATH_BIO_OK)
      return vst;
  }

  int has_budget = 0;
  double budget = 0.0;
  bpath_bio_status st =
      parse_min_confidence(min_confidence, &has_budget, &budget);
  if (st != BPATH_BIO_OK)
    return st;

  const node_t n = g->csr.n;
  for (node_t i = 0; i < n; i++)
    centrality_out[i] = 0.0;

  node_t tile_size =
      (total_src >= 2048u) ? 128u : (total_src >= 128u ? 16u : 1u);
  size_t num_tiles =
      ((size_t)total_src + (size_t)tile_size - 1u) / (size_t)tile_size;

  size_t per_tile_bytes = (size_t)n * sizeof(double);
  size_t max_wave = (per_tile_bytes > 0)
                        ? (BPATH_BIO_BC_WAVE_BYTES / per_tile_bytes)
                        : 1u;
  if (max_wave < 1u)
    max_wave = 1u;
  if (max_wave > num_tiles)
    max_wave = num_tiles;

  if (max_wave > SIZE_MAX / (size_t)n ||
      (max_wave * (size_t)n) > SIZE_MAX / sizeof(double))
    return BPATH_BIO_ERR_OVERFLOW;

  double *tile_buf = (double *)malloc(max_wave * (size_t)n * sizeof(double));
  if (!tile_buf)
    return BPATH_BIO_ERR_ALLOC;

  bc_wave_shared shared;
  shared.g = g;
  shared.sources = sources;
  shared.total_src = total_src;
  shared.tile_size = tile_size;
  shared.has_budget = has_budget;
  shared.budget = budget;
  shared.tile_buf = tile_buf;
  if (pthread_mutex_init(&shared.lock, NULL) != 0) {
    free(tile_buf);
    return BPATH_BIO_ERR_THREAD;
  }

  st = BPATH_BIO_OK;
  for (size_t wave = 0; wave < num_tiles && st == BPATH_BIO_OK;
       wave += max_wave) {
    size_t wcnt =
        (num_tiles - wave < max_wave) ? (num_tiles - wave) : max_wave;
    memset(tile_buf, 0, wcnt * (size_t)n * sizeof(double));
    shared.wave_start_tile = wave;
    shared.wave_num_tiles = wcnt;
    shared.next_tile = 0u;

    uint32_t nt = resolve_threads(num_threads, wcnt);
    if (nt == 1u) {
      bc_worker_ctx ctx;
      ctx.shared = &shared;
      ctx.status = BPATH_BIO_OK;
      bc_worker(&ctx);
      st = ctx.status;
    } else {
      pthread_t *threads = (pthread_t *)malloc(sizeof(pthread_t) * nt);
      bc_worker_ctx *ctxs = (bc_worker_ctx *)malloc(sizeof(bc_worker_ctx) * nt);
      if (!threads || !ctxs) {
        free(threads);
        free(ctxs);
        st = BPATH_BIO_ERR_ALLOC;
        break;
      }
      uint32_t created = 0;
      for (uint32_t t = 0; t < nt; t++) {
        ctxs[t].shared = &shared;
        ctxs[t].status = BPATH_BIO_OK;
        if (pthread_create(&threads[t], NULL, bc_worker, &ctxs[t]) != 0) {
          st = BPATH_BIO_ERR_THREAD;
          break;
        }
        created++;
      }
      for (uint32_t t = 0; t < created; t++) {
        pthread_join(threads[t], NULL);
        if (ctxs[t].status != BPATH_BIO_OK && st == BPATH_BIO_OK)
          st = ctxs[t].status;
      }
      free(threads);
      free(ctxs);
    }

    if (st == BPATH_BIO_OK) {
      for (size_t t = 0; t < wcnt; t++) {
        const double *acc = tile_buf + t * (size_t)n;
        for (node_t i = 0; i < n; i++)
          centrality_out[i] += acc[i];
      }
    }
  }

  pthread_mutex_destroy(&shared.lock);
  free(tile_buf);

  if (st == BPATH_BIO_OK && undirected) {
    for (node_t i = 0; i < n; i++)
      centrality_out[i] *= 0.5;
  }
  return st;
}

// ---------------------------------------------------------------------------
// 4. Polypharmacology / Receptor Voronoi Interactome Partitioning
// ---------------------------------------------------------------------------

bpath_bio_status bpath_bio_voronoi(const bpath_bio_graph *g,
                                   const node_t *seeds, node_t len_seeds,
                                   double min_confidence,
                                   bpath_bio_voronoi_cell *out_cells,
                                   node_t cell_cap, node_t *out_len) {
  if (!g || !seeds || !out_len)
    return BPATH_BIO_ERR_NULL_ARG;
  if (!out_cells && cell_cap > 0)
    return BPATH_BIO_ERR_NULL_ARG;
  if (g->csr.n == 0 || len_seeds == 0)
    return BPATH_BIO_ERR_EMPTY;
  if (!g->has_compact)
    return BPATH_BIO_ERR_OVERFLOW;

  bpath_bio_status st = validate_node_set(seeds, len_seeds, g->csr.n);
  if (st != BPATH_BIO_OK)
    return st;

  int has_budget = 0;
  double budget = 0.0;
  st = parse_min_confidence(min_confidence, &has_budget, &budget);
  if (st != BPATH_BIO_OK)
    return st;

  uint32_t *s32 = (uint32_t *)malloc(sizeof(uint32_t) * (size_t)len_seeds);
  bpath_compact_workspace *cws = bpath_compact_workspace_create();
  if (!s32 || !cws) {
    free(s32);
    if (cws)
      bpath_compact_workspace_destroy(cws);
    return BPATH_BIO_ERR_ALLOC;
  }
  for (node_t i = 0; i < len_seeds; i++)
    s32[i] = (uint32_t)seeds[i];

  float max_cost = has_budget ? (float)budget : (float)INFINITY;
  uint32_t settled = 0u;

  if (!out_cells && cell_cap == 0) {
    bpath_status bst = bpath_voronoi_compact(cws, &g->compact_csr, s32,
                                             (uint32_t)len_seeds, max_cost,
                                             NULL, 0u, &settled, NULL);
    free(s32);
    bpath_compact_workspace_destroy(cws);
    if (bst != BPATH_OK)
      return BPATH_BIO_ERR_ENGINE;
    *out_len = (node_t)settled;
    return BPATH_BIO_OK;
  }

  bpath_compact_entry *ebuf = (bpath_compact_entry *)malloc(
      sizeof(bpath_compact_entry) * (size_t)g->csr.n);
  if (!ebuf) {
    free(s32);
    bpath_compact_workspace_destroy(cws);
    return BPATH_BIO_ERR_ALLOC;
  }

  bpath_status bst = bpath_voronoi_compact(
      cws, &g->compact_csr, s32, (uint32_t)len_seeds, max_cost, ebuf,
      (uint32_t)g->csr.n, &settled, NULL);
  free(s32);
  bpath_compact_workspace_destroy(cws);
  if (bst != BPATH_OK) {
    free(ebuf);
    return BPATH_BIO_ERR_ENGINE;
  }

  node_t sn = (node_t)settled;
  *out_len = sn;
  node_t copy_n = (sn < cell_cap) ? sn : cell_cap;
  for (node_t i = 0; i < copy_n; i++) {
    out_cells[i].protein = (node_t)ebuf[i].v;
    out_cells[i].closest_seed = (node_t)ebuf[i].root;
    out_cells[i].parent =
        (ebuf[i].pr == UINT32_MAX) ? NODE_MAX : (node_t)ebuf[i].pr;
    out_cells[i].dist = (double)ebuf[i].d;
    out_cells[i].pathway_prob = exp(-(double)ebuf[i].d);
  }
  free(ebuf);
  return (sn > cell_cap) ? BPATH_BIO_ERR_TRUNCATED : BPATH_BIO_OK;
}

// ---------------------------------------------------------------------------
// 5. Peripheral Landmarks (Bi-ALT) & Menche/Cheng Module Separation s_AB
// ---------------------------------------------------------------------------

bpath_bio_status bpath_bio_landmarks_build(const bpath_bio_graph *g, node_t k,
                                           bpath_bio_landmarks *out) {
  if (!g || !out)
    return BPATH_BIO_ERR_NULL_ARG;
  memset(out, 0, sizeof(*out));
  if (g->csr.n == 0 || k == 0)
    return BPATH_BIO_ERR_EMPTY;

  node_t eff_k = (k <= g->csr.n) ? k : g->csr.n;
  if (bpath_bi_graph_from_csr(&g->csr, 1, &out->bi) != BPATH_OK)
    return BPATH_BIO_ERR_ENGINE;
  if (bpath_landmarks_build(&out->bi, eff_k, &out->lm) != BPATH_OK) {
    bpath_bi_graph_free(&out->bi);
    memset(out, 0, sizeof(*out));
    return BPATH_BIO_ERR_ENGINE;
  }
  out->n = g->csr.n;
  out->k = out->lm.k;
  return BPATH_BIO_OK;
}

void bpath_bio_landmarks_free(bpath_bio_landmarks *lm) {
  if (!lm)
    return;
  bpath_landmarks_free(&lm->lm);
  bpath_bi_graph_free(&lm->bi);
  memset(lm, 0, sizeof(*lm));
}

bpath_bio_status bpath_bio_shortest_pathway(
    const bpath_bio_graph *g, const bpath_bio_landmarks *lm, node_t start,
    node_t goal, double min_confidence, node_t *path_out, node_t path_cap,
    node_t *path_len_out, weight_t *dist_out) {
  if (!g || !path_len_out || !dist_out)
    return BPATH_BIO_ERR_NULL_ARG;
  if (g->csr.n == 0)
    return BPATH_BIO_ERR_EMPTY;
  if (start >= g->csr.n || goal >= g->csr.n)
    return BPATH_BIO_ERR_BAD_NODE;
  if (lm && lm->n != g->csr.n)
    return BPATH_BIO_ERR_BAD_OPT;

  int has_conf_budget = 0;
  double conf_budget = 0.0;
  bpath_bio_status st =
      parse_min_confidence(min_confidence, &has_conf_budget, &conf_budget);
  if (st != BPATH_BIO_OK)
    return st;

  bpath_workspace *ws = bpath_workspace_create();
  node_t *tmp = (node_t *)malloc(sizeof(node_t) * (size_t)g->csr.n);
  if (!ws || !tmp) {
    free(tmp);
    if (ws)
      bpath_workspace_destroy(ws);
    return BPATH_BIO_ERR_ALLOC;
  }

  bpath_path_result pres;
  memset(&pres, 0, sizeof(pres));
  bpath_status bst;
  if (lm && lm->k > 0) {
    bst = bpath_shortest_path_bidirectional_alt_ws(
        ws, &lm->bi, &lm->lm, start, goal, tmp, g->csr.n, &pres);
  } else {
    bst = bpath_shortest_path_ws(ws, &g->csr, start, goal, tmp, g->csr.n,
                                 &pres);
  }

  *path_len_out = 0;
  *dist_out = WEIGHT_MAX;
  if (bst != BPATH_OK) {
    st = BPATH_BIO_ERR_ENGINE;
  } else if (pres.found && pres.dist < WEIGHT_MAX &&
             (!has_conf_budget || (double)pres.dist <= conf_budget)) {
    *dist_out = pres.dist;
    *path_len_out = pres.path_len;
    node_t out_n = (pres.path_len < path_cap) ? pres.path_len : path_cap;
    if (path_out && out_n > 0)
      memcpy(path_out, tmp, sizeof(node_t) * (size_t)out_n);
    if (pres.path_len > path_cap || (!path_out && pres.path_len > 0))
      st = BPATH_BIO_ERR_TRUNCATED;
  }

  free(tmp);
  bpath_workspace_destroy(ws);
  return st;
}

static bpath_bio_status intra_module_leave_one_out(
    bpath_workspace *ws, const bpath_bio_graph *g, const node_t *mod,
    node_t len, int has_budget, double budget, double unreached_penalty,
    double *mean_out) {
  if (len <= 1u) {
    *mean_out = 0.0;
    return BPATH_BIO_OK;
  }
  node_t *others = (node_t *)malloc(sizeof(node_t) * ((size_t)len - 1u));
  if (!others)
    return BPATH_BIO_ERR_ALLOC;

  bpath_opts bopts = bpath_opts_default();
  bopts.budget = has_budget ? (weight_t)budget : BPATH_UNBOUNDED;
  bopts.targets = others;
  bopts.len_targets = len - 1u;
  bopts.flags = BPATH_STOP_ANY_TARGET;

  double sum = 0.0;
  for (node_t i = 0; i < len; i++) {
    node_t k = 0;
    for (node_t j = 0; j < len; j++) {
      if (j != i)
        others[k++] = mod[j];
    }
    node_t settled_cnt = 0;
    bpath_result bres;
    memset(&bres, 0, sizeof(bres));
    bpath_status bst = bpath_query_sparse_ws(
        ws, &g->csr, &mod[i], NULL, 1u, &bopts, NULL, 0u, &settled_cnt, &bres);
    if (bst != BPATH_OK) {
      free(others);
      return BPATH_BIO_ERR_ENGINE;
    }
    if (bres.early_stopped && bres.boundary < WEIGHT_MAX &&
        (!has_budget || (double)bres.boundary <= budget)) {
      sum += (double)bres.boundary;
    } else {
      sum += unreached_penalty;
    }
  }
  free(others);
  *mean_out = sum / (double)len;
  return BPATH_BIO_OK;
}

bpath_bio_status bpath_bio_separation(const bpath_bio_graph *g,
                                      const node_t *mod_a, node_t len_a,
                                      const node_t *mod_b, node_t len_b,
                                      double min_confidence,
                                      double unreached_penalty,
                                      bpath_bio_separation_result *res_out) {
  if (!g || !mod_a || !mod_b || !res_out)
    return BPATH_BIO_ERR_NULL_ARG;
  if (g->csr.n == 0 || len_a == 0 || len_b == 0)
    return BPATH_BIO_ERR_EMPTY;
  if (!isfinite(unreached_penalty) || unreached_penalty < 0.0)
    return BPATH_BIO_ERR_BAD_OPT;

  bpath_bio_status st = validate_node_set(mod_a, len_a, g->csr.n);
  if (st != BPATH_BIO_OK)
    return st;
  st = validate_node_set(mod_b, len_b, g->csr.n);
  if (st != BPATH_BIO_OK)
    return st;

  int has_budget = 0;
  double budget = 0.0;
  st = parse_min_confidence(min_confidence, &has_budget, &budget);
  if (st != BPATH_BIO_OK)
    return st;

  double t0 = now_ms();
  memset(res_out, 0, sizeof(*res_out));

  bpath_workspace *ws = bpath_workspace_create();
  weight_t *d_buf = (weight_t *)malloc(sizeof(weight_t) * (size_t)g->csr.n);
  if (!ws || !d_buf) {
    free(d_buf);
    if (ws)
      bpath_workspace_destroy(ws);
    return BPATH_BIO_ERR_ALLOC;
  }

  st = intra_module_leave_one_out(ws, g, mod_a, len_a, has_budget, budget,
                                  unreached_penalty, &res_out->d_aa);
  if (st == BPATH_BIO_OK) {
    st = intra_module_leave_one_out(ws, g, mod_b, len_b, has_budget, budget,
                                    unreached_penalty, &res_out->d_bb);
  }

  if (st == BPATH_BIO_OK) {
    double mean_a_to_b = 0.0;
    double mean_b_to_a = 0.0;
    st = eval_proximity_once(ws, g, mod_a, NULL, len_a, mod_b, len_b,
                             has_budget, budget, unreached_penalty, 0u,
                             BPATH_BIO_DC_GUNEY, d_buf, NULL, &mean_a_to_b,
                             NULL, NULL, NULL);
    if (st == BPATH_BIO_OK) {
      st = eval_proximity_once(ws, g, mod_b, NULL, len_b, mod_a, len_a,
                               has_budget, budget, unreached_penalty, 0u,
                               BPATH_BIO_DC_GUNEY, d_buf, NULL, &mean_b_to_a,
                               NULL, NULL, NULL);
    }
    if (st == BPATH_BIO_OK) {
      double sum_ab =
          mean_a_to_b * (double)len_a + mean_b_to_a * (double)len_b;
      res_out->d_ab = sum_ab / ((double)len_a + (double)len_b);
      res_out->s_ab = res_out->d_ab - 0.5 * (res_out->d_aa + res_out->d_bb);
    }
  }

  free(d_buf);
  bpath_workspace_destroy(ws);
  res_out->elapsed_ms = now_ms() - t0;
  return st;
}

// ---------------------------------------------------------------------------
// 6. Interface-Constrained Pathways (Arc-State Turn Restrictions, Zero Blowup)
// ---------------------------------------------------------------------------

bpath_bio_status bpath_bio_reconstruct_path_constrained(
    const bpath_bio_graph *g, node_t start, node_t goal,
    const bpath_bio_triplet_rule *rules, size_t num_rules, int forbid_backtrack,
    double min_confidence, node_t *path_out, node_t path_cap,
    node_t *path_len_out, weight_t *dist_out) {
  if (!g || !path_len_out || !dist_out)
    return BPATH_BIO_ERR_NULL_ARG;
  if (num_rules > 0 && !rules)
    return BPATH_BIO_ERR_NULL_ARG;
  if (g->csr.n == 0)
    return BPATH_BIO_ERR_EMPTY;
  if (start >= g->csr.n || goal >= g->csr.n)
    return BPATH_BIO_ERR_BAD_NODE;

  int has_conf_budget = 0;
  double conf_budget = 0.0;
  bpath_bio_status st =
      parse_min_confidence(min_confidence, &has_conf_budget, &conf_budget);
  if (st != BPATH_BIO_OK)
    return st;

  bpath_turn_rule *tr = NULL;
  if (num_rules > 0) {
    if (num_rules > SIZE_MAX / sizeof(bpath_turn_rule))
      return BPATH_BIO_ERR_OVERFLOW;
    tr = (bpath_turn_rule *)malloc(sizeof(bpath_turn_rule) * num_rules);
    if (!tr)
      return BPATH_BIO_ERR_ALLOC;
    for (size_t i = 0; i < num_rules; i++) {
      if (rules[i].u >= g->csr.n || rules[i].v >= g->csr.n ||
          rules[i].w >= g->csr.n) {
        free(tr);
        return BPATH_BIO_ERR_BAD_NODE;
      }
      if (isnan(rules[i].penalty) || rules[i].penalty < 0.0) {
        free(tr);
        return BPATH_BIO_ERR_BAD_OPT;
      }
      tr[i].u = rules[i].u;
      tr[i].v = rules[i].v;
      tr[i].w = rules[i].w;
      tr[i].penalty =
          isfinite(rules[i].penalty) ? (weight_t)rules[i].penalty : WEIGHT_MAX;
    }
  }

  bpath_turn_table tt;
  memset(&tt, 0, sizeof(tt));
  weight_t uturn = forbid_backtrack ? WEIGHT_MAX : (weight_t)0.0;
  if (bpath_turn_table_create(tr, num_rules, uturn, &tt) != BPATH_OK) {
    free(tr);
    return BPATH_BIO_ERR_BAD_OPT;
  }
  free(tr);

  bpath_workspace *ws = bpath_workspace_create();
  node_t *tmp = (node_t *)malloc(sizeof(node_t) * (size_t)g->csr.n);
  if (!ws || !tmp) {
    free(tmp);
    if (ws)
      bpath_workspace_destroy(ws);
    bpath_turn_table_free(&tt);
    return BPATH_BIO_ERR_ALLOC;
  }

  bpath_path_result pres;
  memset(&pres, 0, sizeof(pres));
  bpath_status bst = bpath_shortest_path_with_turns_ws(
      ws, &g->csr, &tt, start, goal, tmp, g->csr.n, &pres);

  *path_len_out = 0;
  *dist_out = WEIGHT_MAX;
  if (bst != BPATH_OK) {
    st = BPATH_BIO_ERR_ENGINE;
  } else if (pres.found && pres.dist < WEIGHT_MAX &&
             (!has_conf_budget || (double)pres.dist <= conf_budget)) {
    *dist_out = pres.dist;
    *path_len_out = pres.path_len;
    node_t out_n = (pres.path_len < path_cap) ? pres.path_len : path_cap;
    if (path_out && out_n > 0)
      memcpy(path_out, tmp, sizeof(node_t) * (size_t)out_n);
    if (pres.path_len > path_cap || (!path_out && pres.path_len > 0))
      st = BPATH_BIO_ERR_TRUNCATED;
  }

  free(tmp);
  bpath_workspace_destroy(ws);
  bpath_turn_table_free(&tt);
  return st;
}

// ---------------------------------------------------------------------------
// 7. Periodic FIFO Circadian / Temporal Signaling Pathways
// ---------------------------------------------------------------------------

typedef struct {
  const bpath_bio_graph *g;
  const bpath_profile *profiles;
  const int32_t *prof_of_node;
} temporal_cb_ctx;

static weight_t bio_temporal_tt_cb(node_t arc_idx, weight_t depart_t,
                                   void *user_ctx) {
  const temporal_cb_ctx *c = (const temporal_cb_ctx *)user_ctx;
  const Edge *e = &c->g->csr.edges[arc_idx];
  double extra = 0.0;
  if (c->prof_of_node) {
    int32_t pidx = c->prof_of_node[e->v];
    if (pidx >= 0)
      extra = bpath_profile_eval(&c->profiles[pidx], (double)depart_t);
  }
  return (weight_t)((double)e->w + extra);
}

bpath_bio_status bpath_bio_temporal_pathway(
    const bpath_bio_graph *g, node_t start, node_t goal, double depart_time,
    const bpath_bio_temporal_gene *genes, size_t num_genes, node_t *path_out,
    node_t path_cap, node_t *path_len_out, weight_t *cost_out) {
  if (!g || !path_len_out || !cost_out)
    return BPATH_BIO_ERR_NULL_ARG;
  if (num_genes > 0 && !genes)
    return BPATH_BIO_ERR_NULL_ARG;
  if (g->csr.n == 0)
    return BPATH_BIO_ERR_EMPTY;
  if (start >= g->csr.n || goal >= g->csr.n)
    return BPATH_BIO_ERR_BAD_NODE;
  if (!isfinite(depart_time) || depart_time < 0.0)
    return BPATH_BIO_ERR_BAD_OPT;

  bpath_profile *profiles = NULL;
  int32_t *prof_of_node = NULL;
  size_t built = 0;

  if (num_genes > 0) {
    if (num_genes > (size_t)INT32_MAX ||
        num_genes > SIZE_MAX / sizeof(bpath_profile))
      return BPATH_BIO_ERR_OVERFLOW;
    profiles = (bpath_profile *)calloc(num_genes, sizeof(bpath_profile));
    prof_of_node = (int32_t *)malloc(sizeof(int32_t) * (size_t)g->csr.n);
    if (!profiles || !prof_of_node) {
      free(profiles);
      free(prof_of_node);
      return BPATH_BIO_ERR_ALLOC;
    }
    for (node_t i = 0; i < g->csr.n; i++)
      prof_of_node[i] = -1;

    for (size_t i = 0; i < num_genes; i++) {
      node_t v = genes[i].protein;
      if (v >= g->csr.n) {
        for (size_t k = 0; k < built; k++)
          bpath_profile_free(&profiles[k]);
        free(profiles);
        free(prof_of_node);
        return BPATH_BIO_ERR_BAD_NODE;
      }
      if (prof_of_node[v] >= 0) {
        for (size_t k = 0; k < built; k++)
          bpath_profile_free(&profiles[k]);
        free(profiles);
        free(prof_of_node);
        return BPATH_BIO_ERR_DUPLICATE;
      }
      if (!genes[i].pts || genes[i].num_pts < 2u) {
        for (size_t k = 0; k < built; k++)
          bpath_profile_free(&profiles[k]);
        free(profiles);
        free(prof_of_node);
        return BPATH_BIO_ERR_BAD_OPT;
      }
      for (size_t p = 0; p < genes[i].num_pts; p++) {
        if (!isfinite(genes[i].pts[p].w) || genes[i].pts[p].w < 0.0) {
          for (size_t k = 0; k < built; k++)
            bpath_profile_free(&profiles[k]);
          free(profiles);
          free(prof_of_node);
          return BPATH_BIO_ERR_BAD_OPT;
        }
      }
      if (bpath_profile_create(genes[i].pts, genes[i].num_pts, genes[i].period,
                               &profiles[i]) != BPATH_OK) {
        for (size_t k = 0; k < built; k++)
          bpath_profile_free(&profiles[k]);
        free(profiles);
        free(prof_of_node);
        return BPATH_BIO_ERR_BAD_OPT;
      }
      prof_of_node[v] = (int32_t)i;
      built++;
    }
  }

  bpath_workspace *ws = bpath_workspace_create();
  node_t *tmp = (node_t *)malloc(sizeof(node_t) * (size_t)g->csr.n);
  if (!ws || !tmp) {
    free(tmp);
    if (ws)
      bpath_workspace_destroy(ws);
    for (size_t k = 0; k < built; k++)
      bpath_profile_free(&profiles[k]);
    free(profiles);
    free(prof_of_node);
    return BPATH_BIO_ERR_ALLOC;
  }

  temporal_cb_ctx tctx;
  tctx.g = g;
  tctx.profiles = profiles;
  tctx.prof_of_node = prof_of_node;

  bpath_path_result pres;
  memset(&pres, 0, sizeof(pres));
  bpath_status bst = bpath_shortest_path_time_dependent_ws(
      ws, &g->csr, start, goal, (weight_t)depart_time, bio_temporal_tt_cb,
      &tctx, tmp, g->csr.n, &pres);

  bpath_bio_status st = BPATH_BIO_OK;
  *path_len_out = 0;
  *cost_out = WEIGHT_MAX;
  if (bst != BPATH_OK) {
    st = BPATH_BIO_ERR_ENGINE;
  } else if (pres.found && pres.dist < WEIGHT_MAX) {
    double net = (double)pres.dist - depart_time;
    if (net < 0.0)
      net = 0.0;
    *cost_out = (weight_t)net;
    *path_len_out = pres.path_len;
    node_t out_n = (pres.path_len < path_cap) ? pres.path_len : path_cap;
    if (path_out && out_n > 0)
      memcpy(path_out, tmp, sizeof(node_t) * (size_t)out_n);
    if (pres.path_len > path_cap || (!path_out && pres.path_len > 0))
      st = BPATH_BIO_ERR_TRUNCATED;
  }

  free(tmp);
  bpath_workspace_destroy(ws);
  for (size_t k = 0; k < built; k++)
    bpath_profile_free(&profiles[k]);
  free(profiles);
  free(prof_of_node);
  return st;
}
