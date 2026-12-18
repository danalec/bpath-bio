#define _POSIX_C_SOURCE 200809L

#include "bpath_bio.h"

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double wall_ms(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

static int parse_u32_arg(const char *s, uint32_t *out) {
  if (!s || !s[0] || s[0] == '-')
    return 0;
  errno = 0;
  char *end = NULL;
  unsigned long val = strtoul(s, &end, 10);
  if (errno != 0 || !end || *end != '\0' || val > 0xFFFFFFFFUL)
    return 0;
  *out = (uint32_t)val;
  return 1;
}

static int parse_double_arg(const char *s, double *out) {
  if (!s || !s[0])
    return 0;
  errno = 0;
  char *end = NULL;
  double val = strtod(s, &end);
  if (errno != 0 || !end || *end != '\0' || !isfinite(val))
    return 0;
  *out = val;
  return 1;
}

static int parse_kernel_flag(const char *name, uint32_t *flag_out) {
  if (strcmp(name, "auto") == 0) {
    *flag_out = 0u;
    return 1;
  }
  uint8_t k = BPATH_K_SCALAR;
  uint32_t fl = 0u;
  if (strcmp(name, "scalar") == 0) {
    k = BPATH_K_SCALAR;
    fl = (uint32_t)BPATH_KERNEL_SCALAR;
  } else if (strcmp(name, "swar") == 0) {
    k = BPATH_K_SWAR;
    fl = (uint32_t)BPATH_KERNEL_SWAR;
  } else if (strcmp(name, "swar_pipe") == 0) {
    k = BPATH_K_SWAR_PIPE;
    fl = (uint32_t)BPATH_KERNEL_SWAR_PIPE;
  } else if (strcmp(name, "simd128") == 0) {
    k = BPATH_K_SIMD128;
    fl = (uint32_t)BPATH_KERNEL_SIMD128;
  } else if (strcmp(name, "avx2") == 0) {
    k = BPATH_K_AVX2;
    fl = (uint32_t)BPATH_KERNEL_AVX2;
  } else if (strcmp(name, "avx512") == 0) {
    k = BPATH_K_AVX512;
    fl = (uint32_t)BPATH_KERNEL_AVX512;
  } else {
    return 0;
  }
  if (!bpath_kernel_is_supported(k)) {
    fprintf(stderr, "error: SIMD kernel '%s' is not supported on this CPU\n",
            name);
    return 0;
  }
  *flag_out = fl;
  return 1;
}

typedef struct {
  node_t *data;
  node_t len;
  node_t cap;
} node_vec;

static void node_vec_free(node_vec *v) {
  free(v->data);
  v->data = NULL;
  v->len = 0;
  v->cap = 0;
}

static int node_vec_push(node_vec *v, node_t id) {
  if (v->len == v->cap) {
    size_t ncap = (v->cap == 0) ? 32u : ((size_t)v->cap * 2u);
    if (ncap > (size_t)NODE_MAX || ncap > SIZE_MAX / sizeof(node_t))
      return 0;
    node_t *p = (node_t *)realloc(v->data, ncap * sizeof(node_t));
    if (!p)
      return 0;
    v->data = p;
    v->cap = (node_t)ncap;
  }
  v->data[v->len++] = id;
  return 1;
}

static int parse_symbol_list(const bpath_bio_graph *g, const char *label,
                             const char *csv, node_vec *out) {
  out->data = NULL;
  out->len = 0;
  out->cap = 0;
  char *copy = strdup(csv);
  if (!copy) {
    fprintf(stderr, "error: out of memory parsing %s\n", label);
    return 0;
  }
  char *save = NULL;
  for (char *tok = strtok_r(copy, ",", &save); tok;
       tok = strtok_r(NULL, ",", &save)) {
    while (*tok == ' ' || *tok == '\t')
      tok++;
    size_t tlen = strlen(tok);
    while (tlen > 0 && (tok[tlen - 1] == ' ' || tok[tlen - 1] == '\t'))
      tok[--tlen] = '\0';
    if (tlen == 0)
      continue;
    node_t id = bpath_bio_find_node(g, tok);
    if (id == NODE_MAX) {
      fprintf(stderr, "warning: unmapped symbol '%s' in %s\n", tok, label);
      continue;
    }
    int dup = 0;
    for (node_t i = 0; i < out->len; i++) {
      if (out->data[i] == id) {
        dup = 1;
        break;
      }
    }
    if (!dup) {
      if (!node_vec_push(out, id)) {
        fprintf(stderr, "error: out of memory growing %s\n", label);
        free(copy);
        node_vec_free(out);
        return 0;
      }
    }
  }
  free(copy);
  return 1;
}

static void print_json_str(const char *s) {
  putchar('"');
  for (const unsigned char *p = (const unsigned char *)s; p && *p; p++) {
    unsigned char ch = *p;
    if (ch == '"' || ch == '\\') {
      putchar('\\');
      putchar((int)ch);
    } else if (ch == '\b') {
      fputs("\\b", stdout);
    } else if (ch == '\f') {
      fputs("\\f", stdout);
    } else if (ch == '\n') {
      fputs("\\n", stdout);
    } else if (ch == '\r') {
      fputs("\\r", stdout);
    } else if (ch == '\t') {
      fputs("\\t", stdout);
    } else if (ch < 0x20) {
      printf("\\u%04x", (unsigned)ch);
    } else {
      putchar((int)ch);
    }
  }
  putchar('"');
}

static const char *sym(const bpath_bio_graph *g, node_t id) {
  if (g->names && id < g->csr.n && g->names[id])
    return g->names[id];
  return "?";
}

typedef struct {
  char *name;
  node_vec nodes;
} named_set;

typedef struct {
  named_set *items;
  size_t len;
  size_t cap;
} named_set_vec;

static void named_set_vec_free(named_set_vec *v) {
  for (size_t i = 0; i < v->len; i++) {
    free(v->items[i].name);
    node_vec_free(&v->items[i].nodes);
  }
  free(v->items);
  v->items = NULL;
  v->len = 0;
  v->cap = 0;
}

static int named_set_vec_push(named_set_vec *v, const char *name,
                              node_vec *nodes) {
  if (v->len == v->cap) {
    size_t ncap = (v->cap == 0) ? 16u : (v->cap * 2u);
    if (ncap > SIZE_MAX / sizeof(named_set))
      return 0;
    named_set *p = (named_set *)realloc(v->items, ncap * sizeof(named_set));
    if (!p)
      return 0;
    v->items = p;
    v->cap = ncap;
  }
  char *dup = strdup(name);
  if (!dup)
    return 0;
  v->items[v->len].name = dup;
  v->items[v->len].nodes = *nodes;
  nodes->data = NULL;
  nodes->len = 0;
  nodes->cap = 0;
  v->len++;
  return 1;
}

static char *read_line_dynamic(FILE *f) {
  size_t cap = 256u;
  size_t len = 0;
  char *buf = (char *)malloc(cap);
  if (!buf)
    return NULL;
  for (;;) {
    if (!fgets(buf + len, (int)(cap - len), f)) {
      if (len == 0) {
        free(buf);
        return NULL;
      }
      break;
    }
    len += strlen(buf + len);
    if (len > 0 && buf[len - 1] == '\n')
      break;
    if (cap > SIZE_MAX / 2u) {
      free(buf);
      return NULL;
    }
    cap *= 2u;
    char *nb = (char *)realloc(buf, cap);
    if (!nb) {
      free(buf);
      return NULL;
    }
    buf = nb;
  }
  while (len > 0 && (buf[len - 1] == '\n' || buf[len - 1] == '\r'))
    buf[--len] = '\0';
  return buf;
}

static int load_panel_tsv(const bpath_bio_graph *g, const char *tsv_path,
                          named_set_vec *drugs, named_set_vec *diseases) {
  FILE *f = fopen(tsv_path, "r");
  if (!f) {
    fprintf(stderr, "cannot open panel TSV: %s\n", tsv_path);
    return 0;
  }
  char *line = NULL;
  int parse_ok = 1;
  while ((line = read_line_dynamic(f)) != NULL) {
    if (line[0] == '\0' || line[0] == '#') {
      free(line);
      continue;
    }
    char *t1 = strchr(line, '\t');
    if (!t1) {
      free(line);
      continue;
    }
    *t1++ = '\0';
    char *t2 = strchr(t1, '\t');
    if (!t2) {
      free(line);
      continue;
    }
    *t2++ = '\0';
    if (strcmp(line, "DRUG") == 0 || strcmp(line, "DISEASE") == 0) {
      node_vec nv = {NULL, 0, 0};
      if (!parse_symbol_list(g, t1, t2, &nv)) {
        free(line);
        parse_ok = 0;
        break;
      }
      if (nv.len == 0) {
        fprintf(stderr, "warning: skipping %s '%s' with 0 mapped symbols\n",
                line, t1);
        node_vec_free(&nv);
      } else {
        named_set_vec *dst = (strcmp(line, "DRUG") == 0) ? drugs : diseases;
        if (!named_set_vec_push(dst, t1, &nv)) {
          node_vec_free(&nv);
          free(line);
          parse_ok = 0;
          break;
        }
      }
    }
    free(line);
  }
  fclose(f);
  return parse_ok;
}

static int cmd_panel(const bpath_bio_graph *g, const char *tsv_path,
                     uint32_t perms, uint32_t threads, double min_conf,
                     uint32_t bflags, bpath_bio_proximity_mode mode,
                     int use_compact) {
  named_set_vec drugs = {NULL, 0, 0};
  named_set_vec diseases = {NULL, 0, 0};
  if (!load_panel_tsv(g, tsv_path, &drugs, &diseases) || drugs.len == 0 ||
      diseases.len == 0) {
    fprintf(stderr, "error: panel has %zu drugs and %zu diseases\n", drugs.len,
            diseases.len);
    named_set_vec_free(&drugs);
    named_set_vec_free(&diseases);
    return 1;
  }

  bpath_bio_proximity_opts opts = bpath_bio_proximity_opts_default();
  opts.num_perms = perms;
  opts.num_threads = threads;
  opts.min_confidence = min_conf;
  opts.bpath_flags = bflags;
  opts.mode = mode;
  opts.use_compact_f32 = use_compact;

  const char *mode_str =
      (mode == BPATH_BIO_DC_GUNEY) ? "guney" : "disease_centric";

  double t0 = wall_ms();
  printf("{\n  \"n\": %llu, \"m\": %llu, \"csr_bytes\": %zu, "
         "\"compact_bytes\": %zu, \"detected_kernel\": ",
         NODE_U(g->csr.n), NODE_U(g->csr.m), bpath_bio_graph_csr_bytes(g),
         bpath_bio_graph_compact_bytes(g));
  print_json_str(bpath_bio_detected_kernel_str());
  printf(", \"perms\": %u, \"threads\": %u, \"force_heap\": %d, "
         "\"compact_f32\": %d, \"mode\": ",
         perms, threads, (bflags & (uint32_t)BPATH_FORCE_HEAP) ? 1 : 0,
         use_compact ? 1 : 0);
  print_json_str(mode_str);
  printf(",\n  \"drugs\": [");
  for (size_t i = 0; i < drugs.len; i++) {
    if (i)
      printf(", ");
    printf("{\"name\": ");
    print_json_str(drugs.items[i].name);
    printf(", \"mapped_targets\": %llu}", NODE_U(drugs.items[i].nodes.len));
  }
  printf("],\n  \"diseases\": [");
  for (size_t j = 0; j < diseases.len; j++) {
    if (j)
      printf(", ");
    printf("{\"name\": ");
    print_json_str(diseases.items[j].name);
    printf(", \"mapped_genes\": %llu}", NODE_U(diseases.items[j].nodes.len));
  }
  printf("],\n  \"matrix\": [\n");

  size_t emitted = 0;
  for (size_t i = 0; i < drugs.len; i++) {
    for (size_t j = 0; j < diseases.len; j++) {
      opts.seed = 0xB9A7B10ULL ^ ((uint64_t)(i * 1009u + j + 1u) * 0x9E37ULL);
      bpath_bio_proximity_result res;
      bpath_bio_status st = bpath_bio_proximity(
          g, drugs.items[i].nodes.data, NULL, drugs.items[i].nodes.len,
          diseases.items[j].nodes.data, diseases.items[j].nodes.len, &opts,
          &res, NULL, NULL);
      if (st != BPATH_BIO_OK) {
        fprintf(stderr, "proximity failed (%s x %s): %s\n",
                drugs.items[i].name, diseases.items[j].name,
                bpath_bio_status_str(st));
        named_set_vec_free(&drugs);
        named_set_vec_free(&diseases);
        return 1;
      }
      if (emitted++)
        printf(",\n");
      printf("    {\"drug\": ");
      print_json_str(drugs.items[i].name);
      printf(", \"disease\": ");
      print_json_str(diseases.items[j].name);
      printf(", \"d_c\": %.6f, \"mean_null\": %.6f, \"std_null\": %.6f, "
             "\"z_score\": %.4f, \"p_value\": %.6f, \"reached\": %llu, "
             "\"total\": %llu, \"ms\": %.3f}",
             res.d_c, res.mean_null, res.std_null, res.z_score, res.empirical_p,
             NODE_U(res.reached_count), NODE_U(res.total_count),
             res.elapsed_ms);
    }
  }
  double total_ms = wall_ms() - t0;
  printf("\n  ],\n  \"total_ms\": %.3f\n}\n", total_ms);
  named_set_vec_free(&drugs);
  named_set_vec_free(&diseases);
  return 0;
}

static int cmd_sl(const bpath_bio_graph *g, const char *src_csv,
                  const char *eff_csv, const char *cand_csv,
                  const char *bypass_dst, double min_conf, uint32_t threads) {
  node_vec src = {NULL, 0, 0};
  node_vec eff = {NULL, 0, 0};
  node_vec cand = {NULL, 0, 0};
  if (!parse_symbol_list(g, "sources", src_csv, &src) ||
      !parse_symbol_list(g, "effectors", eff_csv, &eff) ||
      !parse_symbol_list(g, "candidates", cand_csv, &cand)) {
    node_vec_free(&src);
    node_vec_free(&eff);
    node_vec_free(&cand);
    return 1;
  }
  if (src.len == 0 || eff.len == 0 || cand.len < 2) {
    fprintf(stderr, "sl: insufficient mapped symbols (S=%llu E=%llu C=%llu)\n",
            NODE_U(src.len), NODE_U(eff.len), NODE_U(cand.len));
    node_vec_free(&src);
    node_vec_free(&eff);
    node_vec_free(&cand);
    return 1;
  }

  size_t max_pairs = ((size_t)cand.len * ((size_t)cand.len - 1u)) / 2u;
  bpath_bio_ko_score *singles = (bpath_bio_ko_score *)malloc(
      sizeof(bpath_bio_ko_score) * (size_t)cand.len);
  bpath_bio_sl_pair *pairs =
      (bpath_bio_sl_pair *)malloc(sizeof(bpath_bio_sl_pair) * max_pairs);
  if (!singles || !pairs) {
    fprintf(stderr, "sl: out of memory\n");
    free(singles);
    free(pairs);
    node_vec_free(&src);
    node_vec_free(&eff);
    node_vec_free(&cand);
    return 1;
  }
  size_t npairs = 0;

  double t0 = wall_ms();
  bpath_bio_status st = bpath_bio_synthetic_lethality(
      g, src.data, src.len, eff.data, eff.len, cand.data, cand.len, min_conf,
      20.0, threads, singles, pairs, &npairs);
  double elapsed = wall_ms() - t0;
  if (st != BPATH_BIO_OK) {
    fprintf(stderr, "sl failed: %s\n", bpath_bio_status_str(st));
    free(singles);
    free(pairs);
    node_vec_free(&src);
    node_vec_free(&eff);
    node_vec_free(&cand);
    return 1;
  }

  printf("{\n  \"base_dist\": %.6f, \"base_reached\": %llu, \"num_effectors\": "
         "%llu, \"num_candidates\": %llu, \"num_pairs\": %zu, \"ms\": %.3f,\n",
         singles[0].base_dist, NODE_U(singles[0].base_reached), NODE_U(eff.len),
         NODE_U(cand.len), npairs, elapsed);

  printf("  \"singles\": [\n");
  node_t best_single_idx = 0;
  for (node_t i = 0; i < cand.len; i++) {
    if (singles[i].delta > singles[best_single_idx].delta)
      best_single_idx = i;
    printf("    {\"gene\": ");
    print_json_str(sym(g, singles[i].knocked_out));
    printf(", \"ko_dist\": %.6f, \"delta\": %.6f, \"ko_reached\": %llu, "
           "\"lost\": %llu}%s\n",
           singles[i].ko_dist, singles[i].delta, NODE_U(singles[i].ko_reached),
           NODE_U(singles[i].lost_targets), (i + 1u < cand.len) ? "," : "");
  }
  printf("  ],\n  \"top_pairs\": [\n");
  size_t show = (npairs < 20u) ? npairs : 20u;
  for (size_t i = 0; i < show; i++) {
    printf("    {\"u\": ");
    print_json_str(sym(g, pairs[i].u));
    printf(", \"v\": ");
    print_json_str(sym(g, pairs[i].v));
    printf(", \"delta_u\": %.6f, \"delta_v\": %.6f, \"delta_uv\": %.6f, "
           "\"synergy\": %.6f, \"ko_reached\": %llu}%s\n",
           pairs[i].delta_u, pairs[i].delta_v, pairs[i].delta_uv,
           pairs[i].synergy, NODE_U(pairs[i].ko_reached),
           (i + 1u < show) ? "," : "");
  }
  printf("  ]");

  if (bypass_dst && bypass_dst[0]) {
    node_t dst = bpath_bio_find_node(g, bypass_dst);
    if (dst == NODE_MAX) {
      fprintf(stderr, "warning: unmapped --bypass-dst symbol '%s'\n",
              bypass_dst);
    } else {
      node_t cap = g->csr.n;
      node_t *p0 = (node_t *)malloc(sizeof(node_t) * (size_t)cap);
      node_t *p1 = (node_t *)malloc(sizeof(node_t) * (size_t)cap);
      if (!p0 || !p1) {
        fprintf(stderr, "sl: out of memory reconstructing bypass path\n");
        free(p0);
        free(p1);
        free(singles);
        free(pairs);
        node_vec_free(&src);
        node_vec_free(&eff);
        node_vec_free(&cand);
        return 1;
      }
      node_t l0 = 0, l1 = 0;
      weight_t d0 = WEIGHT_MAX, d1 = WEIGHT_MAX;
      bpath_bio_status st0 = bpath_bio_reconstruct_path(
          g, src.data, src.len, dst, NULL, 0, min_conf, p0, cap, &l0, &d0);
      if (st0 != BPATH_BIO_OK) {
        fprintf(stderr, "warning: baseline path reconstruction: %s\n",
                bpath_bio_status_str(st0));
      }
      node_t ko_v = (l0 >= 3) ? p0[1] : singles[best_single_idx].knocked_out;
      bpath_bio_status st1 = bpath_bio_reconstruct_path(
          g, src.data, src.len, dst, &ko_v, 1, min_conf, p1, cap, &l1, &d1);
      if (st1 != BPATH_BIO_OK) {
        fprintf(stderr, "warning: escape path reconstruction: %s\n",
                bpath_bio_status_str(st1));
      }
      printf(",\n  \"bypass\": {\"dst\": ");
      print_json_str(bypass_dst);
      printf(", \"knocked_out\": ");
      print_json_str(sym(g, ko_v));
      printf(", \"base_dist\": %.6f, \"base_prob\": %.6f, \"base_path\": [",
             (d0 < WEIGHT_MAX) ? (double)d0 : -1.0,
             (d0 < WEIGHT_MAX) ? exp(-(double)d0) : 0.0);
      for (node_t i = 0; i < l0; i++) {
        if (i)
          printf(", ");
        print_json_str(sym(g, p0[i]));
      }
      printf("], \"escape_dist\": %.6f, \"escape_prob\": %.6f, "
             "\"escape_path\": [",
             (d1 < WEIGHT_MAX) ? (double)d1 : -1.0,
             (d1 < WEIGHT_MAX) ? exp(-(double)d1) : 0.0);
      for (node_t i = 0; i < l1; i++) {
        if (i)
          printf(", ");
        print_json_str(sym(g, p1[i]));
      }
      printf("]}");
      free(p0);
      free(p1);
    }
  }
  printf("\n}\n");

  free(singles);
  free(pairs);
  node_vec_free(&src);
  node_vec_free(&eff);
  node_vec_free(&cand);
  return 0;
}

typedef struct {
  node_t id;
  double score;
} bc_rank;

static int cmp_bc_desc(const void *a, const void *b) {
  const bc_rank *x = (const bc_rank *)a;
  const bc_rank *y = (const bc_rank *)b;
  if (x->score != y->score)
    return (x->score > y->score) ? -1 : 1;
  return (x->id < y->id) ? -1 : (x->id > y->id ? 1 : 0);
}

static int cmd_betweenness(const bpath_bio_graph *g, uint32_t sample_k,
                           double min_conf, uint32_t threads, uint32_t top_k) {
  const node_t n = g->csr.n;
  double *bc = (double *)calloc((size_t)n, sizeof(double));
  if (!bc) {
    fprintf(stderr, "betweenness: out of memory\n");
    return 1;
  }
  node_t *srcs = NULL;
  node_t nsrc = n;
  if (sample_k > 0 && sample_k < n) {
    srcs = (node_t *)malloc(sizeof(node_t) * (size_t)sample_k);
    if (!srcs) {
      fprintf(stderr, "betweenness: out of memory\n");
      free(bc);
      return 1;
    }
    for (uint32_t i = 0; i < sample_k; i++) {
      size_t pos = ((size_t)i * (size_t)n) / (size_t)sample_k;
      srcs[i] = g->bin_nodes[pos];
    }
    nsrc = sample_k;
  }

  double t0 = wall_ms();
  bpath_bio_status st = bpath_bio_betweenness(
      g, srcs, nsrc, min_conf, (int)g->is_undirected, threads, bc);
  double elapsed = wall_ms() - t0;
  free(srcs);
  if (st != BPATH_BIO_OK) {
    fprintf(stderr, "betweenness failed: %s\n", bpath_bio_status_str(st));
    free(bc);
    return 1;
  }

  bc_rank *ord = (bc_rank *)malloc(sizeof(bc_rank) * (size_t)n);
  if (!ord) {
    fprintf(stderr, "betweenness: out of memory\n");
    free(bc);
    return 1;
  }
  for (node_t i = 0; i < n; i++) {
    ord[i].id = i;
    ord[i].score = bc[i];
  }
  qsort(ord, (size_t)n, sizeof(bc_rank), cmp_bc_desc);
  if (top_k > n)
    top_k = (uint32_t)n;

  printf("{\n  \"n\": %llu, \"m\": %llu, \"detected_kernel\": ", NODE_U(n),
         NODE_U(g->csr.m));
  print_json_str(bpath_bio_detected_kernel_str());
  printf(", \"sources_evaluated\": %llu, \"min_confidence\": %.4f, "
         "\"threads\": %u, \"ms\": %.3f,\n",
         NODE_U(nsrc), min_conf, threads, elapsed);
  printf("  \"top_bottlenecks\": [\n");
  for (uint32_t i = 0; i < top_k; i++) {
    printf("    {\"rank\": %u, \"gene\": ", i + 1u);
    print_json_str(sym(g, ord[i].id));
    printf(", \"degree\": %u, \"betweenness\": %.2f}%s\n",
           g->degree[ord[i].id], ord[i].score, (i + 1u < top_k) ? "," : "");
  }
  printf("  ]\n}\n");

  free(ord);
  free(bc);
  return 0;
}

static int cmd_voronoi(const bpath_bio_graph *g, const char *seeds_csv,
                       double min_conf, uint32_t top_k) {
  node_vec seeds = {NULL, 0, 0};
  if (!parse_symbol_list(g, "seeds", seeds_csv, &seeds) || seeds.len == 0) {
    fprintf(stderr, "voronoi: at least 1 valid seed symbol required\n");
    node_vec_free(&seeds);
    return 1;
  }

  bpath_bio_voronoi_cell *cells = (bpath_bio_voronoi_cell *)malloc(
      sizeof(bpath_bio_voronoi_cell) * (size_t)g->csr.n);
  uint32_t *terr_cnt = (uint32_t *)calloc((size_t)seeds.len, sizeof(uint32_t));
  double *terr_prob = (double *)calloc((size_t)seeds.len, sizeof(double));
  if (!cells || !terr_cnt || !terr_prob) {
    fprintf(stderr, "voronoi: out of memory\n");
    free(cells);
    free(terr_cnt);
    free(terr_prob);
    node_vec_free(&seeds);
    return 1;
  }

  node_t settled = 0;
  double t0 = wall_ms();
  bpath_bio_status st = bpath_bio_voronoi(g, seeds.data, seeds.len, min_conf,
                                          cells, g->csr.n, &settled);
  double elapsed = wall_ms() - t0;
  if (st != BPATH_BIO_OK) {
    fprintf(stderr, "voronoi failed: %s\n", bpath_bio_status_str(st));
    free(cells);
    free(terr_cnt);
    free(terr_prob);
    node_vec_free(&seeds);
    return 1;
  }

  for (node_t i = 0; i < settled; i++) {
    for (node_t s = 0; s < seeds.len; s++) {
      if (seeds.data[s] == cells[i].closest_seed) {
        terr_cnt[s]++;
        terr_prob[s] += cells[i].pathway_prob;
        break;
      }
    }
  }

  printf("{\n  \"n\": %llu, \"m\": %llu, \"csr_bytes\": %zu, "
         "\"compact_bytes\": %zu, \"settled_proteins\": %llu, "
         "\"min_confidence\": %.4f, \"ms\": %.3f,\n  \"territories\": [\n",
         NODE_U(g->csr.n), NODE_U(g->csr.m), bpath_bio_graph_csr_bytes(g),
         bpath_bio_graph_compact_bytes(g), NODE_U(settled), min_conf, elapsed);
  for (node_t s = 0; s < seeds.len; s++) {
    double mp = (terr_cnt[s] > 0) ? (terr_prob[s] / (double)terr_cnt[s]) : 0.0;
    printf("    {\"seed\": ");
    print_json_str(sym(g, seeds.data[s]));
    printf(", \"proteins\": %u, \"mean_prob\": %.6f}%s\n", terr_cnt[s], mp,
           (s + 1u < seeds.len) ? "," : "");
  }
  printf("  ],\n  \"closest_proteins\": [\n");
  node_t show = ((node_t)top_k < settled) ? (node_t)top_k : settled;
  for (node_t i = 0; i < show; i++) {
    printf("    {\"protein\": ");
    print_json_str(sym(g, cells[i].protein));
    printf(", \"seed\": ");
    print_json_str(sym(g, cells[i].closest_seed));
    printf(", \"dist\": %.6f, \"prob\": %.6f}%s\n", cells[i].dist,
           cells[i].pathway_prob, (i + 1u < show) ? "," : "");
  }
  printf("  ]\n}\n");

  free(cells);
  free(terr_cnt);
  free(terr_prob);
  node_vec_free(&seeds);
  return 0;
}

static int cmd_separation(const bpath_bio_graph *g, const char *mod_a_csv,
                          const char *mod_b_csv, const char *panel_tsv,
                          double min_conf) {
  if (panel_tsv && panel_tsv[0]) {
    named_set_vec drugs = {NULL, 0, 0};
    named_set_vec diseases = {NULL, 0, 0};
    if (!load_panel_tsv(g, panel_tsv, &drugs, &diseases) || drugs.len < 2) {
      fprintf(stderr, "separation: panel TSV needs at least 2 DRUG rows\n");
      named_set_vec_free(&drugs);
      named_set_vec_free(&diseases);
      return 1;
    }
    double t0 = wall_ms();
    printf("{\n  \"num_drugs\": %zu, \"drug_pairs\": [\n", drugs.len);
    size_t emitted = 0;
    for (size_t i = 0; i < drugs.len; i++) {
      for (size_t j = i + 1u; j < drugs.len; j++) {
        bpath_bio_separation_result res;
        bpath_bio_status st = bpath_bio_separation(
            g, drugs.items[i].nodes.data, drugs.items[i].nodes.len,
            drugs.items[j].nodes.data, drugs.items[j].nodes.len, min_conf, 20.0,
            &res);
        if (st != BPATH_BIO_OK) {
          fprintf(stderr, "separation failed: %s\n", bpath_bio_status_str(st));
          named_set_vec_free(&drugs);
          named_set_vec_free(&diseases);
          return 1;
        }
        if (emitted++)
          printf(",\n");
        printf("    {\"drug_a\": ");
        print_json_str(drugs.items[i].name);
        printf(", \"drug_b\": ");
        print_json_str(drugs.items[j].name);
        printf(", \"d_aa\": %.6f, \"d_bb\": %.6f, \"d_ab\": %.6f, "
               "\"s_ab\": %.6f}",
               res.d_aa, res.d_bb, res.d_ab, res.s_ab);
      }
    }
    double total_ms = wall_ms() - t0;
    printf("\n  ],\n  \"total_ms\": %.3f\n}\n", total_ms);
    named_set_vec_free(&drugs);
    named_set_vec_free(&diseases);
    return 0;
  }

  node_vec ma = {NULL, 0, 0};
  node_vec mb = {NULL, 0, 0};
  if (!parse_symbol_list(g, "mod-a", mod_a_csv, &ma) ||
      !parse_symbol_list(g, "mod-b", mod_b_csv, &mb) || ma.len == 0 ||
      mb.len == 0) {
    fprintf(stderr, "separation: --mod-a and --mod-b require valid symbols\n");
    node_vec_free(&ma);
    node_vec_free(&mb);
    return 1;
  }
  bpath_bio_separation_result res;
  bpath_bio_status st =
      bpath_bio_separation(g, ma.data, ma.len, mb.data, mb.len, min_conf, 20.0,
                           &res);
  node_vec_free(&ma);
  node_vec_free(&mb);
  if (st != BPATH_BIO_OK) {
    fprintf(stderr, "separation failed: %s\n", bpath_bio_status_str(st));
    return 1;
  }
  printf("{\n  \"d_aa\": %.6f, \"d_bb\": %.6f, \"d_ab\": %.6f, "
         "\"s_ab\": %.6f, \"overlapping\": %s, \"ms\": %.3f\n}\n",
         res.d_aa, res.d_bb, res.d_ab, res.s_ab,
         (res.s_ab < 0.0) ? "true" : "false", res.elapsed_ms);
  return 0;
}

static int parse_triplets_csv(const bpath_bio_graph *g, const char *csv,
                              bpath_bio_triplet_rule **out_rules,
                              size_t *out_len) {
  *out_rules = NULL;
  *out_len = 0;
  if (!csv || !csv[0])
    return 1;
  char *copy = strdup(csv);
  if (!copy)
    return 0;
  size_t cap = 16u;
  bpath_bio_triplet_rule *arr = (bpath_bio_triplet_rule *)malloc(
      sizeof(bpath_bio_triplet_rule) * cap);
  if (!arr) {
    free(copy);
    return 0;
  }
  size_t cnt = 0;
  char *save = NULL;
  for (char *tok = strtok_r(copy, ",", &save); tok;
       tok = strtok_r(NULL, ",", &save)) {
    char *c1 = strchr(tok, ':');
    char *c2 = c1 ? strchr(c1 + 1, ':') : NULL;
    if (!c1 || !c2) {
      fprintf(stderr, "error: invalid triplet '%s' (expected U:V:W)\n", tok);
      free(arr);
      free(copy);
      return 0;
    }
    *c1++ = '\0';
    *c2++ = '\0';
    char *c3 = strchr(c2, ':');
    double pen = (double)INFINITY;
    if (c3) {
      *c3++ = '\0';
      if (!parse_double_arg(c3, &pen) || pen < 0.0) {
        fprintf(stderr, "error: invalid penalty in triplet '%s'\n", c3);
        free(arr);
        free(copy);
        return 0;
      }
    }
    node_t u = bpath_bio_find_node(g, tok);
    node_t v = bpath_bio_find_node(g, c1);
    node_t w = bpath_bio_find_node(g, c2);
    if (u == NODE_MAX || v == NODE_MAX || w == NODE_MAX) {
      fprintf(stderr, "error: unmapped symbol in triplet %s:%s:%s\n", tok, c1,
              c2);
      free(arr);
      free(copy);
      return 0;
    }
    if (cnt == cap) {
      cap *= 2u;
      bpath_bio_triplet_rule *na = (bpath_bio_triplet_rule *)realloc(
          arr, sizeof(bpath_bio_triplet_rule) * cap);
      if (!na) {
        free(arr);
        free(copy);
        return 0;
      }
      arr = na;
    }
    arr[cnt].u = u;
    arr[cnt].v = v;
    arr[cnt].w = w;
    arr[cnt].penalty = pen;
    cnt++;
  }
  free(copy);
  *out_rules = arr;
  *out_len = cnt;
  return 1;
}

static int parse_circadian_csv(const bpath_bio_graph *g, const char *csv,
                               bpath_bio_temporal_gene **out_genes,
                               bpath_profile_point **out_pts_arena,
                               size_t *out_len) {
  *out_genes = NULL;
  *out_pts_arena = NULL;
  *out_len = 0;
  if (!csv || !csv[0])
    return 1;
  char *copy = strdup(csv);
  if (!copy)
    return 0;

  // Count comma-separated entries first
  size_t max_g = 1u;
  for (const char *p = copy; *p; p++) {
    if (*p == ',')
      max_g++;
  }
  const size_t pts_per_gene = 25u; // hourly 0..24
  bpath_bio_temporal_gene *genes = (bpath_bio_temporal_gene *)calloc(
      max_g, sizeof(bpath_bio_temporal_gene));
  bpath_profile_point *arena = (bpath_profile_point *)calloc(
      max_g * pts_per_gene, sizeof(bpath_profile_point));
  if (!genes || !arena) {
    free(genes);
    free(arena);
    free(copy);
    return 0;
  }

  size_t cnt = 0;
  char *save = NULL;
  for (char *tok = strtok_r(copy, ",", &save); tok;
       tok = strtok_r(NULL, ",", &save)) {
    char *c1 = strchr(tok, ':');
    char *c2 = c1 ? strchr(c1 + 1, ':') : NULL;
    if (!c1 || !c2) {
      fprintf(stderr,
              "error: invalid circadian spec '%s' (use GENE:PEAK_H:AMP)\n",
              tok);
      free(genes);
      free(arena);
      free(copy);
      return 0;
    }
    *c1++ = '\0';
    *c2++ = '\0';
    double peak_h = 0.0;
    double amp = 0.0;
    if (!parse_double_arg(c1, &peak_h) || !parse_double_arg(c2, &amp) ||
        amp < 0.0 || amp > 7.5) {
      fprintf(stderr,
              "error: invalid circadian PEAK_H/AMP (require 0 <= AMP <= 7.5 for FIFO)\n");
      free(genes);
      free(arena);
      free(copy);
      return 0;
    }
    node_t v = bpath_bio_find_node(g, tok);
    if (v == NODE_MAX) {
      fprintf(stderr, "error: unmapped circadian symbol '%s'\n", tok);
      free(genes);
      free(arena);
      free(copy);
      return 0;
    }
    bpath_profile_point *pts = arena + cnt * pts_per_gene;
    for (size_t h = 0; h < pts_per_gene; h++) {
      double th = (double)h;
      double angle = (2.0 * M_PI * (th - peak_h)) / 24.0;
      pts[h].t = th;
      pts[h].w = 0.5 * amp * (1.0 - cos(angle));
    }
    pts[pts_per_gene - 1u].w = pts[0].w; // exact periodic endpoint match
    genes[cnt].protein = v;
    genes[cnt].pts = pts;
    genes[cnt].num_pts = pts_per_gene;
    genes[cnt].period = 24.0;
    cnt++;
  }
  free(copy);
  *out_genes = genes;
  *out_pts_arena = arena;
  *out_len = cnt;
  return 1;
}

static int cmd_pathway(const bpath_bio_graph *g, const char *src_sym,
                       const char *dst_sym, uint32_t landmarks_k,
                       uint32_t repeats, const char *triplets_csv,
                       int no_backtrack, double depart_t,
                       const char *circadian_csv, double min_conf) {
  node_t src = bpath_bio_find_node(g, src_sym);
  node_t dst = bpath_bio_find_node(g, dst_sym);
  if (src == NODE_MAX || dst == NODE_MAX) {
    fprintf(stderr, "pathway: unmapped symbol (%s -> %s)\n", src_sym, dst_sym);
    return 1;
  }
  if (repeats < 1u)
    repeats = 1u;

  node_t *path = (node_t *)malloc(sizeof(node_t) * (size_t)g->csr.n);
  if (!path)
    return 1;
  node_t plen = 0;
  weight_t dist = WEIGHT_MAX;
  bpath_bio_status st = BPATH_BIO_OK;
  double build_ms = 0.0;
  double query_ms = 0.0;
  const char *solver_name = "sublinear_p2p";

  if (circadian_csv && circadian_csv[0]) {
    solver_name = "fifo_circadian_temporal";
    bpath_bio_temporal_gene *genes = NULL;
    bpath_profile_point *arena = NULL;
    size_t ngenes = 0;
    if (!parse_circadian_csv(g, circadian_csv, &genes, &arena, &ngenes)) {
      free(path);
      return 1;
    }
    double t0 = wall_ms();
    for (uint32_t r = 0; r < repeats; r++) {
      st = bpath_bio_temporal_pathway(g, src, dst, depart_t, genes, ngenes,
                                      path, g->csr.n, &plen, &dist);
      if (st != BPATH_BIO_OK)
        break;
    }
    query_ms = (wall_ms() - t0) / (double)repeats;
    free(genes);
    free(arena);
  } else if ((triplets_csv && triplets_csv[0]) || no_backtrack) {
    solver_name = "arc_state_turns";
    bpath_bio_triplet_rule *rules = NULL;
    size_t nrules = 0;
    if (!parse_triplets_csv(g, triplets_csv, &rules, &nrules)) {
      free(path);
      return 1;
    }
    double t0 = wall_ms();
    for (uint32_t r = 0; r < repeats; r++) {
      st = bpath_bio_reconstruct_path_constrained(
          g, src, dst, rules, nrules, no_backtrack, min_conf, path, g->csr.n,
          &plen, &dist);
      if (st != BPATH_BIO_OK)
        break;
    }
    query_ms = (wall_ms() - t0) / (double)repeats;
    free(rules);
  } else if (landmarks_k > 0u) {
    solver_name = "bi_alt_landmarks";
    bpath_bio_landmarks lm;
    double tb = wall_ms();
    st = bpath_bio_landmarks_build(g, (node_t)landmarks_k, &lm);
    build_ms = wall_ms() - tb;
    if (st == BPATH_BIO_OK) {
      double t0 = wall_ms();
      for (uint32_t r = 0; r < repeats; r++) {
        st = bpath_bio_shortest_pathway(g, &lm, src, dst, min_conf, path,
                                        g->csr.n, &plen, &dist);
        if (st != BPATH_BIO_OK)
          break;
      }
      query_ms = (wall_ms() - t0) / (double)repeats;
      bpath_bio_landmarks_free(&lm);
    }
  } else {
    double t0 = wall_ms();
    for (uint32_t r = 0; r < repeats; r++) {
      st = bpath_bio_shortest_pathway(g, NULL, src, dst, min_conf, path,
                                      g->csr.n, &plen, &dist);
      if (st != BPATH_BIO_OK)
        break;
    }
    query_ms = (wall_ms() - t0) / (double)repeats;
  }

  if (st != BPATH_BIO_OK) {
    fprintf(stderr, "pathway failed: %s\n", bpath_bio_status_str(st));
    free(path);
    return 1;
  }

  int found = (plen > 0 && dist < WEIGHT_MAX);
  printf("{\n  \"solver\": ");
  print_json_str(solver_name);
  printf(", \"src\": ");
  print_json_str(src_sym);
  printf(", \"dst\": ");
  print_json_str(dst_sym);
  printf(", \"found\": %s, \"dist\": %.6f, \"prob\": %.6f, "
         "\"hops\": %llu, \"landmark_build_ms\": %.3f, \"query_ms\": %.4f, "
         "\"path\": [",
         found ? "true" : "false", found ? (double)dist : -1.0,
         found ? exp(-(double)dist) : 0.0,
         found ? NODE_U(plen - 1u) : 0ULL, build_ms, query_ms);
  for (node_t i = 0; i < plen; i++) {
    if (i)
      printf(", ");
    print_json_str(sym(g, path[i]));
  }
  printf("]\n}\n");
  free(path);
  return 0;
}

static void print_usage(void) {
  fprintf(stderr,
          "Usage:\n"
          "  bpath_bio_cli panel <graph.bin> <panel.tsv> [--perms N] "
          "[--threads T] [--min-conf P] [--mode guney|disease] [--compact] "
          "[--kernel auto|scalar|swar|swar_pipe|simd128|avx2|avx512] "
          "[--force-heap]\n"
          "  bpath_bio_cli sl <graph.bin> --sources S --effectors E "
          "--candidates C [--bypass-dst D] [--min-conf P] [--threads T]\n"
          "  bpath_bio_cli betweenness <graph.bin> [--sources K] "
          "[--min-conf P] [--threads T] [--top N]\n"
          "  bpath_bio_cli voronoi <graph.bin> --seeds S [--min-conf P] "
          "[--top N]\n"
          "  bpath_bio_cli separation <graph.bin> (--mod-a A --mod-b B | "
          "--panel <panel.tsv>) [--min-conf P]\n"
          "  bpath_bio_cli pathway <graph.bin> <SRC> <DST> [--landmarks K] "
          "[--repeats R] [--forbid-triplets U:V:W,...] [--no-backtrack] "
          "[--depart T --circadian GENE:PEAK_H:AMP,...] [--min-conf P]\n");
}

int main(int argc, char **argv) {
  if (argc < 3) {
    print_usage();
    return 2;
  }

  const char *cmd = argv[1];
  const char *bin_path = argv[2];
  bpath_bio_graph g;
  bpath_bio_status st = bpath_bio_graph_load_bin(bin_path, &g);
  if (st != BPATH_BIO_OK) {
    fprintf(stderr, "Failed to load %s: %s\n", bin_path,
            bpath_bio_status_str(st));
    return 1;
  }

  int rc = 0;
  if (strcmp(cmd, "panel") == 0) {
    if (argc < 4) {
      fprintf(stderr, "panel requires <panel.tsv>\n");
      rc = 2;
    } else {
      const char *tsv = argv[3];
      uint32_t perms = 1000, threads = 0;
      double min_conf = 0.0;
      uint32_t bflags = 0u;
      int use_compact = 0;
      bpath_bio_proximity_mode mode = BPATH_BIO_DC_GUNEY;
      for (int i = 4; i < argc; i++) {
        if (strcmp(argv[i], "--perms") == 0) {
          i++;
          if (i >= argc || !parse_u32_arg(argv[i], &perms)) {
            fprintf(stderr, "invalid or missing value for --perms\n");
            rc = 2;
            break;
          }
        } else if (strcmp(argv[i], "--threads") == 0) {
          i++;
          if (i >= argc || !parse_u32_arg(argv[i], &threads)) {
            fprintf(stderr, "invalid or missing value for --threads\n");
            rc = 2;
            break;
          }
        } else if (strcmp(argv[i], "--min-conf") == 0) {
          i++;
          if (i >= argc || !parse_double_arg(argv[i], &min_conf)) {
            fprintf(stderr, "invalid or missing value for --min-conf\n");
            rc = 2;
            break;
          }
        } else if (strcmp(argv[i], "--mode") == 0) {
          i++;
          if (i >= argc) {
            fprintf(stderr, "missing value for --mode\n");
            rc = 2;
            break;
          }
          const char *m = argv[i];
          if (strcmp(m, "guney") == 0) {
            mode = BPATH_BIO_DC_GUNEY;
          } else if (strcmp(m, "disease") == 0 ||
                     strcmp(m, "disease_centric") == 0) {
            mode = BPATH_BIO_DC_DISEASE_CENTRIC;
          } else {
            fprintf(stderr, "unknown --mode '%s' (use guney or disease)\n", m);
            rc = 2;
            break;
          }
        } else if (strcmp(argv[i], "--kernel") == 0) {
          i++;
          uint32_t kfl = 0u;
          if (i >= argc || !parse_kernel_flag(argv[i], &kfl)) {
            fprintf(stderr, "invalid or unsupported --kernel value\n");
            rc = 2;
            break;
          }
          bflags |= kfl;
        } else if (strcmp(argv[i], "--compact") == 0) {
          use_compact = 1;
        } else if (strcmp(argv[i], "--force-heap") == 0) {
          bflags |= (uint32_t)BPATH_FORCE_HEAP;
        } else {
          fprintf(stderr, "unknown option for panel: %s\n", argv[i]);
          rc = 2;
          break;
        }
      }
      if (rc == 0)
        rc = cmd_panel(&g, tsv, perms, threads, min_conf, bflags, mode,
                       use_compact);
    }
  } else if (strcmp(cmd, "sl") == 0) {
    const char *src = "", *eff = "", *cand = "", *bdst = "";
    double min_conf = 0.0;
    uint32_t threads = 0;
    for (int i = 3; i < argc; i++) {
      if (strcmp(argv[i], "--sources") == 0) {
        i++;
        if (i >= argc) {
          fprintf(stderr, "missing value for --sources\n");
          rc = 2;
          break;
        }
        src = argv[i];
      } else if (strcmp(argv[i], "--effectors") == 0) {
        i++;
        if (i >= argc) {
          fprintf(stderr, "missing value for --effectors\n");
          rc = 2;
          break;
        }
        eff = argv[i];
      } else if (strcmp(argv[i], "--candidates") == 0) {
        i++;
        if (i >= argc) {
          fprintf(stderr, "missing value for --candidates\n");
          rc = 2;
          break;
        }
        cand = argv[i];
      } else if (strcmp(argv[i], "--bypass-dst") == 0) {
        i++;
        if (i >= argc) {
          fprintf(stderr, "missing value for --bypass-dst\n");
          rc = 2;
          break;
        }
        bdst = argv[i];
      } else if (strcmp(argv[i], "--min-conf") == 0) {
        i++;
        if (i >= argc || !parse_double_arg(argv[i], &min_conf)) {
          fprintf(stderr, "invalid or missing value for --min-conf\n");
          rc = 2;
          break;
        }
      } else if (strcmp(argv[i], "--threads") == 0) {
        i++;
        if (i >= argc || !parse_u32_arg(argv[i], &threads)) {
          fprintf(stderr, "invalid or missing value for --threads\n");
          rc = 2;
          break;
        }
      } else {
        fprintf(stderr, "unknown option for sl: %s\n", argv[i]);
        rc = 2;
        break;
      }
    }
    if (rc == 0)
      rc = cmd_sl(&g, src, eff, cand, bdst, min_conf, threads);
  } else if (strcmp(cmd, "betweenness") == 0) {
    uint32_t sample_k = 0, threads = 0, top_k = 25;
    double min_conf = 0.0;
    for (int i = 3; i < argc; i++) {
      if (strcmp(argv[i], "--sources") == 0) {
        i++;
        if (i >= argc || !parse_u32_arg(argv[i], &sample_k)) {
          fprintf(stderr, "invalid or missing value for --sources\n");
          rc = 2;
          break;
        }
      } else if (strcmp(argv[i], "--min-conf") == 0) {
        i++;
        if (i >= argc || !parse_double_arg(argv[i], &min_conf)) {
          fprintf(stderr, "invalid or missing value for --min-conf\n");
          rc = 2;
          break;
        }
      } else if (strcmp(argv[i], "--threads") == 0) {
        i++;
        if (i >= argc || !parse_u32_arg(argv[i], &threads)) {
          fprintf(stderr, "invalid or missing value for --threads\n");
          rc = 2;
          break;
        }
      } else if (strcmp(argv[i], "--top") == 0) {
        i++;
        if (i >= argc || !parse_u32_arg(argv[i], &top_k)) {
          fprintf(stderr, "invalid or missing value for --top\n");
          rc = 2;
          break;
        }
      } else {
        fprintf(stderr, "unknown option for betweenness: %s\n", argv[i]);
        rc = 2;
        break;
      }
    }
    if (rc == 0)
      rc = cmd_betweenness(&g, sample_k, min_conf, threads, top_k);
  } else if (strcmp(cmd, "voronoi") == 0) {
    const char *seeds = "";
    double min_conf = 0.0;
    uint32_t top_k = 20;
    for (int i = 3; i < argc; i++) {
      if (strcmp(argv[i], "--seeds") == 0) {
        i++;
        if (i >= argc) {
          fprintf(stderr, "missing value for --seeds\n");
          rc = 2;
          break;
        }
        seeds = argv[i];
      } else if (strcmp(argv[i], "--min-conf") == 0) {
        i++;
        if (i >= argc || !parse_double_arg(argv[i], &min_conf)) {
          fprintf(stderr, "invalid or missing value for --min-conf\n");
          rc = 2;
          break;
        }
      } else if (strcmp(argv[i], "--top") == 0) {
        i++;
        if (i >= argc || !parse_u32_arg(argv[i], &top_k)) {
          fprintf(stderr, "invalid or missing value for --top\n");
          rc = 2;
          break;
        }
      } else {
        fprintf(stderr, "unknown option for voronoi: %s\n", argv[i]);
        rc = 2;
        break;
      }
    }
    if (rc == 0)
      rc = cmd_voronoi(&g, seeds, min_conf, top_k);
  } else if (strcmp(cmd, "separation") == 0) {
    const char *ma = "", *mb = "", *ptsv = "";
    double min_conf = 0.0;
    for (int i = 3; i < argc; i++) {
      if (strcmp(argv[i], "--mod-a") == 0) {
        i++;
        if (i >= argc) {
          fprintf(stderr, "missing value for --mod-a\n");
          rc = 2;
          break;
        }
        ma = argv[i];
      } else if (strcmp(argv[i], "--mod-b") == 0) {
        i++;
        if (i >= argc) {
          fprintf(stderr, "missing value for --mod-b\n");
          rc = 2;
          break;
        }
        mb = argv[i];
      } else if (strcmp(argv[i], "--panel") == 0) {
        i++;
        if (i >= argc) {
          fprintf(stderr, "missing value for --panel\n");
          rc = 2;
          break;
        }
        ptsv = argv[i];
      } else if (strcmp(argv[i], "--min-conf") == 0) {
        i++;
        if (i >= argc || !parse_double_arg(argv[i], &min_conf)) {
          fprintf(stderr, "invalid or missing value for --min-conf\n");
          rc = 2;
          break;
        }
      } else {
        fprintf(stderr, "unknown option for separation: %s\n", argv[i]);
        rc = 2;
        break;
      }
    }
    if (rc == 0)
      rc = cmd_separation(&g, ma, mb, ptsv, min_conf);
  } else if (strcmp(cmd, "pathway") == 0) {
    if (argc < 5) {
      fprintf(stderr, "pathway requires <SRC> <DST>\n");
      rc = 2;
    } else {
      const char *src_s = argv[3];
      const char *dst_s = argv[4];
      uint32_t lm_k = 0, repeats = 1;
      const char *triplets = "", *circ = "";
      int no_bt = 0;
      double depart_t = 0.0, min_conf = 0.0;
      for (int i = 5; i < argc; i++) {
        if (strcmp(argv[i], "--landmarks") == 0) {
          i++;
          if (i >= argc || !parse_u32_arg(argv[i], &lm_k)) {
            fprintf(stderr, "invalid or missing value for --landmarks\n");
            rc = 2;
            break;
          }
        } else if (strcmp(argv[i], "--repeats") == 0) {
          i++;
          if (i >= argc || !parse_u32_arg(argv[i], &repeats)) {
            fprintf(stderr, "invalid or missing value for --repeats\n");
            rc = 2;
            break;
          }
        } else if (strcmp(argv[i], "--forbid-triplets") == 0) {
          i++;
          if (i >= argc) {
            fprintf(stderr, "missing value for --forbid-triplets\n");
            rc = 2;
            break;
          }
          triplets = argv[i];
        } else if (strcmp(argv[i], "--no-backtrack") == 0) {
          no_bt = 1;
        } else if (strcmp(argv[i], "--depart") == 0) {
          i++;
          if (i >= argc || !parse_double_arg(argv[i], &depart_t)) {
            fprintf(stderr, "invalid or missing value for --depart\n");
            rc = 2;
            break;
          }
        } else if (strcmp(argv[i], "--circadian") == 0) {
          i++;
          if (i >= argc) {
            fprintf(stderr, "missing value for --circadian\n");
            rc = 2;
            break;
          }
          circ = argv[i];
        } else if (strcmp(argv[i], "--min-conf") == 0) {
          i++;
          if (i >= argc || !parse_double_arg(argv[i], &min_conf)) {
            fprintf(stderr, "invalid or missing value for --min-conf\n");
            rc = 2;
            break;
          }
        } else {
          fprintf(stderr, "unknown option for pathway: %s\n", argv[i]);
          rc = 2;
          break;
        }
      }
      if (rc == 0)
        rc = cmd_pathway(&g, src_s, dst_s, lm_k, repeats, triplets, no_bt,
                         depart_t, circ, min_conf);
    }
  } else {
    fprintf(stderr, "Unknown command: %s\n", cmd);
    print_usage();
    rc = 2;
  }

  bpath_bio_graph_free(&g);
  return rc;
}
