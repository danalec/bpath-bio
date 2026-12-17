#define _POSIX_C_SOURCE 200809L

#include "bpath_bio.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double wall_ms(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

static node_t parse_symbol_list(const bpath_bio_graph *g, const char *csv,
                                node_t *out, node_t cap) {
  node_t count = 0;
  char *copy = strdup(csv);
  if (!copy)
    return 0;
  char *save = NULL;
  for (char *tok = strtok_r(copy, ",", &save); tok && count < cap;
       tok = strtok_r(NULL, ",", &save)) {
    while (*tok == ' ' || *tok == '\t')
      tok++;
    node_t id = bpath_bio_find_node(g, tok);
    if (id != NODE_MAX) {
      int dup = 0;
      for (node_t i = 0; i < count; i++)
        if (out[i] == id)
          dup = 1;
      if (!dup)
        out[count++] = id;
    }
  }
  free(copy);
  return count;
}

static void print_json_str(const char *s) {
  putchar('"');
  for (const unsigned char *p = (const unsigned char *)s; p && *p; p++) {
    if (*p == '"' || *p == '\\')
      putchar('\\');
    if (*p >= 0x20)
      putchar((int)*p);
  }
  putchar('"');
}

static const char *sym(const bpath_bio_graph *g, node_t id) {
  if (g->names && id < g->csr.n && g->names[id])
    return g->names[id];
  return "?";
}

// Panel TSV format (one entry per line):
//   DRUG\t<name>\tG1,G2,...
//   DISEASE\t<name>\tD1,D2,...
typedef struct {
  char name[128];
  node_t nodes[256];
  node_t len;
} named_set;

static int cmd_panel(const bpath_bio_graph *g, const char *tsv_path,
                     uint32_t perms, uint32_t threads, double min_conf,
                     uint32_t bflags) {
  FILE *f = fopen(tsv_path, "r");
  if (!f) {
    fprintf(stderr, "cannot open panel TSV: %s\n", tsv_path);
    return 1;
  }
  named_set drugs[128], diseases[128];
  size_t nd = 0, nm = 0;
  char line[4096];
  while (fgets(line, sizeof(line), f)) {
    size_t l = strlen(line);
    while (l > 0 && (line[l - 1] == '\n' || line[l - 1] == '\r'))
      line[--l] = '\0';
    if (l == 0 || line[0] == '#')
      continue;
    char *t1 = strchr(line, '\t');
    if (!t1)
      continue;
    *t1++ = '\0';
    char *t2 = strchr(t1, '\t');
    if (!t2)
      continue;
    *t2++ = '\0';
    if (strcmp(line, "DRUG") == 0 && nd < 128) {
      snprintf(drugs[nd].name, sizeof(drugs[nd].name), "%s", t1);
      drugs[nd].len = parse_symbol_list(g, t2, drugs[nd].nodes, 256);
      if (drugs[nd].len > 0)
        nd++;
    } else if (strcmp(line, "DISEASE") == 0 && nm < 128) {
      snprintf(diseases[nm].name, sizeof(diseases[nm].name), "%s", t1);
      diseases[nm].len = parse_symbol_list(g, t2, diseases[nm].nodes, 256);
      if (diseases[nm].len > 0)
        nm++;
    }
  }
  fclose(f);

  bpath_bio_proximity_opts opts = bpath_bio_proximity_opts_default();
  opts.num_perms = perms;
  opts.num_threads = threads;
  opts.min_confidence = min_conf;
  opts.bpath_flags = bflags;

  double t0 = wall_ms();
  printf("{\n  \"n\": %u, \"m\": %u, \"perms\": %u, \"threads\": %u, "
         "\"force_heap\": %d,\n",
         (unsigned)g->csr.n, (unsigned)g->csr.m, perms, threads,
         (bflags & BPATH_FORCE_HEAP) ? 1 : 0);
  printf("  \"drugs\": [");
  for (size_t i = 0; i < nd; i++) {
    if (i)
      printf(", ");
    printf("{\"name\": ");
    print_json_str(drugs[i].name);
    printf(", \"mapped_targets\": %u}", (unsigned)drugs[i].len);
  }
  printf("],\n  \"diseases\": [");
  for (size_t j = 0; j < nm; j++) {
    if (j)
      printf(", ");
    printf("{\"name\": ");
    print_json_str(diseases[j].name);
    printf(", \"mapped_genes\": %u}", (unsigned)diseases[j].len);
  }
  printf("],\n  \"matrix\": [\n");

  size_t emitted = 0;
  for (size_t i = 0; i < nd; i++) {
    for (size_t j = 0; j < nm; j++) {
      opts.seed = 0xB9A7B10ULL ^ ((uint64_t)(i * 1009u + j + 1u) * 0x9E37ULL);
      bpath_bio_proximity_result res;
      bpath_bio_status st =
          bpath_bio_proximity(g, drugs[i].nodes, NULL, drugs[i].len,
                              diseases[j].nodes, diseases[j].len, &opts, &res,
                              NULL, NULL);
      if (st != BPATH_BIO_OK) {
        fprintf(stderr, "proximity failed (%s x %s): %s\n", drugs[i].name,
                diseases[j].name, bpath_bio_status_str(st));
        return 1;
      }
      if (emitted++)
        printf(",\n");
      printf("    {\"drug\": ");
      print_json_str(drugs[i].name);
      printf(", \"disease\": ");
      print_json_str(diseases[j].name);
      printf(", \"d_c\": %.6f, \"mean_null\": %.6f, \"std_null\": %.6f, "
             "\"z_score\": %.4f, \"p_value\": %.6f, \"reached\": %u, "
             "\"total\": %u, \"ms\": %.3f}",
             res.d_c, res.mean_null, res.std_null, res.z_score, res.empirical_p,
             (unsigned)res.reached_disease, (unsigned)res.total_disease,
             res.elapsed_ms);
    }
  }
  double total_ms = wall_ms() - t0;
  printf("\n  ],\n  \"total_ms\": %.3f\n}\n", total_ms);
  return 0;
}

static int cmd_sl(const bpath_bio_graph *g, const char *src_csv,
                  const char *eff_csv, const char *cand_csv,
                  const char *bypass_dst, double min_conf, uint32_t threads) {
  node_t src[128], eff[128], cand[256];
  node_t ns = parse_symbol_list(g, src_csv, src, 128);
  node_t ne = parse_symbol_list(g, eff_csv, eff, 128);
  node_t nc = parse_symbol_list(g, cand_csv, cand, 256);
  if (ns == 0 || ne == 0 || nc < 2) {
    fprintf(stderr, "sl: insufficient mapped symbols (S=%u E=%u C=%u)\n",
            (unsigned)ns, (unsigned)ne, (unsigned)nc);
    return 1;
  }

  size_t max_pairs = ((size_t)nc * ((size_t)nc - 1u)) / 2u;
  bpath_bio_ko_score *singles =
      (bpath_bio_ko_score *)malloc(sizeof(bpath_bio_ko_score) * (size_t)nc);
  bpath_bio_sl_pair *pairs =
      (bpath_bio_sl_pair *)malloc(sizeof(bpath_bio_sl_pair) * max_pairs);
  size_t npairs = 0;

  double t0 = wall_ms();
  bpath_bio_status st = bpath_bio_synthetic_lethality(
      g, src, ns, eff, ne, cand, nc, min_conf, 20.0, threads, singles, pairs,
      &npairs);
  double elapsed = wall_ms() - t0;
  if (st != BPATH_BIO_OK) {
    fprintf(stderr, "sl failed: %s\n", bpath_bio_status_str(st));
    free(singles);
    free(pairs);
    return 1;
  }

  printf("{\n  \"base_dist\": %.6f, \"base_reached\": %u, \"num_effectors\": "
         "%u, \"num_candidates\": %u, \"num_pairs\": %zu, \"ms\": %.3f,\n",
         singles[0].base_dist, (unsigned)singles[0].base_reached, (unsigned)ne,
         (unsigned)nc, npairs, elapsed);

  printf("  \"singles\": [\n");
  for (node_t i = 0; i < nc; i++) {
    printf("    {\"gene\": ");
    print_json_str(sym(g, singles[i].knocked_out));
    printf(", \"ko_dist\": %.6f, \"delta\": %.6f, \"ko_reached\": %u, "
           "\"lost\": %u}%s\n",
           singles[i].ko_dist, singles[i].delta,
           (unsigned)singles[i].ko_reached, (unsigned)singles[i].lost_targets,
           (i + 1u < nc) ? "," : "");
  }
  printf("  ],\n  \"top_pairs\": [\n");
  size_t show = (npairs < 20u) ? npairs : 20u;
  for (size_t i = 0; i < show; i++) {
    printf("    {\"u\": ");
    print_json_str(sym(g, pairs[i].u));
    printf(", \"v\": ");
    print_json_str(sym(g, pairs[i].v));
    printf(", \"delta_u\": %.6f, \"delta_v\": %.6f, \"delta_uv\": %.6f, "
           "\"synergy\": %.6f, \"ko_reached\": %u}%s\n",
           pairs[i].delta_u, pairs[i].delta_v, pairs[i].delta_uv,
           pairs[i].synergy, (unsigned)pairs[i].ko_reached,
           (i + 1u < show) ? "," : "");
  }
  printf("  ]");

  if (bypass_dst && bypass_dst[0]) {
    node_t dst = bpath_bio_find_node(g, bypass_dst);
    if (dst != NODE_MAX) {
      node_t p0[64], p1[64];
      node_t l0 = 0, l1 = 0;
      weight_t d0 = WEIGHT_MAX, d1 = WEIGHT_MAX;
      bpath_bio_reconstruct_path(g, src, ns, dst, NULL, 0, min_conf, p0, 64,
                                 &l0, &d0);
      // Knock out first interior vertex of baseline path (or top single KO)
      node_t ko_v = (l0 >= 3) ? p0[1] : singles[0].knocked_out;
      bpath_bio_reconstruct_path(g, src, ns, dst, &ko_v, 1, min_conf, p1, 64,
                                 &l1, &d1);
      printf(",\n  \"bypass\": {\"dst\": ");
      print_json_str(bypass_dst);
      printf(", \"knocked_out\": ");
      print_json_str(sym(g, ko_v));
      printf(", \"base_dist\": %.6f, \"base_prob\": %.6f, \"base_path\": [",
             (double)d0, (d0 < WEIGHT_MAX) ? exp(-(double)d0) : 0.0);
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
    }
  }
  printf("\n}\n");

  free(singles);
  free(pairs);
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
  return (x->id < y->id) ? -1 : 1;
}

static int cmd_betweenness(const bpath_bio_graph *g, uint32_t sample_k,
                           double min_conf, uint32_t threads, uint32_t top_k) {
  const node_t n = g->csr.n;
  double *bc = (double *)calloc((size_t)n, sizeof(double));
  node_t *srcs = NULL;
  node_t nsrc = n;
  if (sample_k > 0 && sample_k < n) {
    srcs = (node_t *)malloc(sizeof(node_t) * sample_k);
    // Deterministic stride selection across degree-sorted bin_nodes so all
    // degree strata are proportionally represented.
    for (uint32_t i = 0; i < sample_k; i++) {
      size_t pos = ((size_t)i * (size_t)n) / (size_t)sample_k;
      srcs[i] = g->bin_nodes[pos];
    }
    nsrc = sample_k;
  }

  double t0 = wall_ms();
  bpath_bio_status st =
      bpath_bio_betweenness(g, srcs, nsrc, min_conf, 1, threads, bc);
  double elapsed = wall_ms() - t0;
  free(srcs);
  if (st != BPATH_BIO_OK) {
    fprintf(stderr, "betweenness failed: %s\n", bpath_bio_status_str(st));
    free(bc);
    return 1;
  }

  bc_rank *ord = (bc_rank *)malloc(sizeof(bc_rank) * (size_t)n);
  for (node_t i = 0; i < n; i++) {
    ord[i].id = i;
    ord[i].score = bc[i];
  }
  qsort(ord, (size_t)n, sizeof(bc_rank), cmp_bc_desc);
  if (top_k > n)
    top_k = n;

  printf("{\n  \"n\": %u, \"m\": %u, \"sources_evaluated\": %u, "
         "\"min_confidence\": %.4f, \"threads\": %u, \"ms\": %.3f,\n",
         (unsigned)n, (unsigned)g->csr.m, (unsigned)nsrc, min_conf, threads,
         elapsed);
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

int main(int argc, char **argv) {
  if (argc < 3) {
    fprintf(stderr,
            "Usage:\n"
            "  bpath_bio_cli panel <graph.bin> <panel.tsv> [--perms N] "
            "[--threads T] [--min-conf P] [--force-heap]\n"
            "  bpath_bio_cli sl <graph.bin> --sources S --effectors E "
            "--candidates C [--bypass-dst D] [--min-conf P] [--threads T]\n"
            "  bpath_bio_cli betweenness <graph.bin> [--sources K] "
            "[--min-conf P] [--threads T] [--top N]\n");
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
      for (int i = 4; i < argc; i++) {
        if (strcmp(argv[i], "--perms") == 0 && i + 1 < argc)
          perms = (uint32_t)strtoul(argv[++i], NULL, 10);
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc)
          threads = (uint32_t)strtoul(argv[++i], NULL, 10);
        else if (strcmp(argv[i], "--min-conf") == 0 && i + 1 < argc)
          min_conf = strtod(argv[++i], NULL);
        else if (strcmp(argv[i], "--force-heap") == 0)
          bflags |= BPATH_FORCE_HEAP;
      }
      rc = cmd_panel(&g, tsv, perms, threads, min_conf, bflags);
    }
  } else if (strcmp(cmd, "sl") == 0) {
    const char *src = "", *eff = "", *cand = "", *bdst = "";
    double min_conf = 0.0;
    uint32_t threads = 0;
    for (int i = 3; i < argc; i++) {
      if (strcmp(argv[i], "--sources") == 0 && i + 1 < argc)
        src = argv[++i];
      else if (strcmp(argv[i], "--effectors") == 0 && i + 1 < argc)
        eff = argv[++i];
      else if (strcmp(argv[i], "--candidates") == 0 && i + 1 < argc)
        cand = argv[++i];
      else if (strcmp(argv[i], "--bypass-dst") == 0 && i + 1 < argc)
        bdst = argv[++i];
      else if (strcmp(argv[i], "--min-conf") == 0 && i + 1 < argc)
        min_conf = strtod(argv[++i], NULL);
      else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc)
        threads = (uint32_t)strtoul(argv[++i], NULL, 10);
    }
    rc = cmd_sl(&g, src, eff, cand, bdst, min_conf, threads);
  } else if (strcmp(cmd, "betweenness") == 0) {
    uint32_t sample_k = 0, threads = 0, top_k = 25;
    double min_conf = 0.0;
    for (int i = 3; i < argc; i++) {
      if (strcmp(argv[i], "--sources") == 0 && i + 1 < argc)
        sample_k = (uint32_t)strtoul(argv[++i], NULL, 10);
      else if (strcmp(argv[i], "--min-conf") == 0 && i + 1 < argc)
        min_conf = strtod(argv[++i], NULL);
      else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc)
        threads = (uint32_t)strtoul(argv[++i], NULL, 10);
      else if (strcmp(argv[i], "--top") == 0 && i + 1 < argc)
        top_k = (uint32_t)strtoul(argv[++i], NULL, 10);
    }
    rc = cmd_betweenness(&g, sample_k, min_conf, threads, top_k);
  } else {
    fprintf(stderr, "Unknown command: %s\n", cmd);
    rc = 2;
  }

  bpath_bio_graph_free(&g);
  return rc;
}
