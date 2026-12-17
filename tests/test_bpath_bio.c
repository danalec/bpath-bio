#define _POSIX_C_SOURCE 200809L

#include "bpath_bio.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static int g_fail = 0;

#define CHECK(cond, ...)                                                       \
  do {                                                                         \
    if (!(cond)) {                                                             \
      g_fail++;                                                                \
      fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);                     \
      fprintf(stderr, __VA_ARGS__);                                            \
      fprintf(stderr, "\n");                                                   \
    }                                                                          \
  } while (0)

static int approx(double a, double b, double tol) {
  return fabs(a - b) <= tol * (1.0 + fabs(b));
}

static uint64_t rng_next(uint64_t *s) {
  uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

static void put_u16_le(uint8_t *p, uint16_t v) {
  p[0] = (uint8_t)(v & 0xFFu);
  p[1] = (uint8_t)((v >> 8) & 0xFFu);
}

static void put_u32_le(uint8_t *p, uint32_t v) {
  p[0] = (uint8_t)(v & 0xFFu);
  p[1] = (uint8_t)((v >> 8) & 0xFFu);
  p[2] = (uint8_t)((v >> 16) & 0xFFu);
  p[3] = (uint8_t)((v >> 24) & 0xFFu);
}

static void put_u64_le(uint8_t *p, uint64_t v) {
  for (int i = 0; i < 8; i++)
    p[i] = (uint8_t)((v >> (i * 8)) & 0xFFu);
}

static void put_f64_le(uint8_t *p, double d) {
  uint64_t bits = 0;
  memcpy(&bits, &d, sizeof(bits));
  put_u64_le(p, bits);
}

// Test 1: Maximum-likelihood log-probability equivalence, exact Guney et al.
// (2016) target-averaged proximity, disease-centric mode, directed graphs,
// signed binding-affinity potentials, and confidence cutoffs (including 1.0).
static void test_logprob_and_affinity_proximity(void) {
  printf("1. log-prob ML equivalence, Guney & disease-centric proximity... ");
  // 0 --(0.8)--> 1 --(0.5)--> 2 --(0.9)--> 3
  // 0 --(0.3)--> 3   (direct prob 0.3 vs 0.8*0.5*0.9 = 0.36 -> 0->1->2->3 wins)
  // 2 --(0.2)--> 4
  node_t u[] = {0, 1, 2, 0, 2};
  node_t v[] = {1, 2, 3, 3, 4};
  double p[] = {0.8, 0.5, 0.9, 0.3, 0.2};
  bpath_bio_graph g;
  CHECK(bpath_bio_graph_build(5, u, v, p, 5, 1, &g) == BPATH_BIO_OK, "build");

  // 1a. Disease-centric mode: T={0}, D={3, 4}
  node_t tgt[1] = {0};
  node_t dis[2] = {3, 4};
  bpath_bio_proximity_opts opts = bpath_bio_proximity_opts_default();
  opts.num_perms = 0;
  opts.mode = BPATH_BIO_DC_DISEASE_CENTRIC;
  bpath_bio_proximity_result res;
  weight_t cdist[2];
  node_t cmatch[2];
  CHECK(bpath_bio_proximity(&g, tgt, NULL, 1, dis, 2, &opts, &res, cdist,
                            cmatch) == BPATH_BIO_OK,
        "prox disease-centric");
  double exp_d3 = -log(0.8 * 0.5 * 0.9);
  double exp_d4 = -log(0.8 * 0.5 * 0.2);
  CHECK(approx((double)cdist[0], exp_d3, 1e-12), "d(3)=%g expected %g",
        (double)cdist[0], exp_d3);
  CHECK(approx((double)cdist[1], exp_d4, 1e-12), "d(4)=%g expected %g",
        (double)cdist[1], exp_d4);
  CHECK(approx(res.d_c, 0.5 * (exp_d3 + exp_d4), 1e-12), "d_c mismatch");
  CHECK(cmatch[0] == 0 && cmatch[1] == 0, "root mismatch");

  // 1b. Exact Guney mode (default): T={0, 4}, D={3}
  //   min_{s in D} d(0, s) = d(0, 3) = -ln(0.36)
  //   min_{s in D} d(4, s) = d(4, 3) = -ln(0.2 * 0.9) = -ln(0.18)
  node_t tgt_g[2] = {0, 4};
  node_t dis_g[1] = {3};
  bpath_bio_proximity_opts gopts = bpath_bio_proximity_opts_default();
  gopts.num_perms = 0;
  CHECK(gopts.mode == BPATH_BIO_DC_GUNEY, "default mode should be GUNEY");
  CHECK(bpath_bio_proximity(&g, tgt_g, NULL, 2, dis_g, 1, &gopts, &res, cdist,
                            cmatch) == BPATH_BIO_OK,
        "prox guney");
  double exp_g0 = -log(0.36);
  double exp_g4 = -log(0.18);
  CHECK(approx((double)cdist[0], exp_g0, 1e-12), "guney d(0,3)");
  CHECK(approx((double)cdist[1], exp_g4, 1e-12), "guney d(4,3)");
  CHECK(approx(res.d_c, 0.5 * (exp_g0 + exp_g4), 1e-12), "guney d_c");
  CHECK(cmatch[0] == 3 && cmatch[1] == 3, "guney match");
  CHECK(res.reached_count == 2 && res.total_count == 2, "guney counts");

  // 1c. Guney mode with signed potentials: d0(0)=0, d0(4)=-0.5
  weight_t gpot[2] = {0.0, -0.5};
  CHECK(bpath_bio_proximity(&g, tgt_g, gpot, 2, dis_g, 1, &gopts, &res, cdist,
                            cmatch) == BPATH_BIO_OK,
        "prox guney affinity");
  CHECK(approx((double)cdist[1], exp_g4 - 0.5, 1e-12), "guney pot[1]");
  CHECK(approx(res.d_c, 0.5 * (exp_g0 + exp_g4 - 0.5), 1e-12), "guney pot d_c");

  // 1d. Confidence cutoff tau = 0.25 (disease-centric): 3 reached (0.36), 4 pruned (0.08)
  opts.min_confidence = 0.25;
  opts.unreached_penalty = 10.0;
  CHECK(bpath_bio_proximity(&g, tgt, NULL, 1, dis, 2, &opts, &res, NULL,
                            NULL) == BPATH_BIO_OK,
        "prox cutoff");
  CHECK(res.reached_count == 1, "expected 1 reached, got %llu",
        NODE_U(res.reached_count));
  CHECK(approx(res.d_c, 0.5 * (exp_d3 + 10.0), 1e-12), "cutoff d_c");

  // 1e. Boundary confidence cutoff tau = 1.0 (budget = 0.0 -> only exact self-overlap)
  opts.min_confidence = 1.0;
  CHECK(bpath_bio_proximity(&g, tgt, NULL, 1, dis, 2, &opts, &res, NULL,
                            NULL) == BPATH_BIO_OK,
        "prox tau=1");
  CHECK(res.reached_count == 0, "tau=1 should reach 0 disjoint nodes");
  CHECK(approx(res.d_c, 10.0, 1e-12), "tau=1 penalty");

  // 1f. Signed potentials in disease-centric mode: target 4 with d0=-1.0 beats target 0
  node_t tgt2[2] = {0, 4};
  weight_t pot2[2] = {0.0, -1.0};
  node_t dis2[1] = {2};
  opts.min_confidence = 0.0;
  CHECK(bpath_bio_proximity(&g, tgt2, pot2, 2, dis2, 1, &opts, &res, cdist,
                            cmatch) == BPATH_BIO_OK,
        "signed affinity");
  CHECK(cmatch[0] == 4, "expected signed target 4 to win, got %llu",
        NODE_U(cmatch[0]));
  CHECK(approx((double)cdist[0], -1.0 - log(0.2), 1e-12), "signed d_c");

  bpath_bio_graph_free(&g);

  // 1g. Directed graph Guney proximity: 0 -> 1 -> 2 (only forward, not backward)
  node_t du[] = {0, 1};
  node_t dv[] = {1, 2};
  double dp[] = {0.5, 0.5};
  bpath_bio_graph dg;
  CHECK(bpath_bio_graph_build(3, du, dv, dp, 2, 0, &dg) == BPATH_BIO_OK,
        "build directed");
  node_t dt[2] = {0, 2};
  node_t dd[1] = {1};
  gopts.unreached_penalty = 15.0;
  CHECK(bpath_bio_proximity(&dg, dt, NULL, 2, dd, 1, &gopts, &res, cdist,
                            cmatch) == BPATH_BIO_OK,
        "directed guney");
  // 0->1 has dist -ln(0.5); 2 cannot reach 1 in directed graph!
  CHECK(res.reached_count == 1, "directed guney reached=%llu",
        NODE_U(res.reached_count));
  CHECK(approx((double)cdist[0], -log(0.5), 1e-12), "directed 0->1");
  CHECK(cdist[1] == WEIGHT_MAX && cmatch[1] == NODE_MAX,
        "directed 2->1 unreachable");
  CHECK(approx(res.d_c, 0.5 * (-log(0.5) + 15.0), 1e-12), "directed d_c");
  bpath_bio_graph_free(&dg);
  printf("done\n");
}

// Test 2: Thread-count determinism of Monte Carlo permutation Z-score
// (1T vs 4T must be bit-identical in both GUNEY and DISEASE_CENTRIC modes).
static void test_permutation_determinism(void) {
  printf("2. multi-thread permutation determinism & Z-score... ");
  // Build 400-node graph with 20 equal-degree 10-node pathway modules embedded
  // in a sparse ring + chords so degree-matched permutations sample across
  // distinct modules while {0,1,2} -> {3,4,5,6} sits inside one tight module.
  const node_t n = 400;
  node_t u[3000], v[3000];
  double p[3000];
  size_t m = 0;
  for (node_t i = 0; i < n; i++) {
    u[m] = i;
    v[m] = (i + 1) % n;
    p[m++] = 0.15;
    u[m] = i;
    v[m] = (i + 23) % n;
    p[m++] = 0.12;
  }
  for (node_t blk = 0; blk < 20; blk++) {
    node_t base = blk * 20u;
    for (node_t i = 0; i < 10; i++) {
      for (node_t j = i + 1; j < 10; j++) {
        u[m] = base + i;
        v[m] = base + j;
        p[m++] = 0.95;
      }
    }
  }
  bpath_bio_graph g;
  CHECK(bpath_bio_graph_build(n, u, v, p, m, 1, &g) == BPATH_BIO_OK, "build");

  node_t tgt[4] = {0, 1, 2, 7};
  node_t dis[4] = {3, 4, 5, 6};
  bpath_bio_proximity_mode modes[2] = {BPATH_BIO_DC_GUNEY,
                                       BPATH_BIO_DC_DISEASE_CENTRIC};
  double z_guney = 0.0;
  for (int mi = 0; mi < 2; mi++) {
    bpath_bio_proximity_opts o = bpath_bio_proximity_opts_default();
    o.mode = modes[mi];
    o.num_perms = 200;
    o.num_threads = 1;
    o.seed = 0x12345678ULL;
    bpath_bio_proximity_result r1, r4, rh;
    CHECK(bpath_bio_proximity(&g, tgt, NULL, 4, dis, 4, &o, &r1, NULL, NULL) ==
              BPATH_BIO_OK,
          "1T mode=%d", mi);
    o.num_threads = 4;
    CHECK(bpath_bio_proximity(&g, tgt, NULL, 4, dis, 4, &o, &r4, NULL, NULL) ==
              BPATH_BIO_OK,
          "4T mode=%d", mi);
    o.bpath_flags = BPATH_FORCE_HEAP;
    CHECK(bpath_bio_proximity(&g, tgt, NULL, 4, dis, 4, &o, &rh, NULL, NULL) ==
              BPATH_BIO_OK,
          "heap mode=%d", mi);
    CHECK(r1.d_c == r4.d_c && r1.mean_null == r4.mean_null &&
              r1.std_null == r4.std_null && r1.z_score == r4.z_score &&
              r1.empirical_p == r4.empirical_p,
          "1T vs 4T non-deterministic (mode=%d)", mi);
    CHECK(approx(r1.z_score, rh.z_score, 1e-10), "bpath vs heap Z (mode=%d)",
          mi);
    CHECK(r1.z_score < -2.0, "expected strong negative Z (mode=%d), got %g", mi,
          r1.z_score);
    if (mi == 0)
      z_guney = r1.z_score;
  }

  bpath_bio_graph_free(&g);
  printf("done (Guney Z=%.2f)\n", z_guney);
}

// Test 3: Bypass / escape pathway, truncation error contract & Synthetic Lethality.
static void test_bypass_and_synthetic_lethality(void) {
  printf("3. bypass escape pathway, truncation & synthetic lethality... ");
  node_t u[] = {0, 1, 0, 2, 0};
  node_t v[] = {1, 4, 2, 4, 3};
  double p[] = {0.9, 0.9, 0.8, 0.8, 0.7};
  bpath_bio_graph g;
  CHECK(bpath_bio_graph_build(5, u, v, p, 5, 1, &g) == BPATH_BIO_OK, "build");

  node_t src[1] = {0}, eff[1] = {4}, cand[3] = {1, 2, 3};
  node_t path[16];
  node_t plen = 0;
  weight_t dist = 0;
  CHECK(bpath_bio_reconstruct_path(&g, src, 1, 4, NULL, 0, 0.0, path, 16, &plen,
                                   &dist) == BPATH_BIO_OK,
        "base path");
  CHECK(plen == 3 && path[0] == 0 && path[1] == 1 && path[2] == 4,
        "expected 0->1->4");

  // Truncation check: cap=2 < len=3 must return BPATH_BIO_ERR_TRUNCATED and
  // report full required length (3) in *path_len_out.
  node_t small_path[2] = {99, 99};
  CHECK(bpath_bio_reconstruct_path(&g, src, 1, 4, NULL, 0, 0.0, small_path, 2,
                                   &plen, &dist) == BPATH_BIO_ERR_TRUNCATED,
        "expected truncated");
  CHECK(plen == 3, "expected required len=3, got %llu", NODE_U(plen));
  CHECK(small_path[0] == 0 && small_path[1] == 1, "expected prefix 0,1");

  // NULL path_out query returns required length + TRUNCATED.
  CHECK(bpath_bio_reconstruct_path(&g, src, 1, 4, NULL, 0, 0.0, NULL, 0, &plen,
                                   &dist) == BPATH_BIO_ERR_TRUNCATED,
        "expected truncated on NULL path_out");
  CHECK(plen == 3, "expected len=3 on NULL query");

  node_t ko1 = 1;
  CHECK(bpath_bio_reconstruct_path(&g, src, 1, 4, &ko1, 1, 0.0, path, 16, &plen,
                                   &dist) == BPATH_BIO_OK,
        "escape path");
  CHECK(plen == 3 && path[0] == 0 && path[1] == 2 && path[2] == 4,
        "expected escape 0->2->4");
  CHECK(approx((double)dist, -2.0 * log(0.8), 1e-12), "escape dist");

  bpath_bio_ko_score singles[3];
  bpath_bio_sl_pair pairs[3];
  size_t np = 0;
  CHECK(bpath_bio_synthetic_lethality(&g, src, 1, eff, 1, cand, 3, 0.0, 20.0, 2,
                                      singles, pairs, &np) == BPATH_BIO_OK,
        "sl");
  CHECK(np == 3, "expected 3 pairs");
  for (int i = 0; i < 3; i++)
    CHECK(singles[i].delta >= -1e-12, "ko monotone");
  // Sorted descending by synergy
  for (size_t i = 1; i < np; i++)
    CHECK(pairs[i - 1].synergy >= pairs[i].synergy - 1e-12, "sl sort order");
  CHECK((pairs[0].u == 1 && pairs[0].v == 2) ||
            (pairs[0].u == 2 && pairs[0].v == 1),
        "expected top SL pair (1,2)");
  CHECK(pairs[0].synergy > 19.0 && pairs[0].ko_reached == 0,
        "expected synergy > 19, got %g", pairs[0].synergy);

  bpath_bio_graph_free(&g);
  printf("done (top synergy=%.2f)\n", pairs[0].synergy);
}

// Test 4: Exact Parallel Brandes Betweenness (bit-identical across threads,
// directed, confidence-bounded, and zero-weight rejection).
static void test_brandes_betweenness(void) {
  printf("4. Brandes betweenness (bit-identical, directed, bounded, p=1)... ");
  node_t u[] = {0, 0, 1, 2, 3};
  node_t v[] = {1, 2, 3, 3, 4};
  double p[] = {0.8, 0.8, 0.8, 0.8, 0.8};
  bpath_bio_graph g;
  CHECK(bpath_bio_graph_build(5, u, v, p, 5, 1, &g) == BPATH_BIO_OK, "build");

  double bc1[5], bc2[5], bc4[5];
  CHECK(bpath_bio_betweenness(&g, NULL, 0, 0.0, 1, 1, bc1) == BPATH_BIO_OK,
        "bc 1T");
  CHECK(bpath_bio_betweenness(&g, NULL, 0, 0.0, 1, 2, bc2) == BPATH_BIO_OK,
        "bc 2T");
  CHECK(bpath_bio_betweenness(&g, NULL, 0, 0.0, 1, 4, bc4) == BPATH_BIO_OK,
        "bc 4T");

  double expected[5] = {0.5, 1.0, 1.0, 3.5, 0.0};
  for (int i = 0; i < 5; i++) {
    CHECK(approx(bc1[i], expected[i], 1e-12), "bc1[%d]=%g expected %g", i,
          bc1[i], expected[i]);
    CHECK(bc1[i] == bc2[i] && bc1[i] == bc4[i], "bc not bit-identical");
  }

  // Confidence-bounded Brandes: tau = 0.70 -> max 1 hop (0.8 >= 0.7, 0.64 < 0.7)
  // No multi-hop shortest paths exist within budget -> all betweenness == 0!
  double bc_cut[5];
  CHECK(bpath_bio_betweenness(&g, NULL, 0, 0.70, 1, 2, bc_cut) == BPATH_BIO_OK,
        "bc cutoff");
  for (int i = 0; i < 5; i++)
    CHECK(bc_cut[i] == 0.0, "expected 0 betweenness at 1-hop cutoff");
  bpath_bio_graph_free(&g);

  // Directed Brandes: 0 -> 1 -> 2 -> 3 (line of 4)
  // Shortest paths with interior nodes:
  //   0->2 via 1 (+1 to 1)
  //   0->3 via 1,2 (+1 to 1, +1 to 2)
  //   1->3 via 2 (+1 to 2)
  // Directed betweenness: [0, 2, 2, 0]
  node_t du[] = {0, 1, 2};
  node_t dv[] = {1, 2, 3};
  double dp[] = {0.8, 0.8, 0.8};
  bpath_bio_graph dg;
  CHECK(bpath_bio_graph_build(4, du, dv, dp, 3, 0, &dg) == BPATH_BIO_OK,
        "build directed");
  double dbc[4];
  CHECK(bpath_bio_betweenness(&dg, NULL, 0, 0.0, 0, 2, dbc) == BPATH_BIO_OK,
        "directed bc");
  double dexp[4] = {0.0, 2.0, 2.0, 0.0};
  for (int i = 0; i < 4; i++)
    CHECK(approx(dbc[i], dexp[i], 1e-12), "dbc[%d]=%g expected %g", i, dbc[i],
          dexp[i]);
  bpath_bio_graph_free(&dg);

  // Zero-weight (p = 1.0) edge must be rejected by Brandes (DAG acyclicity)
  double zp[] = {1.0, 0.8, 0.8};
  bpath_bio_graph zg;
  CHECK(bpath_bio_graph_build(4, du, dv, zp, 3, 1, &zg) == BPATH_BIO_OK,
        "build p=1");
  CHECK(zg.has_zero_weight == 1, "has_zero_weight flag");
  CHECK(bpath_bio_betweenness(&zg, NULL, 0, 0.0, 1, 1, dbc) ==
            BPATH_BIO_ERR_BAD_PROB,
        "expected BAD_PROB for p=1 Brandes");
  bpath_bio_graph_free(&zg);
  printf("done\n");
}

// Test 5: Binary loader (memory + disk), O(1) symbol hash table, and malformed
// input rejection.
static void test_binary_loader_and_symbol_lookup(void) {
  printf("5. binary loader, symbol hash table & malformed rejection... ");
  // Build valid BPBIO001 buffer: n=3, m=2, flags=3 (names + undirected)
  // edges: (0,1,0.8), (1,2,0.5), names: "TP53", "MDM2", "EGFR"
  const char *names[3] = {"TP53", "MDM2", "EGFR"};
  size_t names_bytes = 0;
  for (int i = 0; i < 3; i++)
    names_bytes += 2u + strlen(names[i]);
  size_t total = 24u + 2u * 16u + names_bytes;
  uint8_t *buf = (uint8_t *)malloc(total);
  CHECK(buf != NULL, "malloc");

  memcpy(buf, "BPBIO001", 8);
  put_u32_le(buf + 8, 3u);
  put_u64_le(buf + 12, 2u);
  put_u32_le(buf + 20, 3u);
  put_u32_le(buf + 24, 0u);
  put_u32_le(buf + 28, 1u);
  put_u32_le(buf + 32, 1u);
  put_u32_le(buf + 36, 2u);
  put_f64_le(buf + 40, 0.8);
  put_f64_le(buf + 48, 0.5);
  size_t pos = 56u;
  for (int i = 0; i < 3; i++) {
    uint16_t sl = (uint16_t)strlen(names[i]);
    put_u16_le(buf + pos, sl);
    pos += 2u;
    memcpy(buf + pos, names[i], sl);
    pos += sl;
  }
  CHECK(pos == total, "packed size");

  bpath_bio_graph g;
  CHECK(bpath_bio_graph_load_mem(buf, total, &g) == BPATH_BIO_OK, "load_mem");
  CHECK(g.csr.n == 3 && g.csr.m == 4 && g.is_undirected == 1, "graph shape");
  CHECK(bpath_bio_find_node(&g, "TP53") == 0, "find TP53");
  CHECK(bpath_bio_find_node(&g, "MDM2") == 1, "find MDM2");
  CHECK(bpath_bio_find_node(&g, "EGFR") == 2, "find EGFR");
  CHECK(bpath_bio_find_node(&g, "NOPE") == NODE_MAX, "find missing");
  bpath_bio_graph_free(&g);

  // Round-trip through disk file
  char tmpl[] = "/tmp/bpath_bio_test_XXXXXX";
  int fd = mkstemp(tmpl);
  CHECK(fd >= 0, "mkstemp");
  if (fd >= 0) {
    ssize_t wr = write(fd, buf, total);
    CHECK(wr == (ssize_t)total, "write");
    close(fd);
    CHECK(bpath_bio_graph_load_bin(tmpl, &g) == BPATH_BIO_OK, "load_bin");
    CHECK(bpath_bio_find_node(&g, "MDM2") == 1, "disk find MDM2");
    bpath_bio_graph_free(&g);
    unlink(tmpl);
  }

  // Malformed inputs
  CHECK(bpath_bio_graph_load_mem(buf, 10, &g) == BPATH_BIO_ERR_IO, "short");
  CHECK(bpath_bio_graph_load_mem(buf, total - 1, &g) == BPATH_BIO_ERR_IO,
        "truncated name");

  uint8_t *bad = (uint8_t *)malloc(total + 4u);
  CHECK(bad != NULL, "malloc bad");
  memcpy(bad, buf, total);
  bad[total] = 0;
  CHECK(bpath_bio_graph_load_mem(bad, total + 1u, &g) == BPATH_BIO_ERR_IO,
        "trailing garbage");

  memcpy(bad, buf, total);
  bad[0] = 'X';
  CHECK(bpath_bio_graph_load_mem(bad, total, &g) == BPATH_BIO_ERR_IO,
        "bad magic");

  memcpy(bad, buf, total);
  put_u32_le(bad + 20, 7u); // unknown flag bit
  CHECK(bpath_bio_graph_load_mem(bad, total, &g) == BPATH_BIO_ERR_IO,
        "bad flags");

  memcpy(bad, buf, total);
  put_u64_le(bad + 12, 0x100000000ULL); // OOM trap m64
  CHECK(bpath_bio_graph_load_mem(bad, total, &g) == BPATH_BIO_ERR_IO,
        "huge m64");

  // OOM trap: 24-byte nameless header with huge n32 and m=0 (libFuzzer regression)
  uint8_t oom_hdr[24];
  memcpy(oom_hdr, "BPBIO001", 8);
  put_u32_le(oom_hdr + 8, 0x43000000u);
  put_u64_le(oom_hdr + 12, 0ULL);
  put_u32_le(oom_hdr + 20, 0u);
  CHECK(bpath_bio_graph_load_mem(oom_hdr, sizeof(oom_hdr), &g) ==
            BPATH_BIO_ERR_IO,
        "huge nameless n32 OOM trap");

  memcpy(bad, buf, total);
  put_f64_le(bad + 40, NAN);
  CHECK(bpath_bio_graph_load_mem(bad, total, &g) == BPATH_BIO_ERR_BAD_PROB,
        "NaN prob");

  memcpy(bad, buf, total);
  bad[58] = '\0'; // embedded NUL inside "TP53"
  CHECK(bpath_bio_graph_load_mem(bad, total, &g) == BPATH_BIO_ERR_IO,
        "embedded NUL");

  free(bad);
  free(buf);
  printf("done\n");
}

// Test 6: API error paths, duplicates, invalid options.
static void test_error_paths_and_duplicates(void) {
  printf("6. API error paths, duplicates & option validation... ");
  node_t u[] = {0, 1, 2};
  node_t v[] = {1, 2, 3};
  double p[] = {0.8, 0.8, 0.8};
  bpath_bio_graph g;
  CHECK(bpath_bio_graph_build(4, u, v, p, 3, 1, &g) == BPATH_BIO_OK, "build");

  bpath_bio_proximity_result res;
  bpath_bio_proximity_opts opts = bpath_bio_proximity_opts_default();
  opts.num_perms = 10;

  // Duplicate target IDs must be rejected (prevents OOB in sampler + bias)
  node_t dup_t[2] = {0, 0};
  node_t ok_d[1] = {3};
  CHECK(bpath_bio_proximity(&g, dup_t, NULL, 2, ok_d, 1, &opts, &res, NULL,
                            NULL) == BPATH_BIO_ERR_DUPLICATE,
        "dup targets");
  node_t ok_t[1] = {0};
  node_t dup_d[2] = {2, 2};
  CHECK(bpath_bio_proximity(&g, ok_t, NULL, 1, dup_d, 2, &opts, &res, NULL,
                            NULL) == BPATH_BIO_ERR_DUPLICATE,
        "dup disease");

  // Invalid options
  opts.min_confidence = -0.1;
  CHECK(bpath_bio_proximity(&g, ok_t, NULL, 1, ok_d, 1, &opts, &res, NULL,
                            NULL) == BPATH_BIO_ERR_BAD_PROB,
        "neg min_conf");
  opts.min_confidence = NAN;
  CHECK(bpath_bio_proximity(&g, ok_t, NULL, 1, ok_d, 1, &opts, &res, NULL,
                            NULL) == BPATH_BIO_ERR_BAD_PROB,
        "NaN min_conf");
  opts = bpath_bio_proximity_opts_default();
  opts.unreached_penalty = NAN;
  CHECK(bpath_bio_proximity(&g, ok_t, NULL, 1, ok_d, 1, &opts, &res, NULL,
                            NULL) == BPATH_BIO_ERR_BAD_OPT,
        "NaN penalty");
  opts = bpath_bio_proximity_opts_default();
  weight_t bad_pot[1] = {(weight_t)INFINITY};
  CHECK(bpath_bio_proximity(&g, ok_t, bad_pot, 1, ok_d, 1, &opts, &res, NULL,
                            NULL) == BPATH_BIO_ERR_BAD_OPT,
        "Inf potential");

  // NULL ko with len_ko > 0
  node_t plen = 0;
  weight_t dist = 0;
  CHECK(bpath_bio_reconstruct_path(&g, ok_t, 1, 3, NULL, 1, 0.0, NULL, 0, &plen,
                                   &dist) == BPATH_BIO_ERR_NULL_ARG,
        "NULL ko");

  // Duplicate sources in Brandes
  double bc[4];
  CHECK(bpath_bio_betweenness(&g, dup_t, 2, 0.0, 1, 1, bc) ==
            BPATH_BIO_ERR_DUPLICATE,
        "dup bc sources");

  // Duplicate candidates in knockouts
  bpath_bio_ko_score sc[2];
  CHECK(bpath_bio_screen_knockouts(&g, ok_t, 1, ok_d, 1, dup_t, 2, 0.0, 20.0, 1,
                                   sc) == BPATH_BIO_ERR_DUPLICATE,
        "dup ko cand");

  bpath_bio_graph_free(&g);
  printf("done\n");
}

// Reference O(V^3) Floyd-Warshall + reference Brandes oracle for property tests
static void test_randomized_oracle_properties(void) {
  printf("7. randomized property tests vs reference FW/Brandes oracle... ");
  uint64_t rng = 0xCAFEBABE12345678ULL;
  for (int trial = 0; trial < 20; trial++) {
    int undirected = (trial % 2 == 0);
    node_t n = 10u + (node_t)(rng_next(&rng) % 14u); // 10..23 nodes
    size_t max_m = (size_t)n * 3u;
    node_t *eu = (node_t *)malloc(sizeof(node_t) * max_m);
    node_t *ev = (node_t *)malloc(sizeof(node_t) * max_m);
    double *ep = (double *)malloc(sizeof(double) * max_m);
    double *adj = (double *)malloc(sizeof(double) * (size_t)n * (size_t)n);
    double *fw = (double *)malloc(sizeof(double) * (size_t)n * (size_t)n);
    CHECK(eu && ev && ep && adj && fw, "alloc oracle");

    for (size_t i = 0; i < (size_t)n * (size_t)n; i++)
      adj[i] = INFINITY;
    for (node_t i = 0; i < n; i++)
      adj[(size_t)i * n + i] = 0.0;

    for (size_t e = 0; e < max_m; e++) {
      eu[e] = (node_t)(rng_next(&rng) % n);
      ev[e] = (node_t)(rng_next(&rng) % n);
      // Discrete probabilities in {0.2, 0.3, ..., 0.9} so tied shortest paths
      // occur frequently and test Brandes DAG counting!
      ep[e] = 0.2 + 0.1 * (double)(rng_next(&rng) % 8u);
      if (eu[e] != ev[e]) {
        double w = -log(ep[e]);
        if (w < adj[(size_t)eu[e] * n + ev[e]])
          adj[(size_t)eu[e] * n + ev[e]] = w;
        if (undirected && w < adj[(size_t)ev[e] * n + eu[e]])
          adj[(size_t)ev[e] * n + eu[e]] = w;
      }
    }

    memcpy(fw, adj, sizeof(double) * (size_t)n * (size_t)n);
    for (node_t k = 0; k < n; k++)
      for (node_t i = 0; i < n; i++)
        for (node_t j = 0; j < n; j++)
          if (fw[(size_t)i * n + k] + fw[(size_t)k * n + j] <
              fw[(size_t)i * n + j])
            fw[(size_t)i * n + j] =
                fw[(size_t)i * n + k] + fw[(size_t)k * n + j];

    bpath_bio_graph g;
    CHECK(bpath_bio_graph_build(n, eu, ev, ep, max_m, undirected, &g) ==
              BPATH_BIO_OK,
          "oracle build");

    // Verify Guney & Disease-centric proximity against FW oracle
    node_t tgt[3] = {0, 1, 2};
    node_t dis[4] = {3, 4, 5, 6};
    double pen = 20.0;
    double ref_guney = 0.0;
    for (int i = 0; i < 3; i++) {
      double best = INFINITY;
      for (int j = 0; j < 4; j++) {
        double d = fw[(size_t)tgt[i] * n + dis[j]];
        if (d < best)
          best = d;
      }
      ref_guney += isfinite(best) ? best : pen;
    }
    ref_guney /= 3.0;

    double ref_dis = 0.0;
    for (int j = 0; j < 4; j++) {
      double best = INFINITY;
      for (int i = 0; i < 3; i++) {
        double d = fw[(size_t)tgt[i] * n + dis[j]];
        if (d < best)
          best = d;
      }
      ref_dis += isfinite(best) ? best : pen;
    }
    ref_dis /= 4.0;

    bpath_bio_proximity_opts o = bpath_bio_proximity_opts_default();
    o.num_perms = 0;
    o.unreached_penalty = pen;
    bpath_bio_proximity_result r;
    o.mode = BPATH_BIO_DC_GUNEY;
    CHECK(bpath_bio_proximity(&g, tgt, NULL, 3, dis, 4, &o, &r, NULL, NULL) ==
              BPATH_BIO_OK,
          "oracle guney");
    CHECK(approx(r.d_c, ref_guney, 1e-11),
          "trial=%d guney=%g ref=%g", trial, r.d_c, ref_guney);

    o.mode = BPATH_BIO_DC_DISEASE_CENTRIC;
    CHECK(bpath_bio_proximity(&g, tgt, NULL, 3, dis, 4, &o, &r, NULL, NULL) ==
              BPATH_BIO_OK,
          "oracle dis");
    CHECK(approx(r.d_c, ref_dis, 1e-11),
          "trial=%d dis=%g ref=%g", trial, r.d_c, ref_dis);

    // Verify Brandes 1T == 4T bit-identically AND matches exact FW shortest-path
    // DAG count oracle!
    double *bc1 = (double *)calloc((size_t)n, sizeof(double));
    double *bc4 = (double *)calloc((size_t)n, sizeof(double));
    double *bcref = (double *)calloc((size_t)n, sizeof(double));
    CHECK(bpath_bio_betweenness(&g, NULL, 0, 0.0, undirected, 1, bc1) ==
              BPATH_BIO_OK,
          "oracle bc1");
    CHECK(bpath_bio_betweenness(&g, NULL, 0, 0.0, undirected, 4, bc4) ==
              BPATH_BIO_OK,
          "oracle bc4");
    CHECK(memcmp(bc1, bc4, sizeof(double) * (size_t)n) == 0,
          "trial=%d Brandes 1T != 4T bit-exact", trial);

    // Compute exact reference betweenness from FW distances
    for (node_t s = 0; s < n; s++) {
      // Order vertices by increasing fw[s, v]
      node_t ord[32];
      node_t cnt = 0;
      for (node_t v = 0; v < n; v++)
        if (isfinite(fw[(size_t)s * n + v]))
          ord[cnt++] = v;
      for (node_t i = 0; i < cnt; i++) {
        for (node_t j = i + 1; j < cnt; j++) {
          if (fw[(size_t)s * n + ord[j]] < fw[(size_t)s * n + ord[i]]) {
            node_t tmp = ord[i];
            ord[i] = ord[j];
            ord[j] = tmp;
          }
        }
      }
      double sig[32] = {0}, dep[32] = {0};
      sig[s] = 1.0;
      for (node_t i = 0; i < cnt; i++) {
        node_t x = ord[i];
        double dx = fw[(size_t)s * n + x];
        for (node_t y = 0; y < n; y++) {
          if (x == y || !isfinite(adj[(size_t)x * n + y]))
            continue;
          double dy = fw[(size_t)s * n + y];
          if (isfinite(dy) && dy > dx &&
              fabs(dx + adj[(size_t)x * n + y] - dy) <= 1e-9 * (1.0 + dy))
            sig[y] += sig[x];
        }
      }
      for (node_t ri = cnt; ri > 0; ri--) {
        node_t x = ord[ri - 1u];
        double dx = fw[(size_t)s * n + x];
        for (node_t y = 0; y < n; y++) {
          if (x == y || !isfinite(adj[(size_t)x * n + y]))
            continue;
          double dy = fw[(size_t)s * n + y];
          if (isfinite(dy) && dy > dx &&
              fabs(dx + adj[(size_t)x * n + y] - dy) <= 1e-9 * (1.0 + dy) &&
              sig[y] > 0.0)
            dep[x] += (sig[x] / sig[y]) * (1.0 + dep[y]);
        }
        if (x != s)
          bcref[x] += dep[x];
      }
    }
    if (undirected) {
      for (node_t i = 0; i < n; i++)
        bcref[i] *= 0.5;
    }
    for (node_t i = 0; i < n; i++) {
      CHECK(approx(bc1[i], bcref[i], 1e-9),
            "trial=%d bc[%u]=%g ref=%g", trial, (unsigned)i, bc1[i], bcref[i]);
    }

    free(bc1);
    free(bc4);
    free(bcref);
    bpath_bio_graph_free(&g);
    free(eu);
    free(ev);
    free(ep);
    free(adj);
    free(fw);
  }
  printf("done\n");
}

int main(void) {
  test_logprob_and_affinity_proximity();
  test_permutation_determinism();
  test_bypass_and_synthetic_lethality();
  test_brandes_betweenness();
  test_binary_loader_and_symbol_lookup();
  test_error_paths_and_duplicates();
  test_randomized_oracle_properties();
  if (g_fail) {
    fprintf(stderr, "TOTAL FAILURES: %d\n", g_fail);
    return 1;
  }
  printf("ALL bpath-bio TESTS PASSED!\n");
  return 0;
}
