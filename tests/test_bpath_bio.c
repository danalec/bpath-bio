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

// Test 8: runtime SIMD kernel detection & 8 B/arc float32 compact
// mode parity + multi-thread determinism.
static void test_compact_mode_and_kernel_dispatch(void) {
  printf("8. runtime SIMD kernel & 8 B/arc float32 compact proximity... ");
  const char *kstr = bpath_bio_detected_kernel_str();
  CHECK(kstr != NULL && strlen(kstr) > 0, "detected kernel string empty");
  CHECK(strcmp(kstr, "scalar") == 0 || strcmp(kstr, "swar") == 0 ||
            strcmp(kstr, "swar_pipe") == 0 || strcmp(kstr, "simd128") == 0 ||
            strcmp(kstr, "avx2") == 0 || strcmp(kstr, "avx512") == 0,
        "unexpected kernel name '%s'", kstr ? kstr : "(null)");

  const node_t n = 120;
  node_t u[600], v[600];
  double p[600];
  size_t m = 0;
  uint64_t rng = 0xB9A70200ULL;
  for (node_t i = 0; i < n; i++) {
    u[m] = i;
    v[m] = (i + 1u) % n;
    p[m++] = 0.4 + 0.05 * (double)(i % 10u);
    u[m] = i;
    v[m] = (i + 11u) % n;
    p[m++] = 0.25 + 0.05 * (double)((i * 3u) % 12u);
  }
  bpath_bio_graph g;
  CHECK(bpath_bio_graph_build(n, u, v, p, m, 1, &g) == BPATH_BIO_OK, "build");
  size_t csr_b = bpath_bio_graph_csr_bytes(&g);
  size_t cmp_b = bpath_bio_graph_compact_bytes(&g);
  CHECK(g.has_compact == 1u && cmp_b > 0u && csr_b > cmp_b,
        "expected csr_bytes (%zu) > compact_bytes (%zu) > 0", csr_b, cmp_b);
  CHECK(cmp_b == ((size_t)g.csr.n + 1u) * 4u + (size_t)g.csr.m * 8u,
        "compact byte footprint mismatch");

  node_t tgt[4] = {0, 10, 20, 30};
  node_t dis[5] = {5, 15, 25, 35, 45};
  weight_t cdist64[5], cdist32[5];
  node_t cmatch64[5], cmatch32[5];

  for (int mi = 0; mi < 2; mi++) {
    bpath_bio_proximity_opts o64 = bpath_bio_proximity_opts_default();
    o64.mode =
        (mi == 0) ? BPATH_BIO_DC_GUNEY : BPATH_BIO_DC_DISEASE_CENTRIC;
    o64.num_perms = 120;
    o64.num_threads = 2;
    o64.seed = 0x55AA1234ULL;

    bpath_bio_proximity_opts o32_1 = o64;
    o32_1.use_compact_f32 = 1;
    o32_1.num_threads = 1;
    bpath_bio_proximity_opts o32_4 = o32_1;
    o32_4.num_threads = 4;

    bpath_bio_proximity_result r64, r32_1, r32_4;
    CHECK(bpath_bio_proximity(&g, tgt, NULL, 4, dis, 5, &o64, &r64, cdist64,
                              cmatch64) == BPATH_BIO_OK,
          "f64 mode=%d", mi);
    CHECK(bpath_bio_proximity(&g, tgt, NULL, 4, dis, 5, &o32_1, &r32_1, cdist32,
                              cmatch32) == BPATH_BIO_OK,
          "f32 1T mode=%d", mi);
    CHECK(bpath_bio_proximity(&g, tgt, NULL, 4, dis, 5, &o32_4, &r32_4, NULL,
                              NULL) == BPATH_BIO_OK,
          "f32 4T mode=%d", mi);

    CHECK(approx(r64.d_c, r32_1.d_c, 1e-5), "d_c f64=%g f32=%g", r64.d_c,
          r32_1.d_c);
    CHECK(approx(r64.mean_null, r32_1.mean_null, 1e-5),
          "mean_null f64=%g f32=%g", r64.mean_null, r32_1.mean_null);
    CHECK(approx(r64.z_score, r32_1.z_score, 1e-3), "z f64=%g f32=%g",
          r64.z_score, r32_1.z_score);
    CHECK(r32_1.d_c == r32_4.d_c && r32_1.mean_null == r32_4.mean_null &&
              r32_1.std_null == r32_4.std_null &&
              r32_1.z_score == r32_4.z_score &&
              r32_1.empirical_p == r32_4.empirical_p,
          "compact 1T vs 4T non-deterministic");
    node_t cnt = (mi == 0) ? 4u : 5u;
    for (node_t i = 0; i < cnt; i++) {
      CHECK(approx((double)cdist64[i], (double)cdist32[i], 1e-5),
            "cdist[%u] mismatch", (unsigned)i);
      CHECK(cmatch64[i] == cmatch32[i], "cmatch[%u] mismatch", (unsigned)i);
    }
  }

  // Directed compact Guney + target_potentials check & DISEASE_CENTRIC+pot rejection
  weight_t pot[4] = {-0.2, 0.0, -0.5, 0.1};
  bpath_bio_proximity_opts bad_o = bpath_bio_proximity_opts_default();
  bad_o.mode = BPATH_BIO_DC_DISEASE_CENTRIC;
  bad_o.use_compact_f32 = 1;
  bad_o.num_perms = 0;
  bpath_bio_proximity_result rbad;
  CHECK(bpath_bio_proximity(&g, tgt, pot, 4, dis, 5, &bad_o, &rbad, NULL,
                            NULL) == BPATH_BIO_ERR_BAD_OPT,
        "expected BAD_OPT for compact DISEASE_CENTRIC with target_potentials");

  bpath_bio_graph_free(&g);
  (void)rng;
  printf("done (kernel=%s)\n", kstr);
}

// Test 9: Interactome Voronoi partitioning (8 B/arc compact Voronoi).
static void test_voronoi_partition(void) {
  printf("9. interactome Voronoi territories, monotone order & truncation... ");
  // 9-node chain + cross links with 3 receptor seeds {0, 4, 8}
  node_t u[] = {0, 1, 2, 3, 4, 5, 6, 7, 0, 4};
  node_t v[] = {1, 2, 3, 4, 5, 6, 7, 8, 2, 6};
  double p[] = {0.9, 0.85, 0.8, 0.9, 0.88, 0.82, 0.9, 0.92, 0.6, 0.65};
  bpath_bio_graph g;
  CHECK(bpath_bio_graph_build(9, u, v, p, 10, 1, &g) == BPATH_BIO_OK, "build");

  node_t seeds[3] = {0, 4, 8};
  node_t count_only = 0;
  CHECK(bpath_bio_voronoi(&g, seeds, 3, 0.0, NULL, 0, &count_only) ==
            BPATH_BIO_OK,
        "voronoi count-only");
  CHECK(count_only == 9u, "expected 9 settled, got %llu", NODE_U(count_only));

  bpath_bio_voronoi_cell cells[9];
  node_t settled = 0;
  CHECK(bpath_bio_voronoi(&g, seeds, 3, 0.0, cells, 9, &settled) ==
            BPATH_BIO_OK,
        "voronoi full");
  CHECK(settled == 9u, "voronoi settled=9");

  uint8_t seen[9] = {0};
  for (node_t i = 0; i < settled; i++) {
    CHECK(cells[i].protein < 9u && !seen[cells[i].protein], "unique vertex");
    seen[cells[i].protein] = 1u;
    if (i > 0) {
      CHECK(cells[i - 1].dist <= cells[i].dist + 1e-6,
            "non-monotone Voronoi order");
    }
    CHECK(approx(cells[i].pathway_prob, exp(-cells[i].dist), 1e-6),
          "prob=exp(-dist)");

    // Cross-check against exact SSSP from each seed
    double best_d = INFINITY;
    for (int s = 0; s < 3; s++) {
      node_t plen = 0;
      weight_t d = WEIGHT_MAX;
      bpath_bio_status st = bpath_bio_shortest_pathway(
          &g, NULL, seeds[s], cells[i].protein, 0.0, NULL, 0, &plen, &d);
      CHECK(st == BPATH_BIO_OK || st == BPATH_BIO_ERR_TRUNCATED, "ref p2p");
      if ((double)d < best_d)
        best_d = (double)d;
    }
    CHECK(approx(cells[i].dist, best_d, 1e-5),
          "voronoi dist=%g expected=%g for v=%u", cells[i].dist, best_d,
          (unsigned)cells[i].protein);
    if (cells[i].protein == 0 || cells[i].protein == 4 ||
        cells[i].protein == 8) {
      CHECK(cells[i].dist == 0.0 && cells[i].closest_seed == cells[i].protein &&
                cells[i].parent == NODE_MAX,
            "seed cell invariant");
    }
  }

  // Truncation check
  bpath_bio_voronoi_cell small[4];
  node_t req = 0;
  CHECK(bpath_bio_voronoi(&g, seeds, 3, 0.0, small, 4, &req) ==
            BPATH_BIO_ERR_TRUNCATED,
        "voronoi truncated");
  CHECK(req == 9u && small[0].dist == 0.0, "truncated req=9");

  // Confidence pruning check: tau = 0.89 keeps seeds (1.0) and 1-hop >= 0.89
  node_t cut_len = 0;
  CHECK(bpath_bio_voronoi(&g, seeds, 3, 0.89, cells, 9, &cut_len) ==
            BPATH_BIO_OK,
        "voronoi cutoff");
  CHECK(cut_len > 3u && cut_len < 9u, "cutoff settled=%llu", NODE_U(cut_len));
  for (node_t i = 0; i < cut_len; i++)
    CHECK(cells[i].pathway_prob >= 0.89 - 1e-5, "cutoff prob violation");

  // Error checks
  CHECK(bpath_bio_voronoi(&g, seeds, 3, 0.0, NULL, 2, &req) ==
            BPATH_BIO_ERR_NULL_ARG,
        "voronoi NULL with cap>0");
  node_t dup_s[2] = {0, 0};
  CHECK(bpath_bio_voronoi(&g, dup_s, 2, 0.0, cells, 9, &req) ==
            BPATH_BIO_ERR_DUPLICATE,
        "voronoi dup seeds");

  bpath_bio_graph_free(&g);
  printf("done\n");
}

// Test 10: Peripheral Landmarks (Bi-ALT) & Menche/Cheng Module Separation s_AB
// verified against exact Floyd-Warshall oracle on undirected & directed graphs.
static void test_landmarks_bi_alt_and_separation(void) {
  printf("10. Bi-ALT landmarks & Menche/Cheng module separation s_AB... ");
  uint64_t rng = 0xA17B105EULL;
  for (int trial = 0; trial < 10; trial++) {
    int undirected = (trial % 2 == 0);
    node_t n = 18u;
    size_t max_m = 42u;
    node_t eu[42], ev[42];
    double ep[42];
    double fw[18 * 18];
    for (size_t i = 0; i < 18u * 18u; i++)
      fw[i] = INFINITY;
    for (node_t i = 0; i < n; i++)
      fw[(size_t)i * n + i] = 0.0;

    // Keep nodes 16, 17 as an isolated 2-node island to test disconnected caps!
    for (size_t e = 0; e < max_m - 1u; e++) {
      eu[e] = (node_t)(rng_next(&rng) % 16u);
      ev[e] = (node_t)(rng_next(&rng) % 16u);
      ep[e] = 0.25 + 0.05 * (double)(rng_next(&rng) % 15u);
      if (eu[e] != ev[e]) {
        double w = -log(ep[e]);
        if (w < fw[(size_t)eu[e] * n + ev[e]])
          fw[(size_t)eu[e] * n + ev[e]] = w;
        if (undirected && w < fw[(size_t)ev[e] * n + eu[e]])
          fw[(size_t)ev[e] * n + eu[e]] = w;
      }
    }
    eu[max_m - 1u] = 16u;
    ev[max_m - 1u] = 17u;
    ep[max_m - 1u] = 0.8;
    fw[16u * n + 17u] = -log(0.8);
    if (undirected)
      fw[17u * n + 16u] = -log(0.8);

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
          "build trial=%d", trial);

    bpath_bio_landmarks lm;
    CHECK(bpath_bio_landmarks_build(&g, 4u, &lm) == BPATH_BIO_OK,
          "lm build trial=%d", trial);
    CHECK(lm.k == 4u && lm.n == n, "lm shape");

    node_t p_alt[32], p_uni[32];
    for (node_t s = 0; s < n; s += 3u) {
      for (node_t t = 0; t < n; t += 2u) {
        node_t la = 0, lu = 0;
        weight_t da = WEIGHT_MAX, du = WEIGHT_MAX;
        CHECK(bpath_bio_shortest_pathway(&g, &lm, s, t, 0.0, p_alt, 32, &la,
                                         &da) == BPATH_BIO_OK,
              "alt p2p");
        CHECK(bpath_bio_shortest_pathway(&g, NULL, s, t, 0.0, p_uni, 32, &lu,
                                         &du) == BPATH_BIO_OK,
              "uni p2p");
        double ref = fw[(size_t)s * n + t];
        if (!isfinite(ref)) {
          CHECK(la == 0u && da == WEIGHT_MAX && lu == 0u && du == WEIGHT_MAX,
                "expected unreachable (%u->%u)", (unsigned)s, (unsigned)t);
        } else {
          CHECK(la >= 1u && p_alt[0] == s && p_alt[la - 1u] == t,
                "alt endpoints");
          CHECK(approx((double)da, ref, 1e-10) &&
                    approx((double)du, ref, 1e-10),
                "trial=%d (%u->%u) alt=%g uni=%g ref=%g", trial, (unsigned)s,
                (unsigned)t, (double)da, (double)du, ref);
        }
      }
    }

    // Verify Menche/Cheng module separation s_AB against FW oracle + symmetry
    node_t mod_a[3] = {0, 1, 2};
    node_t mod_b[4] = {5, 6, 7, 16}; // includes disconnected node 16
    double pen = 20.0;

    bpath_bio_separation_result sab, sba, saa;
    CHECK(bpath_bio_separation(&g, mod_a, 3, mod_b, 4, 0.0, pen, &sab) ==
              BPATH_BIO_OK,
          "sep AB");
    CHECK(bpath_bio_separation(&g, mod_b, 4, mod_a, 3, 0.0, pen, &sba) ==
              BPATH_BIO_OK,
          "sep BA");
    CHECK(approx(sab.s_ab, sba.s_ab, 1e-12) &&
              approx(sab.d_ab, sba.d_ab, 1e-12),
          "separation symmetry");

    // Identical module A == A must have d_AB == 0 and s_AA == -d_AA <= 0
    CHECK(bpath_bio_separation(&g, mod_a, 3, mod_a, 3, 0.0, pen, &saa) ==
              BPATH_BIO_OK,
          "sep AA");
    CHECK(approx(saa.d_ab, 0.0, 1e-12) &&
              approx(saa.s_ab, -saa.d_aa, 1e-12) && saa.s_ab <= 1e-12,
          "self separation s_AA=%g", saa.s_ab);

    // Reference FW separation
    double ref_daa = 0.0;
    for (int i = 0; i < 3; i++) {
      double best = INFINITY;
      for (int j = 0; j < 3; j++)
        if (j != i && fw[(size_t)mod_a[i] * n + mod_a[j]] < best)
          best = fw[(size_t)mod_a[i] * n + mod_a[j]];
      ref_daa += isfinite(best) ? best : pen;
    }
    ref_daa /= 3.0;

    double ref_dbb = 0.0;
    for (int i = 0; i < 4; i++) {
      double best = INFINITY;
      for (int j = 0; j < 4; j++)
        if (j != i && fw[(size_t)mod_b[i] * n + mod_b[j]] < best)
          best = fw[(size_t)mod_b[i] * n + mod_b[j]];
      ref_dbb += isfinite(best) ? best : pen;
    }
    ref_dbb /= 4.0;

    double sum_ab = 0.0;
    for (int i = 0; i < 3; i++) {
      double best = INFINITY;
      for (int j = 0; j < 4; j++)
        if (fw[(size_t)mod_a[i] * n + mod_b[j]] < best)
          best = fw[(size_t)mod_a[i] * n + mod_b[j]];
      sum_ab += isfinite(best) ? best : pen;
    }
    for (int j = 0; j < 4; j++) {
      double best = INFINITY;
      for (int i = 0; i < 3; i++)
        if (fw[(size_t)mod_b[j] * n + mod_a[i]] < best)
          best = fw[(size_t)mod_b[j] * n + mod_a[i]];
      sum_ab += isfinite(best) ? best : pen;
    }
    double ref_dab = sum_ab / 7.0;
    double ref_sab = ref_dab - 0.5 * (ref_daa + ref_dbb);

    CHECK(approx(sab.d_aa, ref_daa, 1e-10) &&
              approx(sab.d_bb, ref_dbb, 1e-10) &&
              approx(sab.d_ab, ref_dab, 1e-10) &&
              approx(sab.s_ab, ref_sab, 1e-10),
          "trial=%d sep=%g ref=%g", trial, sab.s_ab, ref_sab);

    bpath_bio_landmarks_free(&lm);
    bpath_bio_graph_free(&g);
  }

  // Singleton separation check: d_AA == 0, d_BB == 0, s_AB == d(a, b) > 0
  node_t su[1] = {0}, sv[1] = {1};
  double sp[1] = {0.5};
  bpath_bio_graph sg;
  CHECK(bpath_bio_graph_build(2, su, sv, sp, 1, 1, &sg) == BPATH_BIO_OK,
        "singleton build");
  node_t sa[1] = {0}, sb[1] = {1};
  bpath_bio_separation_result sres;
  CHECK(bpath_bio_separation(&sg, sa, 1, sb, 1, 0.0, 20.0, &sres) ==
            BPATH_BIO_OK,
        "singleton sep");
  CHECK(sres.d_aa == 0.0 && sres.d_bb == 0.0 &&
            approx(sres.s_ab, -log(0.5), 1e-12),
        "singleton s_ab=%g", sres.s_ab);
  bpath_bio_graph_free(&sg);
  printf("done\n");
}

// Test 11: Interface-constrained turn-restricted pathways & periodic FIFO
// circadian / temporal signaling pathways.
static void test_turn_constrained_and_temporal_pathways(void) {
  printf("11. arc-state turn restrictions & periodic FIFO circadian paths... ");
  // Diamond + dead-end U-turn gadget:
  //   0 --(0.9)--> 1 --(0.9)--> 4   (cost -2*ln(0.9) = 0.21072)
  //   0 --(0.8)--> 2 --(0.8)--> 4   (cost -2*ln(0.8) = 0.44629)
  //   1 --(0.95)-> 3                (dead-end side pocket for U-turn test)
  node_t u[] = {0, 1, 0, 2, 1};
  node_t v[] = {1, 4, 2, 4, 3};
  double p[] = {0.9, 0.9, 0.8, 0.8, 0.95};
  bpath_bio_graph g;
  CHECK(bpath_bio_graph_build(5, u, v, p, 5, 1, &g) == BPATH_BIO_OK, "build");

  node_t path[16];
  node_t plen = 0;
  weight_t dist = WEIGHT_MAX;

  // 11a. Unconstrained picks 0 -> 1 -> 4
  CHECK(bpath_bio_reconstruct_path_constrained(&g, 0, 4, NULL, 0, 0, 0.0, path,
                                               16, &plen, &dist) ==
            BPATH_BIO_OK,
        "unconstrained");
  CHECK(plen == 3u && path[0] == 0 && path[1] == 1 && path[2] == 4,
        "expected 0->1->4");

  // 11b. Mutually exclusive binding interface on hub 1: forbid 0 -> 1 -> 4
  // AND forbid backtracking so 0 -> 1 -> 3 -> 1 -> 4 cannot bypass the lock!
  bpath_bio_triplet_rule forbid_014 = {0, 1, 4, (double)INFINITY};
  CHECK(bpath_bio_reconstruct_path_constrained(&g, 0, 4, &forbid_014, 1, 1, 0.0,
                                               path, 16, &plen, &dist) ==
            BPATH_BIO_OK,
        "forbid 0->1->4 + no-backtrack");
  CHECK(plen == 3u && path[0] == 0 && path[1] == 2 && path[2] == 4,
        "expected reroute 0->2->4");
  CHECK(approx((double)dist, -2.0 * log(0.8), 1e-12), "reroute dist");

  // 11c. Without forbid_backtrack, 0 -> 1 -> 3 -> 1 -> 4 (cost 0.31331 < 0.44629)
  // is a valid P-loop walk in arc-state space! Verify forbid_backtrack=0 finds
  // that 5-node walk while forbid_backtrack=1 blocks 1 -> 3 -> 1!
  CHECK(bpath_bio_reconstruct_path_constrained(&g, 0, 4, &forbid_014, 1, 0, 0.0,
                                               path, 16, &plen, &dist) ==
            BPATH_BIO_OK,
        "forbid 0->1->4 allow backtrack");
  CHECK(plen == 5u && path[0] == 0 && path[1] == 1 && path[2] == 3 &&
            path[3] == 1 && path[4] == 4,
        "expected P-loop walk 0->1->3->1->4");

  // 11d. Finite allosteric switching penalty on (0, 1, 4):
  //   penalty = 0.05 -> 0.21072 + 0.05 = 0.26072 < 0.44629 (stays on 0->1->4)
  //   penalty = 0.30 -> 0.21072 + 0.30 = 0.51072 > 0.44629 (switches to 0->2->4)
  bpath_bio_triplet_rule pen_small = {0, 1, 4, 0.05};
  CHECK(bpath_bio_reconstruct_path_constrained(&g, 0, 4, &pen_small, 1, 1, 0.0,
                                               path, 16, &plen, &dist) ==
            BPATH_BIO_OK,
        "small turn penalty");
  CHECK(plen == 3u && path[1] == 1 &&
            approx((double)dist, -2.0 * log(0.9) + 0.05, 1e-12),
        "small turn penalty keeps 0->1->4");

  bpath_bio_triplet_rule pen_large = {0, 1, 4, 0.30};
  CHECK(bpath_bio_reconstruct_path_constrained(&g, 0, 4, &pen_large, 1, 1, 0.0,
                                               path, 16, &plen, &dist) ==
            BPATH_BIO_OK,
        "large turn penalty");
  CHECK(plen == 3u && path[1] == 2 &&
            approx((double)dist, -2.0 * log(0.8), 1e-12),
        "large turn penalty switches to 0->2->4");

  // 11e. Periodic 24-hour FIFO circadian profile on protein 1:
  //   pts: (0h, 0.0) -> (12h, 1.2) -> (24h, 0.0) (slopes +0.1 and -0.1 >= -1.0)
  weight_t cost = WEIGHT_MAX;
  CHECK(bpath_bio_temporal_pathway(&g, 0, 4, 6.0, NULL, 0, path, 16, &plen,
                                   &cost) == BPATH_BIO_OK,
        "static temporal");
  CHECK(plen == 3u && path[1] == 1 &&
            approx((double)cost, -2.0 * log(0.9), 1e-12),
        "static temporal cost");

  bpath_profile_point circ_pts[3] = {{0.0, 0.0}, {12.0, 1.2}, {24.0, 0.0}};
  bpath_bio_temporal_gene cg;
  cg.protein = 1u;
  cg.pts = circ_pts;
  cg.num_pts = 3u;
  cg.period = 24.0;

  // At t = 0h (and t = 24h by periodicity), extra cost on 0->1 is 0.0 -> 0->1->4
  weight_t cost0 = 0, cost24 = 0;
  CHECK(bpath_bio_temporal_pathway(&g, 0, 4, 0.0, &cg, 1, path, 16, &plen,
                                   &cost0) == BPATH_BIO_OK,
        "circadian t=0");
  CHECK(plen == 3u && path[1] == 1 &&
            approx((double)cost0, -2.0 * log(0.9), 1e-12),
        "circadian t=0 picks 0->1->4");
  CHECK(bpath_bio_temporal_pathway(&g, 0, 4, 24.0, &cg, 1, path, 16, &plen,
                                   &cost24) == BPATH_BIO_OK,
        "circadian t=24");
  CHECK(approx((double)cost0, (double)cost24, 1e-12), "24h periodicity");

  // At t = 12h (and t = 36h), protein 1 adds +1.2 cost -> reroutes via 0->2->4!
  weight_t cost12 = 0, cost36 = 0;
  CHECK(bpath_bio_temporal_pathway(&g, 0, 4, 12.0, &cg, 1, path, 16, &plen,
                                   &cost12) == BPATH_BIO_OK,
        "circadian t=12");
  CHECK(plen == 3u && path[1] == 2 &&
            approx((double)cost12, -2.0 * log(0.8), 1e-12),
        "circadian t=12 reroutes 0->2->4");
  CHECK(bpath_bio_temporal_pathway(&g, 0, 4, 36.0, &cg, 1, path, 16, &plen,
                                   &cost36) == BPATH_BIO_OK,
        "circadian t=36");
  CHECK(approx((double)cost12, (double)cost36, 1e-12), "36h periodicity");

  // 11f. Non-FIFO profile (slope = (0.5 - 3.0) / 1.0 = -2.5 < -1.0) rejected!
  bpath_profile_point bad_fifo[2] = {{0.0, 3.0}, {1.0, 0.5}};
  bpath_bio_temporal_gene bad_g = {1u, bad_fifo, 2u, 0.0};
  CHECK(bpath_bio_temporal_pathway(&g, 0, 4, 0.0, &bad_g, 1, path, 16, &plen,
                                   &cost) == BPATH_BIO_ERR_BAD_OPT,
        "non-FIFO slope <-1 must return BAD_OPT");

  // Duplicate gene entries rejected
  bpath_bio_temporal_gene dup_g[2] = {cg, cg};
  CHECK(bpath_bio_temporal_pathway(&g, 0, 4, 0.0, dup_g, 2, path, 16, &plen,
                                   &cost) == BPATH_BIO_ERR_DUPLICATE,
        "duplicate temporal gene must return DUPLICATE");

  bpath_bio_graph_free(&g);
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
  test_compact_mode_and_kernel_dispatch();
  test_voronoi_partition();
  test_landmarks_bi_alt_and_separation();
  test_turn_constrained_and_temporal_pathways();
  if (g_fail) {
    fprintf(stderr, "TOTAL FAILURES: %d\n", g_fail);
    return 1;
  }
  printf("ALL bpath-bio TESTS PASSED!\n");
  return 0;
}
