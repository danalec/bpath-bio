#include "bpath_bio.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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

// Test 1: Maximum-likelihood log-probability equivalence + affinity-weighted
// signed seed potentials + confidence cutoff soundness.
static void test_logprob_and_affinity_proximity(void) {
  printf("1. log-prob ML equivalence & affinity proximity... ");
  // 0 --(0.8)--> 1 --(0.5)--> 2 --(0.9)--> 3
  // 0 --(0.3)--> 3   (direct path prob 0.3 vs 0.8*0.5*0.9 = 0.36 -> 0->1->2->3 wins!)
  node_t u[] = {0, 1, 2, 0, 2};
  node_t v[] = {1, 2, 3, 3, 4};
  double p[] = {0.8, 0.5, 0.9, 0.3, 0.2};
  bpath_bio_graph g;
  CHECK(bpath_bio_graph_build(5, u, v, p, 5, 1, &g) == BPATH_BIO_OK, "build");

  node_t tgt[1] = {0};
  node_t dis[2] = {3, 4};
  bpath_bio_proximity_opts opts = bpath_bio_proximity_opts_default();
  opts.num_perms = 0;
  bpath_bio_proximity_result res;
  weight_t cdist[2];
  node_t croot[2];
  CHECK(bpath_bio_proximity(&g, tgt, NULL, 1, dis, 2, &opts, &res, cdist,
                            croot) == BPATH_BIO_OK,
        "prox");
  double exp_d3 = -log(0.8 * 0.5 * 0.9);
  double exp_d4 = -log(0.8 * 0.5 * 0.2);
  CHECK(approx((double)cdist[0], exp_d3, 1e-12), "d(3)=%g expected %g",
        (double)cdist[0], exp_d3);
  CHECK(approx((double)cdist[1], exp_d4, 1e-12), "d(4)=%g expected %g",
        (double)cdist[1], exp_d4);
  CHECK(approx(res.d_c, 0.5 * (exp_d3 + exp_d4), 1e-12), "d_c mismatch");
  CHECK(croot[0] == 0 && croot[1] == 0, "root mismatch");

  // Confidence cutoff tau = 0.25: path to 3 has prob 0.36 >= 0.25 (reached),
  // path to 4 has prob 0.08 < 0.25 (pruned -> penalized).
  opts.min_confidence = 0.25;
  opts.unreached_penalty = 10.0;
  CHECK(bpath_bio_proximity(&g, tgt, NULL, 1, dis, 2, &opts, &res, NULL,
                            NULL) == BPATH_BIO_OK,
        "prox cutoff");
  CHECK(res.reached_disease == 1, "expected 1 reached, got %u",
        (unsigned)res.reached_disease);
  CHECK(approx(res.d_c, 0.5 * (exp_d3 + 10.0), 1e-12), "cutoff d_c");

  // Signed binding-affinity potentials: targets {0, 4} with potentials
  // {0.0, -0.5}: node 4 now beats node 0 on reaching node 2 (-0.5 - ln(0.2)
  // vs -ln(0.4))? -0.5 + 1.6094 = 1.1094 vs 0.9163 -> still 0; use -1.0:
  // -1.0 + 1.6094 = 0.6094 < 0.9163 -> target 4 wins!
  node_t tgt2[2] = {0, 4};
  weight_t pot2[2] = {0.0, -1.0};
  node_t dis2[1] = {2};
  opts.min_confidence = 0.0;
  CHECK(bpath_bio_proximity(&g, tgt2, pot2, 2, dis2, 1, &opts, &res, cdist,
                            croot) == BPATH_BIO_OK,
        "signed affinity");
  CHECK(croot[0] == 4, "expected signed target 4 to win, got %u",
        (unsigned)croot[0]);
  CHECK(approx((double)cdist[0], -1.0 - log(0.2), 1e-12), "signed d_c");

  bpath_bio_graph_free(&g);
  printf("done\n");
}

// Test 2: Thread-count determinism of Monte Carlo permutation Z-score
// (1 thread vs 4 threads must be bit-identical) + strong negative Z-score
// for a tight biological module.
static void test_permutation_determinism(void) {
  printf("2. multi-thread permutation determinism & Z-score... ");
  // Build 200-node graph with 10 equal-degree 10-node pathway modules embedded
  // in a sparse ring + chords so degree-matched permutations sample across
  // distinct modules while {0,1,2} -> {3,4,5,6} sits inside one tight module.
  const node_t n = 200;
  node_t u[2000], v[2000];
  double p[2000];
  size_t m = 0;
  for (node_t i = 0; i < n; i++) {
    u[m] = i;
    v[m] = (i + 1) % n;
    p[m++] = 0.4;
    u[m] = i;
    v[m] = (i + 13) % n;
    p[m++] = 0.3;
  }
  for (node_t blk = 0; blk < 10; blk++) {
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

  node_t tgt[3] = {0, 1, 2};
  node_t dis[4] = {3, 4, 5, 6};
  bpath_bio_proximity_opts o1 = bpath_bio_proximity_opts_default();
  o1.num_perms = 200;
  o1.num_threads = 1;
  o1.seed = 0x12345678ULL;
  bpath_bio_proximity_result r1, r4, rh;
  CHECK(bpath_bio_proximity(&g, tgt, NULL, 3, dis, 4, &o1, &r1, NULL, NULL) ==
            BPATH_BIO_OK,
        "1T");
  o1.num_threads = 4;
  CHECK(bpath_bio_proximity(&g, tgt, NULL, 3, dis, 4, &o1, &r4, NULL, NULL) ==
            BPATH_BIO_OK,
        "4T");
  o1.bpath_flags = BPATH_FORCE_HEAP;
  CHECK(bpath_bio_proximity(&g, tgt, NULL, 3, dis, 4, &o1, &rh, NULL, NULL) ==
            BPATH_BIO_OK,
        "heap baseline");

  CHECK(r1.d_c == r4.d_c && r1.mean_null == r4.mean_null &&
            r1.std_null == r4.std_null && r1.z_score == r4.z_score &&
            r1.empirical_p == r4.empirical_p,
        "1T vs 4T non-deterministic: z1=%.12g z4=%.12g", r1.z_score,
        r4.z_score);
  CHECK(approx(r1.z_score, rh.z_score, 1e-10), "bpath vs heap Z mismatch");
  CHECK(r1.z_score < -2.0, "expected strong negative Z for tight module, got %g",
        r1.z_score);

  bpath_bio_graph_free(&g);
  printf("done (Z=%.2f)\n", r1.z_score);
}

// Test 3: Bypass / escape pathway & Synthetic Lethality synergy on parallel
// redundant signaling pathways.
static void test_bypass_and_synthetic_lethality(void) {
  printf("3. bypass escape pathway & synthetic lethality synergy... ");
  // Parallel redundant pathways from S={0} to effector D={4}:
  //   Primary route: 0 --(0.9)--> 1 --(0.9)--> 4   (cost 0.2107)
  //   Escape route:  0 --(0.8)--> 2 --(0.8)--> 4   (cost 0.4463)
  //   Decoy node:    0 --(0.7)--> 3                (dead end)
  // Knocking out 1 alone forces escape via 2 (small delta = 0.2356).
  // Knocking out 2 alone changes nothing (delta = 0.0).
  // Knocking out {1, 2} jointly severs 0 ~> 4 completely -> penalty 20.0 ->
  // synergy Sigma(1, 2) = (20 - 0.2107) - (0.2356 + 0) = +19.55!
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
  // Knockouts are monotone (delta >= 0)
  for (int i = 0; i < 3; i++)
    CHECK(singles[i].delta >= -1e-12, "ko monotone");
  // Top synthetic-lethal pair MUST be {1, 2} with huge positive synergy
  CHECK((pairs[0].u == 1 && pairs[0].v == 2) ||
            (pairs[0].u == 2 && pairs[0].v == 1),
        "expected top SL pair (1,2), got (%u,%u)", (unsigned)pairs[0].u,
        (unsigned)pairs[0].v);
  CHECK(pairs[0].synergy > 19.0 && pairs[0].ko_reached == 0,
        "expected synergy > 19, got %g", pairs[0].synergy);

  bpath_bio_graph_free(&g);
  printf("done (top synergy=%.2f)\n", pairs[0].synergy);
}

// Test 4: Exact Parallel Brandes Betweenness Centrality vs analytical values
// on a symmetric diamond + bridge graph with tied shortest paths.
static void test_brandes_betweenness(void) {
  printf("4. exact parallel Brandes betweenness (ties + 1T vs 4T)... ");
  // Undirected graph on 5 nodes with equal edge prob 0.8:
  //   0 -- 1 -- 3 -- 4
  //   0 -- 2 -- 3
  // Shortest paths (unordered pairs):
  //   (0,3): 2 equal paths (via 1, via 2) -> +0.5 to 1, +0.5 to 2
  //   (0,4): 2 equal paths (via 1,3 and via 2,3) -> +0.5 to 1, +0.5 to 2, +1.0 to 3
  //   (1,2): 2 equal paths (via 0, via 3) -> +0.5 to 0, +0.5 to 3
  //   (1,4): 1 path (via 3) -> +1.0 to 3
  //   (2,4): 1 path (via 3) -> +1.0 to 3
  // Exact undirected betweenness:
  //   bc[0] = 0.5, bc[1] = 1.0, bc[2] = 1.0, bc[3] = 3.5, bc[4] = 0.0
  node_t u[] = {0, 0, 1, 2, 3};
  node_t v[] = {1, 2, 3, 3, 4};
  double p[] = {0.8, 0.8, 0.8, 0.8, 0.8};
  bpath_bio_graph g;
  CHECK(bpath_bio_graph_build(5, u, v, p, 5, 1, &g) == BPATH_BIO_OK, "build");

  double bc1[5], bc4[5];
  CHECK(bpath_bio_betweenness(&g, NULL, 0, 0.0, 1, 1, bc1) == BPATH_BIO_OK,
        "bc 1T");
  CHECK(bpath_bio_betweenness(&g, NULL, 0, 0.0, 1, 4, bc4) == BPATH_BIO_OK,
        "bc 4T");

  double expected[5] = {0.5, 1.0, 1.0, 3.5, 0.0};
  for (int i = 0; i < 5; i++) {
    CHECK(approx(bc1[i], expected[i], 1e-12), "bc1[%d]=%g expected %g", i,
          bc1[i], expected[i]);
    CHECK(approx(bc4[i], expected[i], 1e-12), "bc4[%d]=%g expected %g", i,
          bc4[i], expected[i]);
  }

  bpath_bio_graph_free(&g);
  printf("done\n");
}

int main(void) {
  test_logprob_and_affinity_proximity();
  test_permutation_determinism();
  test_bypass_and_synthetic_lethality();
  test_brandes_betweenness();
  if (g_fail) {
    fprintf(stderr, "TOTAL FAILURES: %d\n", g_fail);
    return 1;
  }
  printf("ALL bpath-bio TESTS PASSED!\n");
  return 0;
}
