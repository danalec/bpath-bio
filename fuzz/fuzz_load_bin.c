#include "bpath_bio.h"

#include <stddef.h>
#include <stdint.h>

// libFuzzer entry point for BPBIO001 binary interactome parser.
// Build with:
//   clang -O1 -g -fsanitize=fuzzer,address,undefined -Iinclude -Ideps/bpath/include ...
int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size) {
  bpath_bio_graph g;
  if (bpath_bio_graph_load_mem(data, size, &g) == BPATH_BIO_OK) {
    // Exercise O(1) lookup and lightweight query on small valid graphs.
    if (g.names && g.csr.n > 0 && g.names[0]) {
      (void)bpath_bio_find_node(&g, g.names[0]);
      (void)bpath_bio_find_node(&g, "__missing_symbol__");
    }
    if (g.csr.n >= 2 && g.csr.n <= 256) {
      node_t t[1] = {0};
      node_t d[1] = {g.csr.n - 1u};
      bpath_bio_proximity_opts opts = bpath_bio_proximity_opts_default();
      opts.num_perms = 0;
      opts.num_threads = 1;
      bpath_bio_proximity_result res;
      (void)bpath_bio_proximity(&g, t, NULL, 1, d, 1, &opts, &res, NULL, NULL);
      opts.use_compact_f32 = 1;
      (void)bpath_bio_proximity(&g, t, NULL, 1, d, 1, &opts, &res, NULL, NULL);
    }
    if (g.csr.n >= 2 && g.csr.n <= 64) {
      node_t seeds[2] = {0, g.csr.n - 1u};
      node_t vlen = 0;
      (void)bpath_bio_voronoi(&g, seeds, 2, 0.0, NULL, 0, &vlen);
      bpath_bio_separation_result sres;
      (void)bpath_bio_separation(&g, &seeds[0], 1, &seeds[1], 1, 0.0, 20.0,
                                 &sres);
      node_t plen = 0;
      weight_t pdist = 0;
      (void)bpath_bio_shortest_pathway(&g, NULL, seeds[0], seeds[1], 0.0, NULL,
                                       0, &plen, &pdist);
    }
    bpath_bio_graph_free(&g);
  }
  return 0;
}
