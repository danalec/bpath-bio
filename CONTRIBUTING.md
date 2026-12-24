# Contributing to `bpath-bio`

Thank you for your interest in contributing to `bpath-bio`.

## Development Prerequisites

- A POSIX C99 compiler (`gcc` or `clang`) with `pthreads`
- CMake >= 3.16 and Ninja (or Make)
- Python >= 3.10 (standard library only for tools; `ruff` optional for linting)
- Lean 4 (`elan` + `lake`, version pinned in `lean/lean-toolchain`) when editing `lean/`

## Local Verification Checklist

Before opening a pull request, run:

```bash
# 1. Release build (GCC) + unit & oracle property tests (-Werror)
cmake -S . -B build/gcc-release -G Ninja -DCMAKE_C_COMPILER=gcc \
  -DCMAKE_BUILD_TYPE=Release -DBPATH_BIO_WERROR=ON
cmake --build build/gcc-release -j
ctest --test-dir build/gcc-release --output-on-failure -V

# 2. Clang ASan + UBSan build & tests
cmake -S . -B build/asan -G Ninja -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Debug -DBPATH_BIO_WERROR=ON \
  -DCMAKE_C_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer" \
  -DCMAKE_EXE_LINKER_FLAGS="-fsanitize=address,undefined"
cmake --build build/asan -j
ctest --test-dir build/asan --output-on-failure -V

# 3. libFuzzer smoke run (10 seconds)
cmake -S . -B build/fuzz -G Ninja -DCMAKE_C_COMPILER=clang \
  -DBPATH_BIO_BUILD_FUZZER=ON -DBPATH_BIO_BUILD_TESTS=OFF
cmake --build build/fuzz -j --target fuzz_load_bin
./build/fuzz/fuzz_load_bin -max_total_time=10

# 4. Report reproducibility check
python3 -B tools/render_report.py
git diff --exit-code results/bpath_bio_report.html

# 5. Lean 4 proofs & axiom audit (when modifying lean/)
cd lean && lake exe cache get && lake build && lake env lean Check.lean
```

## Scientific & Benchmark Standards

- Never introduce target/disease gene overlap into benchmark panels (`tools/bench_bio.py` enforces zero overlap across all pairs).
- Measure canonical benchmark results in `results/string_v12_results.json` on bare-metal Linux (not inside virtualized/WSL2 environments).
- Keep all code, documentation, commit messages, and issues in English.

## License

`bpath-bio` is dual-licensed under **GNU AGPL-3.0-only** (see [`LICENSE`](LICENSE)) for open-source use, or a **commercial license** for closed-source / proprietary / SaaS deployments (contact `danalec@gmail.com`). By submitting a contribution, you agree that your contribution may be distributed under both licenses.
