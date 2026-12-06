## make_heatmap_optimized

A faster, **byte-identical** drop-in for `make_heatmap` (same directory). It is an
**addition, not a replacement**: `make_heatmap.cpp` is unchanged, and
`make_heatmap_optimized` takes the **same command line, options, and input/output
formats**, producing **byte-for-byte identical output to the original at every thread
count** (`-t 1` and `-t N` alike).

It combines two tiers of work:
- **Serial algorithmic wins (~2–13×, scales with gene-list size):** windowed feature
  lookup + cached table pointers + manual line parsing.
- **Byte-identical multi-threading:** `-t N` actually scales *and* stays bit-for-bit
  identical to the serial reference (the original/`-t N` could not — see below).

> The earlier **serial-only** version of this optimization is kept for provenance at
> `archive/make_heatmap_serial_optimized.cpp` — `make_heatmap_optimized` is byte-identical
> to it at `-t 1`/`-DSINGLE` and strictly supersedes it. See `archive/README.md`.

```bash
# Linux and macOS, one source (std::unordered_map; needs C++11 + pthreads):
g++ -O3 -std=c++11 -pthread -o make_heatmap_optimized make_heatmap_optimized.cpp

# the binary CHECKED IN here is built fully static + stripped (no libstdc++/gcc module
# coupling at run time; safe for this tool -- it does no NSS/user/host lookups):
g++ -O3 -std=c++11 -static -pthread \
    -o make_heatmap_optimized make_heatmap_optimized.cpp && strip make_heatmap_optimized

# single-threaded build (no pthreads; byte-identical to the archived serial version):
g++ -O3 -std=c++11 -DSINGLE -o make_heatmap_optimized make_heatmap_optimized.cpp
```

Build notes:
- **`std::unordered_map`, not `<tr1/...>`.** Unlike `make_heatmap.cpp` (deprecated GNU
  `tr1` header + a separate `make_heatmap_OSX.cpp`), this source uses the standard C++11
  container, so **one file compiles on both Linux and macOS/clang** — no OSX variant, no
  `-stdlib=libstdc++`.
- **`-std=c++11`** is only needed for compilers that still default to C++03; it is
  harmless to pass always, and the `-std` level is **semantic-only** here (C++11/14/17/20
  produce byte-identical output at the same speed).
- **`-pthread`** (not just `-lpthread`) sets the threading flags for compile and link.
- **Do not add `-ffast-math`** — it reorders floating-point operations and breaks
  bit-for-bit reproducibility. `-O2`/`-O3` are both fine.
- **Avoid `-march=native` / `-mfma`.** Besides cluster portability, enabling FMA can
  shift coverage-mode (`-v c`) results by a last bit (fusing `value × length` into the
  running total). Baseline x86-64 has no FMA, so the default build is contraction-stable;
  if you do tune the arch, add `-ffp-contract=off` and prefer `-march=x86-64-v2` over
  `native`.
- **Toolchain:** any GCC ≥ 4.8.1 works; a recent one (e.g. `gcc/14` on O2) is fine and
  gives a stronger optimizer at no correctness cost. The checked-in binary is fully
  static, so it needs no matching `gcc`/`libstdc++` module at launch (avoid full `-static`
  only for tools that do NSS lookups — make_heatmap does not).

See the original `README.md` for the full option reference — nothing there changes.

### What changed (three serial layers, all output-preserving)

1. **Windowed feature lookup (the big win).** The original matches each hit by a
   **linear scan over every gene on the chromosome**. This version keeps, per chromosome,
   the genes **sorted by span-start** plus the widest span, and answers each hit with a
   **binary search over a bounded window** — `O(log G + window)` in place of `O(G)`. The
   *set* of matched genes is identical; only visit order within a hit changes, which is
   irrelevant (each gene is an independent output cell). Both the point path (`-v t/a/d`)
   and the coverage path (`-v c`) are indexed.
2. **Direct table pointers.** The hot loop looked up the output table with a
   `std::map<std::string>` **per intersection**. Each gene now caches a direct pointer to
   its table entry (resolved once after parsing), removing that lookup from the inner loop.
3. **Manual line parsing.** Each line was parsed via a per-line `std::istringstream`.
   This version uses `strtol`/`strtod` plus a hand-written decimal scanner that
   **replicates `operator>>`'s semantics exactly** — where it sets failbit (no digits,
   incomplete exponent like `1e`), its rejection of hex floats (`0x1F`→`0`) and
   `inf`/`nan`. Bad-line detection, `track`/`\r` skipping, 0-vs-1-based handling and
   strand normalization are unchanged.

### Multi-threading: why it's needed, and how it stays byte-identical

The original `make_heatmap` threads under **two global mutexes** — one around reading
each input line, one around every per-bin accumulation — so only the *match* runs in
parallel. That paid off when the match was the original's O(genes) linear scan. But once
the windowed lookup made matching cheap, those locks dominate, and the original/serial
`-t N` runs **slower than `-t 1`**. The pipelines hard-code `-t 6` (`pipeline2/pipeline.sh`
and `pauseIndex`, on `-c 6` sbatch reservations), so this regression bit real runs.

`make_heatmap_optimized` removes the lock. Three stages parallelize without touching any
value or any row's position:

1. **Parse + match** run in worker threads over a block of input lines.
2. **Accumulation stays in strict input-file order.** Workers emit each intersection as a
   `(cell, delta)` into per-thread, file-order lists; a short serial pass replays those
   deltas in exactly the order `-t 1` would, so every cell's floating-point summation
   order is identical to the serial run. (A per-thread-accumulate-then-reduce design was
   prototyped and rejected: it reorders sums — only *functionally* identical — same speed,
   double the RAM.)
3. **Output formatting** is parallelized — each thread formats a contiguous range of the
   sorted output rows into its own buffer, concatenated in row order.

The raw-line read and the ordered delta-apply are the serial floor. `strand_map` lookups
were made non-inserting so parallel match has no shared-state write at all.

### Identity contract

| invocation | guarantee |
|---|---|
| **`-t 1`** | byte-for-byte identical to `make_heatmap` (serial path). |
| **`-t N`, any N** | byte-for-byte identical to `make_heatmap` at `-t 1` — for *all* data (float bedGraph coverage included), because per-cell summation order is preserved. |

This is stronger than the original (and the archived serial build), whose `-t N` float
sums vary in the last bits with thread interleaving. Here `-t N` is both faster *and*
bit-reproducible.

### Performance (one call, 12M hits × 20k TSS; 4-core box)

pauseIndex-style workload (`-b v`, stranded `-p/-m`):

| binary @ setting | wall | vs original `-t 6` |
|---|--:|--:|
| `make_heatmap` (original) `-t 1` | 145.5 s | — |
| `make_heatmap` (original) `-t 6` *(what the pipelines ran)* | 43.2 s | 1.0× |
| `make_heatmap_optimized` `-t 1` | 4.6 s | 9.4× |
| **`make_heatmap_optimized` `-t 6`** | **3.3 s** | **13×** |

The bulk of the win is the serial windowed lookup (9.4× at `-t 1`); threading adds ~1.4×
on top at `-t 6` as a drop-in for the pipelines' hard-coded `-t 6`, no caller changes.
(For contrast, the **archived serial build** regressed to **6.8 s at `-t 6`** — slower
than its own `-t 1` — because of the global lock this build removes.)

The workload is memory-bandwidth-bound once the lock is gone, so scaling is sub-linear
(~1.4–2× over the single-thread path, not N×) and flattens past ~4–6 threads. Peak memory
is modest: the per-thread delta lists are sized to intersections per block, not the whole
matrix (~543 MB vs ~404 MB single-thread on the run above).

### How to run it

- **`-t 1`** (or a `-DSINGLE` build) — the serial path: 2–13× over the original,
  byte-identical, fully reproducible. Use when you are not giving it multiple cores.
- **`-t N > 1`** — when the job reserves cores (the pipelines' `-t 6` case). Byte-identical
  at every thread count, so it is a safe drop-in for the existing `-t 6` call sites and
  fixes their lock regression.

### Tests

Two self-contained harnesses (`g++` + `perl` + coreutils) build the reference from
`make_heatmap.cpp` and the candidate from `make_heatmap_optimized.cpp` and byte-diff them:

```bash
bash tests/run_harness.sh     # -t 1 golden-master across the full option matrix + parser-equivalence fuzz
bash tests/run_optimized.sh    # -t {1,2,4} all byte-identical to the reference (+ multi-index, integer-exact)
MH_THREADS="1 2 3 4 6" bash tests/run_optimized.sh
```

Rebuild both binaries on O2 and re-run there before trusting a swapped `/n/data1` binary
— each harness rebuilds the reference from source, validating byte-identity under
whatever compiler/libstdc++ the lab uses.
