# Archived — `make_heatmap_serial_optimized`

`make_heatmap_serial_optimized.cpp` is the **serial** first tier of the make_heatmap
optimization: windowed feature lookup + cached table pointers + manual line parsing →
**2–13× faster than the original at `-t 1`, byte-identical**. It is kept here **for
provenance only — do not deploy it.**

It has been **superseded by `../make_heatmap_optimized`**, which contains these exact
same serial optimizations *plus* byte-identical multi-threaded scaling. Concretely, the
current `make_heatmap_optimized`:

- built `-DSINGLE` (or run at `-t 1`) is **byte-for-byte identical** to this serial
  version — same algorithm, same output;
- at `-t N` stays byte-identical to the original at **every** thread count **and
  actually scales**. This serial build could not: it inherits the original's single
  global accumulation lock, so once the windowed lookup made matching cheap, its `-t N`
  became *slower* than its own `-t 1` (measured: `-t 6` 6.8 s vs `-t 1` 4.6 s on a
  12M-hit × 20k-TSS run). The parallel build removes that lock and brings `-t 6` to
  ~3.3 s. See `../NUMERICS.md`.

So anything this binary does, the current `make_heatmap_optimized` does identically (at
`-t 1`) or better (at `-t N`). If you ever need the serial build in isolation, rebuild
from the archived source — it is unchanged:

```bash
g++ -O3 -std=c++11 -pthread -o make_heatmap_serial_optimized make_heatmap_serial_optimized.cpp
# or the pthread-free single-threaded build:
g++ -O3 -std=c++11 -DSINGLE  -o make_heatmap_serial_optimized make_heatmap_serial_optimized.cpp
```
