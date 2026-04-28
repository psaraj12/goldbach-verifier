# Goldbach Verifier

A high-performance Goldbach conjecture verifier that checks every even number in a given range can be expressed as the sum of two primes.

## Results

- **500 billion** even numbers verified at 10^18 in **40 minutes** on Intel i5-1235U (4P + 8E cores, 16GB RAM)
- **206 M/s** throughput on a laptop (Intel i5-1235U, 12 threads)
- **99.99% QHot cache hit rate** — only 0.004 sieve probes per N on average
- **Zero failures** across all tested ranges

## Algorithm

The verifier uses a simple two-layer approach:

**For each even N, find primes p and q such that N = p + q.**

1. **QHot cache lookup** — A ring buffer of 1024 recently proven prime q values. For each cached q, check if p = N - q is a small anchor prime via a byte-array lookup. Hits ~99.99% of the time, requiring no sieve access at all.

2. **Anchor scan with segmented sieve** — When QHot misses, iterate through small anchor primes p. For each p, compute q = N - p and test primality using a segmented sieve (fast prefilter) followed by deterministic Miller-Rabin (confirmation before caching). The first valid pair is recorded and q enters the QHot cache.

### Why it works

The key insight is **q-reuse**: when a large prime q satisfies N = p + q, the same q likely satisfies N' = p' + q for nearby even numbers N', where p' is a different small anchor prime. A 1024-entry cache with a wide anchor prime pool (up to 1M) captures this locality, making the expensive sieve+MR path extremely rare.

### Verification integrity

Every q that enters the QHot cache is confirmed by deterministic 64-bit Miller-Rabin (using the Eppstein 7-base set, correct for all n < 3.3×10^24). The sieve acts as a fast prefilter — only sieve-positive candidates are MR-tested. This ensures zero false positives in the cache.

Thread-0 samples are logged to `thread0_samples.csv` for independent verification with an external primality checker.

## Build

```bash
g++ -O3 -march=native -fopenmp -o goldbach_verifier goldbach_verifier.cpp
```

Requires:
- C++17 compiler (GCC 8+ or Clang 7+)
- OpenMP support
- 128-bit integer support (`__uint128_t`)

## Usage

```bash
./goldbach_verifier <start> <end> <block_bits> <threads> [p_anchor_limit] [sample_limit] [sample_thread_id]
```

### Parameters

| Parameter | Description | Default |
|---|---|---|
| `start` | First even number to verify | (required) |
| `end` | Last even number to verify | (required) |
| `block_bits` | Sieve block size = 2^block_bits even numbers | (required) |
| `threads` | Number of OpenMP threads | (required) |
| `p_anchor_limit` | Maximum anchor prime p to try | 1000000 |
| `sample_limit` | Number of (N,p,q) triples to log | 10000 |
| `sample_thread_id` | Which thread to sample from | 0 |

### Examples

```bash
# Quick test: 5 billion even numbers at 10^18
./goldbach_verifier 1000000000000000000 1000000010000000000 24 12 1000000

# Large run: 500 billion even numbers at 10^18
./goldbach_verifier 1000000000000000000 1000001000000000000 24 12 1000000 1000000

# Sample from thread 5 instead of thread 0
./goldbach_verifier 1000000000000000000 1000000010000000000 24 12 1000000 10000 5

# Disable sampling for maximum throughput
./goldbach_verifier 1000000000000000000 1000001000000000000 24 12 1000000 0

# Small range for validation
./goldbach_verifier 6 100000000 24 4 1000000
```

### Output

```
goldbach_sieve_simple_qhot_verified
Range: [1000000000000000000 .. 1000001000000000000]
Block bits: 24 | Threads: 12
P-anchor limit: 1000000 | QHot size: 1024
Sample thread: 0 | Sample limit: 1000000 | Sample file: thread0_samples.csv
Building base primes up to 1000000... done. Base primes: 78497

Coverage: 500000000001 / 500000000001
Misses:   0
Tries/N:  0.003693
QHot %:   99.986584%
Time:     2424.482018 s
Throughput: 206.229618 M/s
```

### Sample verification

The selected thread logs `(N, p, q, source)` tuples to `thread<id>_samples.csv`. Verify independently:

```python
# verify_samples.py
import csv
import sys

try:
    import sympy as sp
except ImportError:
    print("sympy is not installed. Install with: pip install sympy")
    sys.exit(1)

file_name = sys.argv[1] if len(sys.argv) > 1 else "thread0_samples.csv"

total = 0
bad = 0
source_counts = {}

with open(file_name, newline="") as f:
    reader = csv.DictReader(f)
    for row in reader:
        total += 1
        N = int(row["N"])
        p = int(row["p"])
        q = int(row["q"])
        source = row.get("source", "")
        source_counts[source] = source_counts.get(source, 0) + 1

        p_prime = sp.isprime(p)
        q_prime = sp.isprime(q)
        sum_ok = (p + q == N)

        if not (sum_ok and p_prime and q_prime):
            bad += 1
            print(f"BAD: N={N} p={p} q={q} source={source} sum_ok={sum_ok} p_prime={p_prime} q_prime={q_prime}")

print("Checked:", total)
print("Bad:", bad)
print("Source counts:", source_counts)

if bad == 0:
    print("All sampled Goldbach pairs are valid.")
else:
    print("Some sampled pairs failed.")
    sys.exit(2)

```

## Performance

Tested on Intel i5-1235U (4P + 8E cores, 16GB RAM):

| Range | Even numbers | Time | Throughput | QHot % |
|---|---|---|---|---|
| 10^18 + 10B | 5 × 10^9 | 24s | 206 M/s | 99.99% |
| 10^18 + 1T | 5 × 10^11 | 40 min | 206 M/s | 99.99% |

### Tuning tips

- **block_bits=24** is optimal for most systems (2MB sieve bitmap fits L2 cache)
- **p_anchor_limit=1000000** gives ~78K anchor primes — wide enough for 99.99% QHot hit rate
- Thread count should match physical cores; hyperthreading gives diminishing returns
- Memory usage: ~1MB for anchor lookup + ~1MB sieve bitmap per thread

## How it differs from traditional approaches

Most Goldbach verifiers use a segmented sieve over the full range and check each even N by scanning small primes. This verifier inverts the approach:

1. **The sieve is a prefilter, not the core algorithm.** The segmented sieve is built per block but most N values never consult it — QHot resolves them via a simple subtraction and table lookup.

2. **Miller-Rabin confirms, sieve suggests.** Because the sieve uses only primes up to `p_anchor_limit` (not √N), it may have false positives for large q. Every sieve hit is MR-confirmed before entering QHot, ensuring correctness without needing a full-range sieve.

3. **Q-reuse is the core insight.** A proven prime q near 10^18 works as the large component for many consecutive even numbers, paired with different small anchor primes p. The 1024-entry QHot cache exploits this locality.

## License

MIT
