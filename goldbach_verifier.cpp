#include <bits/stdc++.h>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

using u64 = uint64_t;
using u32 = uint32_t;
using u8  = uint8_t;

// ------------------ Deterministic 64-bit Miller-Rabin ------------------
// Used only to confirm segmented-sieve hits before recording q into QHot.
// This keeps QHot trusted even when the segment sieve is built with only small primes.

static inline u64 mod_mul64(u64 a, u64 b, u64 mod) {
    return (u64)((__uint128_t)a * b % mod);
}

static inline u64 mod_pow64(u64 a, u64 d, u64 mod) {
    u64 r = 1;
    while (d) {
        if (d & 1ULL) r = mod_mul64(r, a, mod);
        a = mod_mul64(a, a, mod);
        d >>= 1ULL;
    }
    return r;
}

static bool is_prime64(u64 n) {
    if (n < 2) return false;
    static const u64 small[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (u64 p : small) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }

    u64 d = n - 1;
    int s = 0;
    while ((d & 1ULL) == 0) {
        d >>= 1ULL;
        ++s;
    }

    static const u64 bases[] = {2ULL, 325ULL, 9375ULL, 28178ULL, 450775ULL, 9780504ULL, 1795265022ULL};
    for (u64 a : bases) {
        if (a >= n) continue;
        u64 x = mod_pow64(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool witness = true;
        for (int r = 1; r < s; ++r) {
            x = mod_mul64(x, x, n);
            if (x == n - 1) {
                witness = false;
                break;
            }
        }
        if (witness) return false;
    }
    return true;
}

// ------------------ Prime Generation ------------------

static vector<u32> base_primes;

void build_base_primes(u32 limit) {
    vector<bool> is_prime((size_t)limit + 1, true);
    is_prime[0] = false;
    if (limit >= 1) is_prime[1] = false;

    for (u32 i = 2; (u64)i * i <= limit; ++i) {
        if (is_prime[i]) {
            for (u64 j = (u64)i * i; j <= limit; j += i)
                is_prime[(size_t)j] = false;
        }
    }

    base_primes.clear();
    for (u32 i = 3; i <= limit; i += 2) {
        if (is_prime[i]) base_primes.push_back(i);
    }
}

// ------------------ Segmented Sieve ------------------

struct SegSieve {
    u64 lo = 0, hi = 0;
    vector<u8> bits;

    void build(u64 slo, u64 shi) {
        if (slo < 3) slo = 3;
        if ((slo & 1ULL) == 0) ++slo;

        lo = slo;
        hi = shi;

        u64 nbits  = (hi > lo) ? ((hi - lo) / 2 + 1) : 0;
        u64 nbytes = (nbits + 7) / 8;

        bits.assign((size_t)nbytes, 0xFF);

        if ((nbits & 7ULL) && nbytes > 0)
            bits[(size_t)nbytes - 1] &= (u8)((1u << (nbits & 7ULL)) - 1u);

        for (u32 p : base_primes) {
            u64 pp = (u64)p * p;
            if (pp >= hi) break;

            u64 start;
            if (pp >= lo) {
                start = pp;
            } else {
                u64 rem = lo % p;
                start = (rem == 0) ? lo : lo + (p - rem);
            }

            if ((start & 1ULL) == 0) start += p;
            if (start == p) start += 2ULL * p;

            u64 b = (start - lo) >> 1;
            for (; b < nbits; b += p)
                bits[(size_t)(b >> 3)] &= (u8)~(1u << (b & 7));
        }
    }

    inline bool is_prime(u64 q) const {
        if (q < 3 || (q & 1ULL) == 0) return q == 2;
        if (q < lo || q >= hi) return false;

        u64 b = (q - lo) >> 1;
        return (bits[(size_t)(b >> 3)] >> (b & 7)) & 1u;
    }
};

// ------------------ Simple QHot ------------------
// QHot stores only q values already proven prime by the segmented sieve.
// During reuse, we only need to check whether p = N - q is a small anchor prime.

static constexpr int QHOT_SIZE = 1024;

struct QHot {
    u64 buf[QHOT_SIZE];
    int pos = 0;
    int count = 0;

    inline void record(u64 q) {
        if (q < 3 || ((q & 1ULL) == 0)) return;

        buf[pos] = q;
        ++pos;
        if (pos == QHOT_SIZE) pos = 0;

        if (count < QHOT_SIZE) ++count;
    }

    inline bool hit(u64 N, u64 p_limit, const vector<u8>& anchor_lookup,
                    u64& p_out, u64& q_out) const {
        // Newest q first. This keeps reuse local and simple.
        for (int i = 0; i < count; ++i) {
            int idx = pos - 1 - i;
            if (idx < 0) idx += QHOT_SIZE;

            u64 q = buf[idx];
            if (q >= N) continue;

            u64 p = N - q;
            if (p >= 3 && p <= p_limit && anchor_lookup[(size_t)p]) {
                p_out = p;
                q_out = q;
                return true;
            }
        }
        return false;
    }
};

// ------------------ Main ------------------

int main(int argc, char** argv) {
    if (argc < 5) {
        cout << "Usage: " << argv[0]
             << " <start> <end> <block_bits> <threads> [p_anchor_limit] [sample_limit] [sample_thread_id]\n\n";
        cout << "Example:\n";
        cout << "  " << argv[0]
             << " 1000000000000000000 1000000010000000000 24 24 1000000 10000 0\n";
        return 1;
    }

    u64 start = strtoull(argv[1], nullptr, 10);
    u64 end   = strtoull(argv[2], nullptr, 10);
    int block_bits = atoi(argv[3]);
    int threads    = atoi(argv[4]);
    u64 p_anchor_limit = (argc >= 6) ? strtoull(argv[5], nullptr, 10) : 1000000ULL;
    u64 sample_limit   = (argc >= 7) ? strtoull(argv[6], nullptr, 10) : 10000ULL;
    int sample_tid     = (argc >= 8) ? atoi(argv[7]) : 0;

    if (start & 1ULL) ++start;
    if (end & 1ULL) --end;
    if (start < 6) start = 6;//avoids unwanted branches to be handled for N =4
    if (start > end) {
        cerr << "Invalid range after even adjustment.\n";
        return 1;
    }

    u64 BLOCK = 1ULL << block_bits;   // number of even Ns per half-span unit from original file
    u64 SPAN  = 2ULL * BLOCK;         // actual N distance covered by one block

    // We only scan p anchors up to p_anchor_limit.
    // The local segmented sieve is a fast prefilter for q = N - p.
    // Each sieve hit is confirmed by deterministic Miller-Rabin before recording q.
    u64 prime_limit64 = p_anchor_limit;
    if (prime_limit64 > numeric_limits<u32>::max()) {
        cerr << "p_anchor_limit too large for u32 base prime table: " << prime_limit64 << "\n";
        return 1;
    }

    cout << "goldbach_sieve_simple_qhot_verified\n";
    cout << "Range: [" << start << " .. " << end << "]\n";
    cout << "Block bits: " << block_bits << " | Threads: " << threads << "\n";
    cout << "P-anchor limit: " << p_anchor_limit << " | QHot size: " << QHOT_SIZE << "\n";
    if (sample_limit > 0) {
        cout << "Sample thread: " << sample_tid << " | Sample limit: " << sample_limit
             << " | Sample file: thread" << sample_tid << "_samples.csv\n";
    } else {
        cout << "Sampling: disabled\n";
    }
    cout << "Building base primes up to " << prime_limit64 << "..." << flush;

    auto setup0 = chrono::steady_clock::now();
    build_base_primes((u32)prime_limit64);
    auto setup1 = chrono::steady_clock::now();
    double setup_sec = chrono::duration<double>(setup1 - setup0).count();

    cout << " done. Base primes: " << base_primes.size()
         << " | Setup: " << fixed << setprecision(3) << setup_sec << " s\n";

    if (p_anchor_limit > (u64)numeric_limits<size_t>::max() - 1) {
        cerr << "p_anchor_limit too large for lookup vector.\n";
        return 1;
    }

    vector<u8> anchor_lookup((size_t)p_anchor_limit + 1, 0);
    for (u32 p : base_primes) {
        if ((u64)p <= p_anchor_limit)
            anchor_lookup[(size_t)p] = 1;
        else
            break;
    }

    vector<pair<u64, u64>> blocks;
    for (u64 b = start; b <= end; ) {
        u64 blk_end = std::min<u64>(b + SPAN - 2ULL, end);
        blocks.push_back({b, blk_end});
        if (end - b < SPAN) break;
        b += SPAN;
    }

#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif

    u64 total = 0, verified = 0, tries = 0, qhot_hits = 0, misses = 0;

    auto t0 = chrono::steady_clock::now();

#pragma omp parallel
    {
        SegSieve seg;
        QHot qhot;

#ifdef _OPENMP
        int tid = omp_get_thread_num();
#else
        int tid = 0;
#endif
        ofstream sample;
        u64 sample_count = 0;
        if (tid == sample_tid && sample_limit > 0) {
            string sample_file = string("thread") + to_string(sample_tid) + "_samples.csv";
            sample.open(sample_file, ios::out | ios::trunc);
            sample << "N,p,q,source\n";
        }

        u64 l_total = 0, l_verified = 0, l_tries = 0, l_qhot = 0, l_misses = 0;

#pragma omp for schedule(static)
        for (size_t bi = 0; bi < blocks.size(); ++bi) {
            auto [blk, blk_end] = blocks[bi];

            // q = N - p, where p <= p_anchor_limit.
            // So q lies roughly in [blk - p_anchor_limit, blk_end - 3].
            u64 lo = (blk > p_anchor_limit ? blk - p_anchor_limit : 3ULL);
            u64 hi = blk_end + 2ULL;

            seg.build(lo, hi);

            for (u64 N = blk; N <= blk_end; N += 2ULL) {
                ++l_total;

                u64 sample_p = 0, sample_q = 0;
                if (qhot.hit(N, p_anchor_limit, anchor_lookup, sample_p, sample_q)) {
                    ++l_verified;
                    ++l_qhot;

                    if (tid == sample_tid && sample_count < sample_limit) {
                        sample << N << ',' << sample_p << ',' << sample_q << ",QHOT\n";
                        ++sample_count;
                    }

                    continue;
                }

                bool ok = false;

                for (u32 pr : base_primes) {
                    if ((u64)pr > p_anchor_limit) break;
                    if ((u64)pr >= N) break;

                    u64 q = N - pr;
                    ++l_tries;

                    if (seg.is_prime(q) && is_prime64(q)) {
                        ++l_verified;
                        qhot.record(q);

                        if (tid == sample_tid && sample_count < sample_limit) {
                            sample << N << ',' << pr << ',' << q << ",SIEVE\n";
                            ++sample_count;
                        }

                        ok = true;
                        break;
                    }
                }

                if (!ok) ++l_misses;
            }
        }

#pragma omp atomic
        total += l_total;
#pragma omp atomic
        verified += l_verified;
#pragma omp atomic
        tries += l_tries;
#pragma omp atomic
        qhot_hits += l_qhot;
#pragma omp atomic
        misses += l_misses;
    }

    auto t1 = chrono::steady_clock::now();
    double sec = chrono::duration<double>(t1 - t0).count();

    cout << fixed << setprecision(6);
    cout << "\nCoverage: " << verified << " / " << total << "\n";
    cout << "Misses:   " << misses << "\n";
    cout << "Tries/N:  " << (total ? (double)tries / (double)total : 0.0) << "\n";
    cout << "QHot %:   " << (total ? 100.0 * (double)qhot_hits / (double)total : 0.0) << "%\n";
    cout << "Time:     " << sec << " s\n";
    cout << "Throughput: " << (sec > 0.0 ? (double)total / sec / 1e6 : 0.0) << " M/s\n";

    if (misses != 0) return 2;
    return 0;
}
