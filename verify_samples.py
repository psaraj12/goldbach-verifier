#!/usr/bin/env python3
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
