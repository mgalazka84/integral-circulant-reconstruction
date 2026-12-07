"""Reproduce the exact, exhaustive verification in the paper (Python 3)."""

import argparse
from collections import Counter
from math import gcd
import platform
from time import perf_counter

from icg import Order


PAPER_CASES = [(2, 3, 3), (2, 3, 4), (2, 3, 5), (2, 5, 3), (3, 5, 3), (3, 7, 2), (4, 11, 2)]
BELOW_BOUND_CASES = [(3, 3, 1), (4, 3, 1), (3, 3, 2), (4, 7, 1),
                     (4, 3, 2), (4, 5, 2), (4, 7, 2)]


class MobiusOracle:
    """Direct gcd-class sum, independent of the two-axis transforms in icg.py."""

    def __init__(self, a, q, b):
        n = 2 ** a * q ** b
        self.n = n
        divisors = sorted(2 ** i * q ** j for i in range(a + 1) for j in range(b + 1))
        phi = {1: 1}
        mu = {1: 1}
        for d in divisors[1:]:
            primes = [p for p in (2, q) if d % p == 0]
            value = d
            for p in primes:
                value = value // p * (p - 1)
            phi[d] = value
            mu[d] = 0 if any(d % (p*p) == 0 for p in primes) else (-1) ** len(primes)
        self.proper = divisors[:-1]
        self.weights = [phi[h] for h in divisors]
        self.columns = []
        for d in self.proper:
            s = n // d
            column = []
            for h in divisors:
                quotient = s // gcd(s, n // h)
                column.append(mu[quotient] * phi[s] // phi[quotient])
            self.columns.append(column)

    def histogram(self, row_values):
        counts = Counter()
        for x, w in zip(row_values, self.weights):
            counts[x] += w
        return sorted(counts.items())

    def forward(self, divisors):
        selected = set(divisors)
        row_values = [0] * len(self.weights)
        for d, col in zip(self.proper, self.columns):
            if d in selected:
                row_values = [x + y for x, y in zip(row_values, col)]
        return self.histogram(row_values)


def gray_histograms(oracle):
    """Yield the divisor mask and its independently computed ordinary histogram."""
    count = 1 << len(oracle.proper)
    row_values = [0] * len(oracle.weights)
    for k in range(count):
        mask = k ^ (k >> 1)
        if k:
            bit = k & -k
            column = oracle.columns[bit.bit_length() - 1]
            if mask & bit:
                row_values = [v + c for v, c in zip(row_values, column)]
            else:
                row_values = [v - c for v, c in zip(row_values, column)]
        yield mask, oracle.histogram(row_values)


def exhaustive(a, q, b):
    family = Order(a, q, b)
    oracle = MobiusOracle(a, q, b)
    for mask, histogram in gray_histograms(oracle):
        expected = [d for i, d in enumerate(oracle.proper) if mask & (1 << i)]
        recovered = family.recover(histogram)
        if recovered != expected:
            raise AssertionError((family.n, expected, recovered))
    return 1 << len(oracle.proper)


def check_injectivity(a, q, b):
    """Compare full histograms directly, without calling the inverse algorithm."""
    oracle = MobiusOracle(a, q, b)
    witnesses = {}
    for mask, histogram in gray_histograms(oracle):
        key = tuple(histogram)
        if key in witnesses:
            raise AssertionError((oracle.n, witnesses[key], mask, histogram))
        witnesses[key] = mask
    return len(witnesses)


def benchmark():
    print(f"{platform.python_implementation()} {platform.python_version()}, "
          f"{platform.system()} {platform.machine()}, one process")
    try:
        with open("/proc/cpuinfo", encoding="utf-8") as cpuinfo:
            for line in cpuinfo:
                if line.startswith("model name"):
                    print(line.split(":", 1)[1].strip())
                    break
    except OSError:
        pass
    print("mode,a,q,b,n,divisor_sets,wall_seconds")
    for mode, cases, check in (("reconstruct", PAPER_CASES, exhaustive),
                               ("distinct", BELOW_BOUND_CASES, check_injectivity)):
        total = 0
        for a, q, b in cases:
            start = perf_counter()
            count = check(a, q, b)
            elapsed = perf_counter() - start
            total += count
            print(f"{mode},{a},{q},{b},{2**a*q**b},{count},{elapsed:.3f}", flush=True)
        print(f"{mode}_total={total}", flush=True)


def check_walks(n, divisors, histogram):
    """Check all n power sums using closed walks in the explicit gcd graph."""
    steps = [v for v in range(1, n) if gcd(v, n) in divisors]
    walk_counts = [1] + [0] * (n - 1)
    for power in range(1, n + 1):
        walk_counts = [sum(walk_counts[(v - step) % n] for step in steps)
                       for v in range(n)]
        spectral_trace = sum(mult * value ** power for value, mult in histogram)
        if spectral_trace != n * walk_counts[0]:
            raise AssertionError((n, divisors, power))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--paper", action="store_true", help="reconstruct all divisor sets at the seven reported orders")
    group.add_argument("--benchmarks", action="store_true", help="time reconstruction and below-bound injectivity checks")
    group.add_argument("--order", type=int, nargs=3, metavar=("A", "Q", "B"))
    args = parser.parse_args()
    if args.benchmarks:
        benchmark()
        return
    cases = PAPER_CASES if args.paper else [tuple(args.order)]
    print("a,q,b,n,divisor_sets")
    total = 0
    for a, q, b in cases:
        count = exhaustive(a, q, b)
        total += count
        print(f"{a},{q},{b},{2**a*q**b},{count}", flush=True)
    print(f"total={total}")


if __name__ == "__main__":
    main()
