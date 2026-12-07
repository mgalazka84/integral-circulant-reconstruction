"""Reconstruct integral circulants of promised order 2**a * q**b, q > 2**(a-1).

q is supplied as an odd prime. Spectra are lists of distinct (value, multiplicity)
pairs in any order. All arithmetic is exact, with no external dependencies.
"""

import argparse
from bisect import bisect_left
from itertools import groupby
import json
import sys


class InvalidSpectrum(ValueError):
    """A malformed histogram or a histogram not realized in the specified class."""


def exact_quotient(numerator, denominator):
    value, remainder = divmod(numerator, denominator)
    if remainder:
        raise InvalidSpectrum("required divisibility fails")
    return value


def unique_value(values):
    if len(values) != 1:
        raise InvalidSpectrum("a parity step did not identify a unique value")
    return values[0]


def integer_pairs(spectrum):
    """Read the binary-integer pairs shared by both input modes."""
    for pair in spectrum:
        if not isinstance(pair, (tuple, list)) or len(pair) != 2:
            raise InvalidSpectrum("expected pairs of integers")
        x, count = pair
        if type(x) is not int or type(count) is not int:
            raise InvalidSpectrum("expected an integral eigenvalue and multiplicity")
        if count <= 0:
            raise InvalidSpectrum("multiplicities must be positive")
        yield x, count


class Order:
    """Prime-power decomposition is part of the promised input."""

    @classmethod
    def from_n(cls, n):
        """Recover the factors when the odd part is promised to be a prime power."""
        if type(n) is not int or n < 6 or n % 2:
            raise ValueError("the order must be a positive even integer with odd part > 1")
        a = (n & -n).bit_length() - 1
        odd = n >> a
        if odd == 1:
            raise ValueError("the odd part must be a prime power")
        length = odd.bit_length()
        for exponent in range(length - 1, 1, -1):
            low, high = 2, 1 << ((length + exponent - 1) // exponent)
            while low <= high:
                root = (low + high) // 2
                power = root ** exponent
                if power == odd:
                    return cls(a, root, exponent)
                if power < odd:
                    low = root + 1
                else:
                    high = root - 1
        return cls(a, odd, 1)

    def __init__(self, a, q, b):
        if any(type(x) is not int for x in (a, q, b)):
            raise ValueError("the factorization requires three integers")
        if a < 1 or b < 1 or q < 3 or q % 2 == 0:
            raise ValueError("a and b must be positive and q an odd prime")
        if a > q.bit_length():  # q is odd and exceeds 1
            raise ValueError("the reconstruction theorem requires q > 2**(a-1)")
        self.a, self.q, self.b = a, q, b
        self.qpowers = [1]
        for _ in range(b):
            self.qpowers.append(self.qpowers[-1] * q)
        self.qweights = [1] + [(q - 1) * x for x in self.qpowers[:-1]]
        self.twoweights = [1] + [1 << i for i in range(a)]
        self.n = (1 << a) * self.qpowers[-1]
        self.divisor = [[self.n // ((1 << i) * power) for power in self.qpowers]
                        for i in range(a + 1)]
        self.classes = (a + 1) * (b + 1)

    def q_transform(self, coefficients):
        """One eigenvalue per q-character order, from coefficients by element order."""
        values = [0] * (self.b + 1)
        prefix = 0
        for j, coefficient in enumerate(coefficients):
            prefix += self.qweights[j] * coefficient
            value = prefix
            if j < self.b:
                value -= self.qpowers[j] * coefficients[j + 1]
            values[self.b - j] = value
        return values

    def spectrum(self, divisors):
        """Return the sorted spectrum of the graph specified by proper gcd divisors."""
        selected = set()
        for d in divisors:
            if type(d) is not int or d <= 0 or d >= self.n or self.n % d:
                raise ValueError("invalid proper divisor")
            if d in selected:
                raise ValueError("repeated divisor")
            selected.add(d)
        bits = [[int(d in selected) for d in row] for row in self.divisor]
        prefix = [sum(w * bit for w, bit in zip(self.twoweights, column))
                  for column in zip(*bits)]
        entries = list(zip(self.q_transform(prefix), self.qweights))
        for i in range(self.a, 0, -1):
            row = [v - (1 << i) * bit for v, bit in zip(prefix, bits[i])]
            multiplicity = self.twoweights[self.a - i + 1]
            entries.extend((x, multiplicity * w)
                           for x, w in zip(self.q_transform(row), self.qweights))
            prefix = [v - self.twoweights[i] * bit for v, bit in zip(prefix, bits[i])]
        entries.sort()
        return [(value, sum(w for _, w in group))
                for value, group in groupby(entries, key=lambda pair: pair[0])]

    def digits(self, number, first_cap, later_cap):
        """Decode weights 1, (q-1), q(q-1), ... under the digit bounds."""
        if number < 0:
            raise InvalidSpectrum("negative digit sum")
        rest, first = divmod(number, self.q - 1)
        digits = [first]
        for _ in range(self.b):
            rest, digit = divmod(rest, self.q)
            digits.append(digit)
        if rest or first > first_cap or any(x > later_cap for x in digits[1:]):
            raise InvalidSpectrum("digit outside its allowed range")
        return digits

    def recover(self, spectrum):
        """Return the unique sorted divisor set, or raise InvalidSpectrum."""
        if not 1 <= len(spectrum) <= self.classes:
            raise InvalidSpectrum("incorrect number of distinct eigenvalues")
        pairs = []
        for x, count in integer_pairs(spectrum):
            if abs(x) >= self.n or count > self.n:
                raise InvalidSpectrum("eigenvalue or multiplicity outside the input range")
            pairs.append((x, count))
        pairs.sort()
        values = [x for x, _ in pairs]
        masses = [count for _, count in pairs]
        if any(x == y for x, y in zip(values, values[1:])) or sum(masses) != self.n:
            raise InvalidSpectrum("keys must be distinct and multiplicities must sum to n")

        def subtract(row, multiplicity):
            for value, weight in zip(self.q_transform(row), self.qweights):
                position = bisect_left(values, value)
                if position == len(values) or values[position] != value:
                    raise InvalidSpectrum("required eigenvalue is absent")
                masses[position] -= multiplicity * weight
                if masses[position] < 0:
                    raise InvalidSpectrum("required multiplicity is absent")

        degree = values[-1]
        second = unique_value([x for x, m in pairs if (m - int(x == degree)) % 2])
        a = self.a
        half = 1 << (a - 1)
        top = self.digits(exact_quotient(degree - second, 2 * half), 1, 1)
        prefix = self.digits(exact_quotient(degree + second, 2), half - 1, half)
        bits = [None] * (a + 1)
        bits[a] = top
        subtract([p + half * z for p, z in zip(prefix, top)], 1)
        subtract([p - half * z for p, z in zip(prefix, top)], 1)
        for t in range(2, a + 1):
            multiplicity = self.twoweights[t]
            # The weight is a power of two. Lower bits test divisibility,
            # and the bit at the weight records parity of the quotient.
            if any(count & (multiplicity - 1) for count in masses):
                raise InvalidSpectrum("required divisibility fails")
            odd = [x for x, count in zip(values, masses)
                   if count & multiplicity]
            eigenvalue = unique_value(odd)
            i = a - t + 1
            total = sum(p * w for p, w in zip(prefix, self.qweights))
            row_bits = self.digits(exact_quotient(total - eigenvalue, 1 << i), 1, 1)
            bits[i] = row_bits
            subtract([p - (1 << i) * z for p, z in zip(prefix, row_bits)], multiplicity)
            prefix = [p - self.twoweights[i] * z for p, z in zip(prefix, row_bits)]
        bits[0] = prefix
        if any(masses) or prefix[0] != 0 or any(z not in (0, 1) for z in prefix):
            raise InvalidSpectrum("the residual row is not a loopless binary symbol")
        divisors = sorted(d for row, labels in zip(bits, self.divisor)
                          for bit, d in zip(row, labels) if bit)
        if self.spectrum(divisors) != pairs:
            raise InvalidSpectrum("the reconstructed divisor set has a different spectrum")
        return divisors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("spectrum", "recover"))
    parser.add_argument("file", nargs="?", help="JSON file (default: standard input)")
    args = parser.parse_args()
    try:
        if args.file is None:
            data = json.load(sys.stdin)
        else:
            with open(args.file, encoding="utf-8") as stream:
                data = json.load(stream)
        if any(key in data for key in ("a", "q", "b")):
            order = Order(data["a"], data["q"], data["b"])
            if "n" in data and data["n"] != order.n:
                raise ValueError("n and the supplied factorization disagree")
        elif "n" in data or args.operation == "spectrum":
            order = Order.from_n(data["n"])
        else:
            total = sum(count for _, count in integer_pairs(data["spectrum"]))
            order = Order.from_n(total)
        if args.operation == "spectrum":
            result = {"n": order.n, "spectrum": order.spectrum(data["divisors"])}
        else:
            result = {"n": order.n, "realizable": True,
                      "divisors": order.recover(data["spectrum"])}
    except InvalidSpectrum as error:
        print(json.dumps({"realizable": False, "reason": str(error)}))
        return 1
    except (OSError, KeyError, TypeError, ValueError) as error:
        parser.exit(2, f"invalid input: {error}\n")
    print(json.dumps(result))
    return 0


if __name__ == "__main__":
    sys.exit(main())
