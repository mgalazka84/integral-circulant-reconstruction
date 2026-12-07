# Spectral reconstruction of integral circulant graphs

Companion code for *Reconstructing integral circulant graphs of order 4qᵇ from their spectra in polylogarithmic time*, by Marek Gałązka and Hanna Wdowicka.

The algorithm takes the ordinary adjacency spectrum as a list of integer eigenvalues with positive multiplicities. It returns the unique set of proper divisors D for which two residues x and y modulo n are adjacent exactly when gcd(x − y, n) belongs to D. It also recognizes spectral realizability within the prescribed family.

## Domain and representation

The order is n = 2ᵃqᵇ with a,b ≥ 1, an odd prime q, and q > 2ᵃ⁻¹ (that is, q > 2**(a-1)). This includes every order 4qᵇ and every order 8qᵇ with q ≥ 5. Empty and disconnected graphs are allowed. The statement concerns integral circulant graphs at this order.

Supply the three factorization fields `a`, `q`, `b`, or supply `n` alone. For `recover`, supplying just `spectrum` also works: its multiplicities sum to the order. In all formats the prime-power shape of the order is a promise. The integer-only perfect-power routine recovers the factors from that promise. Primality certification is outside the input contract. Each spectral value must occur in a single pair. Pair order is arbitrary. All computations use Python integer arithmetic. Python 3.8 or later is sufficient. There are no package dependencies.

## Run the reconstruction

```sh
python3 icg.py recover example.json
```

The example has order 200. Its result is

```json
{"n": 200, "realizable": true, "divisors": [2, 5, 8, 20, 25, 50]}
```

Generate that spectrum directly with

```sh
printf '%s\n' '{"n":200,"divisors":[2,5,8,20,25,50]}' | python3 icg.py spectrum
```

Both commands accept a JSON file or standard input. The output of `spectrum` can be piped straight into `recover`. Exit status 0 denotes success, 1 denotes rejection of the candidate histogram, and 2 denotes an invalid command or order. The Python API provides `Order(a, q, b).spectrum(D)`, `Order(a, q, b).recover(pairs)` and `Order.from_n(n)`. The recognition error is `InvalidSpectrum`.

## Reproduce the checks

```sh
python3 -m unittest -v
python3 verify.py --paper
```

The independent forward calculation in `verify.py` uses the Möbius formula for each Ramanujan sum on the full divisor lattice. A Gray-code traversal updates those exact sums and compares the inverse with the generating set for **every** divisor mask. The paper run covers 202,752 inputs across orders 108, 324, 392, 500, 972, 1,000 and 1,936. The exact output is in `paper-results.txt`. A single order can be tested with `python3 verify.py --order A Q B`. Exhaustive verification visits exponentially many sets even though one reconstruction runs in polylogarithmic time in n.

Use `python3 verify.py --benchmarks` to reproduce the timed reconstruction run and a separate injectivity check below the prime bound. At each of the orders 24, 48, 72, 112, 144, 400 and 784, the latter compares the complete, sorted eigenvalue histograms of all divisor sets without running the inverse. The measured wall times, platform and counts for all 52,352 below-bound cases are in `benchmark-results.txt`. Timings depend on the machine.

The unit tests also compare spectral power sums with exact closed-walk counts in explicit adjacency graphs for every divisor set at orders 12 and 20, test negative instances at order 6, exercise coincident eigenvalues and disconnected graphs, and compare the reconstruction with the independent oracle on larger orders. The manuscript proves correctness for all admissible inputs.
