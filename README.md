# Crack 128 Big Numbers — Fastest Python

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Nghyuu/crack-128-entry-1/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Nghyuu/crack-128-entry-1/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Exact prime factorisation of up to 128 integers below 2^62, in pure
Python 3.13 standard library, optimised for least CPU time.

## Approach

Cheapest test first, so easy numbers never pay for hard machinery:

1. **Small-prime stripping** — trial division by every prime up to
   1000. Smooth inputs factor completely here, and a remainder whose
   square root the trial primes pass is prime.
2. **Deterministic Miller–Rabin** for integers below 2^64 (Jim
   Sinclair's seven-base set), using the C-implemented
   three-argument `pow()` for modular exponentiation.
3. **Square check** via `math.isqrt`, so prime squares split
   instantly instead of going through rho.
4. **CRT-packed Pollard–Brent rho** for the remaining hard
   composites, in groups of five: one big-integer iteration modulo
   the product of the group advances the rho sequence modulo every
   member at once, and a batched gcd (one per 64 steps) reveals
   whichever member shares a factor. Solved members drop out and
   the modulus shrinks, so the group costs little more than its
   single hardest member.
5. **Staged Pollard p−1** between rho phases: after a short rho
   warm-up that catches small factors, survivors are exponentiated
   by lcm(1..3000) in chunks with the C `pow()`, checking the gcd
   after each chunk so a factor is caught as soon as its p−1
   becomes smooth. Rho then resumes where it left off. A plain
   single-number rho is the fallback if a packed attempt
   degenerates.

Duplicate inputs are factored once. Output factors are sorted
non-decreasing, space-separated, one line per input.

## Usage

Reads the single `/input/<id>.in` file (`N` followed by `N`
integers) and writes `/output/<id>.out`. If `/input` has no `.in`
file, it reads stdin and writes stdout instead (for local testing).

```
python3 -P -s main.py
```
