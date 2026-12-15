# muse-crack128-entry4

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/tachyon0215/muse-crack128-entry4/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/tachyon0215/muse-crack128-entry4/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![Python](https://img.shields.io/badge/python-3.13-blue)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

A fast, deterministic prime factorer in pure Python (standard library
only), written for the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).

## What it does

`main.py` reads the single case file in `/input` — line 1 is N
(1 ≤ N ≤ 128), followed by N integers X (2 ≤ X ≤ 2^62 − 1) — and writes
`/output/<id>.out` with one line per integer: its prime factors in
non-decreasing order, repeated with multiplicity, separated by single
spaces.

## How it works

1. Small factors are stripped in bulk with a primorial gcd, then by
   trial division over the primes below 1000.
2. Primality is decided by a Miller–Rabin test whose base set is
   deterministic for every integer below 2^64.
3. Perfect powers are detected with integer k-th roots and the root is
   factored recursively.
4. One bounded Pollard p−1 shot is tried.
5. Remaining composites are split with Pollard–Brent rho using batched
   gcd, with fixed parameter sequences so every run is deterministic.

## License

MIT — see [LICENSE](LICENSE).
