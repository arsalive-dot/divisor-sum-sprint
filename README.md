# Divisor Sum Sprint

[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=divisor-sum-sprint)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/arsalive-dot/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=divisor-sum-sprint)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/arsalive-dot/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=divisor-sum-sprint)

Entry for the [Divisor Sum Sprint: Fastest Python](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=divisor-sum-sprint)
bounty on [make.fun](https://make.fun?utm_source=github&utm_medium=readme&utm_campaign=divisor-sum-sprint):
write sigma(X), the sum of all positive divisors, for up to 128 integers
X below 2^62, as fast as possible in Python 3.13 (standard library only).

`main.py` reads the single `.in` file in `/input` (or
`$MAKEFUN_INPUT_DIR`) — N, then N lines each holding one X — and writes
one exact answer per line to the matching `.out` file in `/output` (or
`$MAKEFUN_OUTPUT_DIR`).

How it stays fast:

- Small prime factors (up to 997) are stripped with a single gcd against
  their primorial instead of hundreds of trial divisions.
- Perfect squares reduce to their root, with exponents doubled.
- Primality uses the deterministic seven-base Miller-Rabin set that is
  exact below 2^64, so strong pseudoprimes are judged correctly.
- Remaining composites share one Pollard-Brent rho sequence run modulo
  the product of a chunk of them, so several hard semiprimes factor for
  little more than the cost of one; any number that sequence fails on
  falls back to individual rho runs with different constants.
- sigma is the exact product of (p^(e+1) - 1) / (p - 1) over the prime
  factorisation, with duplicate inputs answered from a cache.

## License

MIT — see [LICENSE](LICENSE).
