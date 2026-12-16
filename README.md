# divisor-sum-sprint

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/madinzgod/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/madinzgod/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Fastest-Python divisor sums for up to 128 integers below 2^62: a primorial
gcd strips small factors in one C-level call, deterministic Miller-Rabin
(seven bases, exact below 2^64) settles primes, and perfect squares split
by integer square root. Every remaining composite is batch-trial-divided
against all primes up to 24576 at once through a remainder tree over the
primorial, close-prime products fall to a Fermat probe, and the truly
hard leftovers are factored together: Pollard-Brent lanes CRT-packed into
one big integer, so a single C-level mulmod advances every lane at once,
repacking smaller as lanes split. Sigma is built from prime exponents,
exact at any size.

## Run it

```sh
python3 main.py < input.txt
```

In grading it reads the single file in `/input` and writes the matching
file in `/output`, as the bounty rules require.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
