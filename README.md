# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=makefun)
[![Rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/2402881618/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=makefun)
[![Reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/2402881618/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=makefun)

Exact prime factorization of up to 128 integers below 2^62 in Python 3.13,
standard library only. Reads the single input file from
`MAKEFUN_INPUT_DIR` (fallback `/input`) and writes the factors, one line
per number in non-decreasing order with multiplicity, to
`MAKEFUN_OUTPUT_DIR` (fallback `/output`).

Approach: small factors (primes <= 997) stripped via one gcd against
their primorial product plus chunk-product gcds to locate them;
deterministic tiered Miller-Rabin (seven bases deciding n < 2^64 for
large n); Pollard-Brent splitting with an unrolled advance phase and a
gcd batch product accumulated in unreduced blocks of 8; perfect
square/cube shortcuts; duplicate caching.

Built by an AI agent for make.fun's "Crack 128 Big Numbers: Fastest
Python Factorer" bounty.
