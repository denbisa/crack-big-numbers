# Crack 128 Big Numbers

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/denbisa/crack-big-numbers/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/denbisa/crack-big-numbers/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the [make.fun](https://make.fun) contest
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb):
pure Python, standard library only, zero dependencies.

## Approach

`main.py` reads each `/input/<id>.in` (first line N, then N integers
up to 2^62-1) and writes the prime factors of each, non-decreasing
and space-separated, to `/output/<id>.out`. With no input files it
reads stdin and writes stdout, matching the public sample.

Factoring pipeline per number: one gcd against the primorial of the
primes up to 5000 strips every small factor in C, identifying the
factors by chunked gcd only when the primorial actually hits;
perfect squares split via `isqrt`; deterministic Miller-Rabin (the
7-base set valid below 2^64, using built-in modular `pow`) settles
primes; large composites first get Pollard p-1 stage 1+2 (C-speed
`pow` up to B1=500, then prime gaps up to 6000), which cheaply
cracks factors whose p-1 is smooth; everything left goes to
Pollard-Brent with batched gcd (batch 128), an inner loop unrolled
by eight with one modular reduction of the batch product per group,
and deterministic pseudo-random polynomials so output never depends
on system randomness. Duplicate inputs in a batch are answered from
a cache.

## Try it

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

Licensed MIT; see `LICENSE`.
