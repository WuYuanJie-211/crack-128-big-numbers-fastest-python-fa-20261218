# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun competition](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/WuYuanJie-211/crack-128-big-numbers-fastest-python-fa-20261218/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/WuYuanJie-211/crack-128-big-numbers-fastest-python-fa-20261218/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors up to 128 integers (each 2 to 2^62 - 1) into primes, one line per
number, factors in non-decreasing order separated by single spaces.

## How it runs

`main.py` (Python 3.13, standard library only) reads the case from
`/input/<id>.in` and writes the answer to `/output/<id>.out`. For local
checks it also accepts a file path argument, or piped standard input with
the answer printed to standard output:

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

## Method

- Factors of 2 are stripped by bit tricks; odd trial division by the
  primes up to 1000 is batched into primorial chunks, so one gcd clears
  a whole chunk when none of its primes divide the number.
- Perfect squares and cubes are split exactly with integer roots
  (`math.isqrt` and a Newton cube root verified by `r*r*r == n`).
- Primality uses deterministic Miller-Rabin: bases 2, 7, 61 below 2^32
  and the seven-base set 2, 325, 9375, 28178, 450775, 9780504,
  1795265022 below 2^64.
- Remaining composites get a bounded Fermat search (instant when the
  two factors sit close to the square root), then Pollard's rho with
  Brent's cycle search and a gcd every 128 steps. Rho parameters come
  from a fixed-seed LCG derived from the number itself, so runs are
  deterministic; an attempt that runs too long restarts with the next
  parameter set to cut the tail of unlucky cycles.
- Results are cached per distinct input value and sorted before output.

## Measured timings

Local wall times (Python 3.12, shared VM, `python3 -P -s main.py`,
best of several runs, interpreter startup included):

| case | numbers | time |
| --- | ---: | ---: |
| ex1-brief | 3 | 0.03 s |
| ex2-edges | 15 | 0.06 s |
| p1-practice | 89 | 0.17 s |
| p2-full | 128 | 0.10 s |
| synthetic worst mix (5 semiprimes with factors near 2^31, 11 with factors above 2^24, big primes, prime squares/cubes, smooth and random numbers) | 128 | 0.38 s |

All four kit examples match the reference byte for byte in both harness
mode (`/input` → `/output`) and stdin mode; two runs of the same case
produce identical bytes. A 400-number random fuzz (product of output
factors equals the input, every factor prime, order non-decreasing)
passes, as does a read-only run as uid 65534.
