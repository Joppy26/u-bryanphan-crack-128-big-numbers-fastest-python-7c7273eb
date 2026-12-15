# Crack 128 Big Numbers: Fastest Python Factorer

[![u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Joppy26/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Joppy26/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty [Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb): factor up to 128 integers below 2^62 into primes, in pure Python, least CPU time wins.

## Algorithm

`main.py` is a single standard-library-only file, deterministic across runs:

- **Small factors by gcd, not trial division.** One `gcd` against the primorial of the primes below 1000 decides whether any small factor exists. When one does, four sub-primorial gcds say which quarters of the prime list to trial-divide; the rest are skipped.
- **Prime powers directly.** Perfect-square and perfect-cube checks (`isqrt`, `cbrt` verified exactly) keep prime squares and cubes out of Pollard's rho entirely.
- **Deterministic Miller-Rabin.** Bases 2, 7, 61 below 2^32, and the seven bases known to decide every integer below 2^64 above that, so strong pseudoprimes and Carmichael numbers are judged correctly.
- **Pollard's rho with Brent's cycle search.** Differences are batched 256 at a time into one gcd, and the batch product is reduced modulo n only every four steps (unrolled inner loop). The start and polynomial sequence are fixed, so two runs write identical bytes.
- **One Pollard p-1 stage.** Once rho's cheap budget is spent without a split, the smallest factor is probably large, so a p-1 stage with bounds 1000 then 2000 runs as single built-in `pow` calls in C before rho resumes. It splits a good share of hard semiprimes outright.
- **Cache.** Repeated inputs are factored once.

## Run

The grader mounts one case at `/input/<id>.in` and reads `/output/<id>.out`
(`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` override those directories):

```sh
python3 -P -s main.py
```

For a local check, pipe the sample on standard input instead:

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 -P -s main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```
