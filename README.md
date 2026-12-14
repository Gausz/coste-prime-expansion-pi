# Costé prime expansion of π − 3: new records (OEIS A079366 / A079367 / A079368)

**Author:** Juan Oliver · December 2026
*(Code written with assistance from Claude, Anthropic.)*

## What this is

For x in (0, 1], let P(x) be the smallest prime **greater than** 1/x and set Φ(x) = P(x)·x − 1.
The **Costé prime expansion** of x₀ is the sequence a(0), a(1), … with a(n) = P(xₙ), x₍ₙ₊₁₎ = Φ(xₙ)
(an Engel-type expansion whose terms must be primes; A. Costé, *Exper. Math.* 11 (2002), 383–405).

- [A079366](https://oeis.org/A079366): Costé prime expansion of π − 3 (b-file currently n = 0..2000).
- [A079367](https://oeis.org/A079367): records in A079366 (8 terms known, up to 58889).
- [A079368](https://oeis.org/A079368): where those records occur (13 terms known, up to 64383, by Lambert Klasen, 2006).

This repository extends the expansion to **2,437,295 terms** and gives all records in that range.

## Records

Positions are 1-indexed, as in A079368 (A079366 itself has offset 0, so position k is a(k−1)).

| # | Position (A079368) | Record value (A079367) | Status |
|---|---:|---:|---|
| 1 | 1 | 11 | in OEIS |
| 2 | 9 | 17 | in OEIS |
| 3 | 19 | 23 | in OEIS |
| 4 | 22 | 97 | in OEIS |
| 5 | 25 | 107 | in OEIS |
| 6 | 26 | 127 | in OEIS |
| 7 | 29 | 409 | in OEIS |
| 8 | 66 | 58889 | in OEIS |
| 9 | 6487 | **271357** | position in OEIS (Klasen 2006), value new to A079367 |
| 10 | 6677 | **294179** | position in OEIS, value new to A079367 |
| 11 | 6678 | **334379** | position in OEIS, value new to A079367 |
| 12 | 55987 | **398569** | position in OEIS, value new to A079367 |
| 13 | 64383 | **817123** | position in OEIS, value new to A079367 |
| 14 | **127070** | **900539** | new |
| 15 | **134396** | **1508449** | new |
| 16 | **291991** | **9729017** | new |
| 17 | **559868** | **32409547** | new |
| 18 | **559869** | **37257169** | new |
| 19 | **1230816** | **101806811** | new |

No further record occurs up to position 2,437,295.

## How the terms were verified

1. **Two independent implementations agree.**
   - Python with gmpy2 fixed-point integers and π from mpmath (3,000,000 bits): first 731,796 terms.
   - C with MPFR floating point and π from `mpfr_const_pi` (`src/coste_rec.c`).
   Their outputs are identical on the common range.
2. **Two precisions agree.** `src/coste_rec.c` was run at 10,000,000 and 10,500,000 bits. Each run stops when the bits consumed by the expansion (∑ log₂ aₖ) come within 128 bits of its working precision. The 2,437,295 terms of the first run are an exact prefix of the 2,559,186 terms of the second run (`src/comprobar.sh`).
3. **Rigorous certificate (interval arithmetic).** `src/certificar.c` does not use an approximate π.
   - It starts from an interval [lo, hi]·2⁻ᴮ guaranteed to contain π − 3, obtained from MPFR's correctly rounded π with downward and upward rounding.
   - Since x ↦ P·x − 1 is increasing, it propagates both endpoints exactly with integers.
   - A term is accepted only if the smallest prime > 1/x is the **same for the whole interval**; the program stops at the first term the interval cannot determine.
   - Primality of every term, and the absence of any prime skipped between ⌊1/x⌋ and the term, are checked by deterministic trial division.

   Result (run at 10,000,000 bits, 14 Dec 2026): **all 2,437,295 terms are certified**, including every record in the table, the last one being 101806811 at position 1,230,816. The full output is in `data/certificate_10M.log`.

## Reproduce

```bash
sudo apt install -y libmpfr-dev libgmp-dev
cd src
bash lanzar.sh 10000000        # two runs: 10,000,000 and 10,500,000 bits (~1h45 each on a laptop)
bash comprobar.sh              # cross-check: prefix agreement + record list
gcc -O2 certificar.c -o certificar -lmpfr -lgmp
./certificar 10000000 a_terminos.txt   # rigorous certificate (~1 h on a laptop)
```

## Files

- `data/records.txt`: position and value of each record.
- `data/b079366.txt`: A079366 for n = 0..9999, in OEIS b-file format.
- `data/A079366_terms_0_to_2437294.txt.gz`: all 2,437,295 terms (`n a(n)`).
- `src/`: the code described above.

## Prior work checked (14 Dec 2026)

- OEIS revision histories of A079366–A079368: last changes are from 2020–2021, with no pending edits.
- GitHub code, issue and PR search: only the jOEIS implementations and mirrors of OEIS data.
- arXiv and web search: no published record beyond position 64383.
