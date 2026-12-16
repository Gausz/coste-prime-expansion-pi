# Costé prime expansions: new records for π and 11 other constants

**Author:** Juan Oliver · December 2026 *(Code written with assistance from Claude, Anthropic.)*

The Costé prime expansion of x in (0, 1] is the Engel-type expansion whose terms must be primes: a(n) = smallest prime > 1/x(n), x(n+1) = a(n)·x(n) − 1. The OEIS has this expansion, its records and their positions for π − 3 and 11 other constants, most with the keyword "more" and unchanged for years. This repository extends all of them with **certified** terms.

## Summary

| Constant | Expansion (OEIS) | Records / positions (OEIS) | Certified terms | Records in OEIS | Records found | Data |
|---|---|---|---:|---:|---:|---|
| π − 3 | [A079366](https://oeis.org/A079366) | [A079367](https://oeis.org/A079367) / [A079368](https://oeis.org/A079368) | 781,270,828 | 13 | **23** | this page, below |
| e − 2 | [A079369](https://oeis.org/A079369) | [A079370](https://oeis.org/A079370) / [A079371](https://oeis.org/A079371) | 83,714,178 | 14 | **21** | [`constants/e2/`](constants/e2/) |
| √2 − 1 | [A079372](https://oeis.org/A079372) | [A079373](https://oeis.org/A079373) / [A079374](https://oeis.org/A079374) | 83,700,220 | 18 | **29** | [`constants/sqrt2/`](constants/sqrt2/) |
| π² − 9 | [A079375](https://oeis.org/A079375) | [A079376](https://oeis.org/A079376) / [A079377](https://oeis.org/A079377) | 83,703,977 | 10 | **19** | [`constants/pi2/`](constants/pi2/) |
| (√5 − 1)/2 | [A079378](https://oeis.org/A079378) | [A079379](https://oeis.org/A079379) / [A079380](https://oeis.org/A079380) | 83,697,576 | 10 | **23** | [`constants/phi/`](constants/phi/) |
| Euler γ | [A079381](https://oeis.org/A079381) | [A079382](https://oeis.org/A079382) / [A079383](https://oeis.org/A079383) | 27,904,001 | 10 | **21** | [`constants/gamma/`](constants/gamma/) |
| ∛2 − 1 | [A079384](https://oeis.org/A079384) | [A079385](https://oeis.org/A079385) / [A079386](https://oeis.org/A079386) | 83,709,189 | 10 | **22** | [`constants/cbrt2/`](constants/cbrt2/) |
| √3 − 1 | [A079387](https://oeis.org/A079387) | [A079388](https://oeis.org/A079388) / [A079389](https://oeis.org/A079389) | 83,707,865 | 16 | **25** | [`constants/sqrt3/`](constants/sqrt3/) |
| Catalan G | [A080348](https://oeis.org/A080348) | not in OEIS yet | 27,901,370 | — | **20** | [`constants/catalan/`](constants/catalan/) |
| π − e | [A080349](https://oeis.org/A080349) | not in OEIS yet | 83,675,914 | — | **21** | [`constants/pie/`](constants/pie/) |
| 1/π | [A080350](https://oeis.org/A080350) | not in OEIS yet | 83,702,272 | — | **17** | [`constants/invpi/`](constants/invpi/) |
| 1/e | [A080351](https://oeis.org/A080351) | not in OEIS yet | 83,713,202 | — | **16** | [`constants/inve/`](constants/inve/) |

Positions are 1-indexed, as in the existing OEIS position sequences.

For each constant, `constants/<name>/` contains:

- `records.txt`: position and value of every record.
- `b<A-number>.txt`: the first 10,000 terms in OEIS b-file format.
- `certificate_laptop.log` and `certificate_cloud.log`: outputs of two independent certified runs.

**Verification for the 11 constants.**

- **Two independent runs.** Each constant was computed with `src/costeK.c` (the recursive certified algorithm of `turbo.c`, below) on the author's laptop: 300,000,000 bits for most constants, and 100,000,000 bits for Catalan and γ. It was computed again on a cloud machine at a different precision: 280,000,000 bits, and 90,000,000 bits for Catalan and γ. The records agree in the common range.
- **Rigorous bounds.** Lower and upper bounds for each constant come from MPFR with directed rounding at every step. Every emitted term is certified by exact interval arithmetic.
- **Agreement with OEIS.** All initial terms in the OEIS DATA fields agree. So do all 2,000 terms of the existing b-files, and every record value and position already in the OEIS.
- **Prior work checked (16 Dec 2026).** OEIS revision histories show no pending edits. A GitHub code, issue and PR search and an arXiv search found no prior extension.

---

## π − 3 (A079366 / A079367 / A079368)

**Author:** Juan Oliver · December 2026
*(Code written with assistance from Claude, Anthropic.)*

### What this is

For x in (0, 1], let P(x) be the smallest prime **greater than** 1/x and set Φ(x) = P(x)·x − 1.
The **Costé prime expansion** of x₀ is the sequence a(0), a(1), … with a(n) = P(xₙ), x₍ₙ₊₁₎ = Φ(xₙ)
(an Engel-type expansion whose terms must be primes; A. Costé, *Exper. Math.* 11 (2002), 383–405).

- [A079366](https://oeis.org/A079366): Costé prime expansion of π − 3 (b-file currently n = 0..2000).
- [A079367](https://oeis.org/A079367): records in A079366 (8 terms known, up to 58889).
- [A079368](https://oeis.org/A079368): where those records occur (13 terms known, up to 64383, by Lambert Klasen, 2006).

This repository extends the expansion to **781,270,828 certified terms** and gives all records in that range.

### Records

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
| 20 | **3245881** | **549826301** | new |
| 21 | **14584950** | **7807846957** | new |
| 22 | **102799802** | **12895529431** | new |
| 23 | **756605024** | **23267954687** | new |

No further record occurs up to position **781,270,828** (all positions up to there are certified).

### How the terms were verified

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

4. **Fast certified algorithm** (`src/rapido.c`). It uses the same rigorous interval [lo, hi], but works in blocks.
   - The top ~M bits of the interval determine a block of terms by exact interval arithmetic.
   - The composed map x ↦ A·x − C (A = product of the block's primes) is then applied to the full-precision endpoints with GMP's fast multiplication.
   - Every emitted term is valid for the whole interval, so it is certified, exactly as in (3).
   - At 10,000,000 bits it reproduces the 2,437,295 terms above in 19 s.
   - At 100,000,000 bits (M = 65536) it certifies **27,912,681 terms** in 11.5 minutes (`data/certificate_rapido_100M.log`).
   - An independent run at 60,000,000 bits with M = 30000 gives an identical prefix of 16,742,381 terms and the same records (`data/certificate_rapido_60M_M30000.log`).

5. **Recursive certified algorithm** (`src/turbo.c`, quasi-linear, O(M(B) log B)). It applies the block idea of (4) recursively: a level with S bits solves the interval truncated to its top S/2 bits, then applies the composed map to the full interval. Each emitted term is certified as in (3).
   - At 10,000,000 and 100,000,000 bits its output is **identical** to `rapido.c`.
   - At **1,000,000,000 bits** it certifies **279,055,748 terms** in 20 minutes (`data/certificate_turbo_1G.log`).
   - An independent run at 500,000,000 bits gives the same records up to its own end, 139,541,092 terms (`data/certificate_turbo_500M.log`).
   - At **1,200,000,000 bits** it certifies **334,859,959 terms** in 27 minutes (`data/certificate_turbo_1200M.log`), with the same 22 records.
   - On a different machine (the author's laptop, WSL Ubuntu), a run at 1,050,000,000 bits certifies 293,012,177 terms with the same 22 records (`data/certificate_turbo_1050M_laptop.log`).
   - At **2,800,000,000 bits** it certifies **781,270,828 terms** in 76 minutes (`data/certificate_turbo_2800M.log`) and finds record 23.
   - An independent run at 2,750,000,000 bits certifies 767,319,422 terms and confirms record 23 (`data/certificate_turbo_2750M.log`).
   - Caveat found on the way: above about 2^30 bits, `mpfr_get_z` silently returned a truncated integer for π. `turbo.c` now extracts the bounds in chunks of 2^28 bits using exact operations only, and refuses to run if the bounds do not have the expected size.

### Reproduce

```bash
sudo apt install -y libmpfr-dev libgmp-dev
cd src
bash lanzar.sh 10000000        # two runs: 10,000,000 and 10,500,000 bits (~1h45 each on a laptop)
bash comprobar.sh              # cross-check: prefix agreement + record list
gcc -O2 certificar.c -o certificar -lmpfr -lgmp
./certificar 10000000 a_terminos.txt   # rigorous certificate (~1 h on a laptop)
gcc -O2 rapido.c -o rapido -lmpfr -lgmp
./rapido 100000000 r100        # fast certified computation: 27,912,681 terms (~12 min)
gcc -O2 turbo.c -o turbo -lmpfr -lgmp
./turbo 1000000000 t1G -n      # recursive certified computation: 279,055,748 terms (~20 min, ~2.2 GB RAM)
```

### Files

- `data/records.txt`: position and value of each record (up to position 781,270,828).
- `data/certificate_*.log`: outputs of the certified runs.
- `data/b079366.txt`: A079366 for n = 0..9999, in OEIS b-file format.
- `data/A079366_terms_0_to_2437294.txt.gz`: all 2,437,295 terms (`n a(n)`).
- `src/`: the code described above.

### Prior work checked (14 Dec 2026)

- OEIS revision histories of A079366–A079368: last changes are from 2020–2021, with no pending edits.
- GitHub code, issue and PR search: only the jOEIS implementations and mirrors of OEIS data.
- arXiv and web search: no published record beyond position 64383.
