# EEE 6516 Midterm: CHSH with personal analyser angles

Midterm simulation assignment for EEE 6516 Quantum Computing (BUET), Family C (CHSH).

| Student | ID | Pair | Bob's angle | Shots N | Seed | Error rate p |
|---|---|---|---|---|---|---|
| Ashik Abrar Naeem | 0426062513 | singlet Psi- | b = pi/3 (b0 = +b, b1 = -b) | 2000 | 12995 | 0.04 |

Alice measures A(0) and A(pi/2), Bob measures A(+b) and A(-b), with A(t) = cos t Z + sin t X,
and S = E(a0,b0) + E(a0,b1) + E(a1,b0) - E(a1,b1).

## Reproduce everything

Requires Python 3.12. From the repository root:

```bash
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
cd code
python 0426062513_Assignment.py
```

The single command `python 0426062513_Assignment.py` takes about 20 s. It prints the Python and package
versions and the seed of every run, and regenerates everything in `code/output/`:

| File | Content |
|---|---|
| `results.txt` | full log of every number in the report |
| `numbers.tex` | the same numbers as LaTeX macros, read by the report |
| `circuit_00 … circuit_11` (.pdf/.png/.txt) | the four measurement circuits |
| `S_vs_b` | Task 3: S against Bob's angle, b = k pi/8 |
| `error_vs_N` | Task 3: error of S against N = 100, 1000, 10 000 (log axes) |
| `S_vs_noise` | Task 4: S against the depolarising error rate |

**Seeds.** The issued seed 12995 is used for the first run and increased by 1 for every further circuit
execution, in the order of the assignment sheet: 12995–12998 (four settings at b = pi/3),
12999–13026 (scan), 13027–13038 (error against N), 13039–13054 (noise study), 60 runs in total.

**Bit order.** Every bit string is in textbook order (qubit 0, Alice, leftmost). Sampled counts are
converted with `to_textbook` (inside `run_counts`) and state vectors with `.reverse_qargs()`.

## Report

The compiled report is `report/0426062513-midterm-report.pdf` (handwritten Task 1 derivation in its
appendix). Every number in it is printed by the script into `code/output/results.txt` and
`code/output/numbers.tex`.

## Layout

```
code/
  0426062513_Assignment.py   main script (one command runs everything)
  eee6516_helpers.py         course helper module, unmodified
  output/                    generated numbers and figures
report/
  0426062513-midterm-report.pdf
requirements.txt
```

## Credits

`eee6516_helpers.py` and the script skeleton are course material by Sajid Muhaimin Choudhury
(© 2026, all rights reserved); the helper is included unchanged only so that the code can be re-run. Use of generative AI is declared in the report's generative-AI statement.
