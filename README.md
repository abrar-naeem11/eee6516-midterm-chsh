# EEE 6516 Midterm: CHSH test on the singlet with personal analyser angles

Midterm simulation assignment for **EEE 6516 Quantum Computing** (BUET, 2026).
**Student:** Ashik Abrar Naeem (0426062513). **Family C:** CHSH with personal analyser angles.

Alice and Bob share the singlet |Ψ⁻⟩ = (|01⟩ − |10⟩)/√2 (qubit 0 Alice, qubit 1 Bob) and measure
A(t) = cos t Z + sin t X. Alice uses a₀ = 0 and a₁ = π/2. Bob uses b₀ = +b and b₁ = −b with the issued b = π/3.
The script checks the hand prediction S(b) = −2(cos b + sin b) exactly with `Statevector`, estimates it by
sampling with standard errors, and follows S under depolarising gate noise.

| Parameter | Value |
|---|---|
| Pair | \|Ψ⁻⟩ |
| Bob's angle b | π/3 |
| Shots per run N | 2000 |
| Seed of the first run | 12995 (+1 per further run, 60 runs: 12995–13054) |
| Error rate p | 0.04 (noise study at 0, p/2, p, 2p) |

## Repository layout

```
code/
  0426062513_Assignment.py   main script: every number and figure of the report
  eee6516_helpers.py         course helper module (unmodified)
  output/                    results.txt, numbers.tex, figures (PDF and PNG), circuit drawings
report/
  0426062513-midterm-report.tex   report source (course template, [final] option)
  0426062513-midterm-report.pdf   compiled report
  eee6516report.sty, references.bib, appendix/ (handwritten Task 1 derivation)
requirements.txt             pinned course environment
```

## Reproduce

With Python 3.12:

```bash
pip install -r requirements.txt
cd code
python 0426062513_Assignment.py
```

The run takes about 20 s. It prints the Python, Qiskit, Qiskit Aer and NumPy versions and the seed of every
run, and rewrites everything in `code/output/`. `output/results.txt` is the full log and `output/numbers.tex`
holds the same numbers as LaTeX macros.

**Bit order.** Every bit string is reported in textbook order (qubit 0 = Alice leftmost). Counts are converted
with `to_textbook` (inside `run_counts`), and state vectors with `.reverse_qargs()`.

## Build the report

The report reads all of its numbers from `../code/output/numbers.tex` and its figures from `../code/output/`,
so re-running the script updates the report. Compile in `report/` with pdfLaTeX and Biber:

```bash
pdflatex 0426062513-midterm-report
biber    0426062513-midterm-report
pdflatex 0426062513-midterm-report
pdflatex 0426062513-midterm-report
```

In TeXstudio, the magic comments at the top of the `.tex` file select pdfLaTeX and Biber automatically.

## Main results (b = π/3, N = 2000 per setting)

| Quantity | Prediction | Sampled ± standard error | z |
|---|---|---|---|
| E(a₀, b₀) | −0.5000 | −0.5120 ± 0.0194 | −0.62 |
| E(a₀, b₁) | −0.5000 | −0.5240 ± 0.0194 | −1.24 |
| E(a₁, b₀) | −0.8660 | −0.8590 ± 0.0112 | +0.63 |
| E(a₁, b₁) | +0.8660 | +0.8470 ± 0.0112 | −1.70 |
| **S** | **−2.7321** | **−2.7420 ± 0.0316** | **−0.31** |

In the sampled run, |S| exceeds the classical bound 2 by 23.5 standard errors. Under depolarising noise the
exact noisy S follows S(r) = −2(1−r)⁴[cos b + (1−r) sin b]. The violation is lost at r* = 0.0652 for b = π/3,
compared with 0.0743 for b = π/4.

## Credits

`eee6516_helpers.py`, the report template (`eee6516report.sty`) and the script skeleton are course material,
© 2026 Sajid Muhaimin Choudhury, included unmodified as the assignment requires. Generative-AI use is declared
in the report.
