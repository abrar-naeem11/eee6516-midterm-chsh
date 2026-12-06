# EEE 6516 Quantum Computing -- midterm simulation assignment
# Student 0426062513, Family C: CHSH with personal analyser angles.
# Built on the course skeleton (c) 2026 Sajid Muhaimin Choudhury.

"""CHSH test on the singlet |Psi-> with Bob's analysers at b0 = +b, b1 = -b.

Run from this folder with one command:

    python 0426062513_Assignment.py

Keep eee6516_helpers.py (unchanged course helper) in the same folder.
The script prints the package versions and every seed, and writes into
./output/:
    results.txt        full log of every number (the report quotes it)
    numbers.tex        the same numbers as LaTeX macros (read by the report)
    circuit_ij.*       drawings of the four measurement circuits
    S_vs_b.*           Task 3 scan of S against Bob's angle
    error_vs_N.*       Task 3 error of S against the number of shots
    S_vs_noise.*       Task 4 S against the depolarising error rate

Bit order: every bit string is reported in textbook order (qubit 0, i.e.
Alice, leftmost). Sampled counts are converted by hp.run_counts (which
calls hp.to_textbook); state vectors are converted with .reverse_qargs();
hp.exact_probabilities already returns textbook order.
"""

import contextlib
import io
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")                   # write figures to files
import matplotlib.pyplot as plt         # noqa: E402
from qiskit import QuantumCircuit       # noqa: E402
from qiskit.quantum_info import Statevector, SparsePauliOp  # noqa: E402

import eee6516_helpers as hp            # noqa: E402

# ---- 1. Personal parameters (exactly as issued) ----------------------
STUDENT_ID = "0426062513"
FAMILY = "C"                            # CHSH
PARAMS = {"pair": "Psi-", "b": np.pi / 3}
SHOTS = 2000                            # issued N
SEED = 12995                            # issued seed (first run)
P_ERR = 0.04                            # issued error rate p

B = PARAMS["b"]
A_ANG = (0.0, np.pi / 2)                # Alice: a0 = 0, a1 = pi/2
SIGN = ((1, 1), (1, -1))                # S = E00 + E01 + E10 - E11
SETTINGS = [(0, 0), (0, 1), (1, 0), (1, 1)]   # order of the runs
NOISE_RATES = [0.0, P_ERR / 2, P_ERR, 2 * P_ERR]
EXACT_RATES = np.round(np.arange(0.0, 0.1601, 0.02), 2)
SCAN_K = list(range(7))                 # b = k pi/8, k = 0..6
N_LIST = [100, 1000, 10000]

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output")
os.makedirs(OUT, exist_ok=True)
_log = []                               # every printed line -> results.txt
_tex = {}                               # LaTeX macros -> numbers.tex

# LaTeX macro names cannot contain digits: 0123456789 -> zothfvsnei
_DIGITS = str.maketrans("0123456789", "zothfvsnei")


# ---- 2. Circuit -------------------------------------------------------
def prepare_singlet(qc):
    """|00> -> X(x)X -> |11> -> H on 0 -> (|01>-|11>)/sqrt2
    -> CNOT(0->1) -> (|01>-|10>)/sqrt2 = |Psi->  (textbook order)."""
    qc.x(0)
    qc.x(1)
    qc.h(0)
    qc.cx(0, 1)


def build_circuit(ta, tb, measure=True):
    """Singlet, then Alice measures A(ta) on qubit 0 and Bob A(tb) on
    qubit 1, with A(t) = cos t Z + sin t X measured as Ry(-t) then Z."""
    qc = QuantumCircuit(2, 2) if measure else QuantumCircuit(2)
    prepare_singlet(qc)
    qc.barrier()
    qc.ry(-ta, 0)
    qc.ry(-tb, 1)
    if measure:
        qc.measure([0, 1], [0, 1])
    return qc


# ---- 3. Hand formulas (Task 1, derived by hand) -----------------------
def E_pred(ta, tb):
    """E(a, b) = <Psi-| A(a) (x) A(b) |Psi-> = -cos(a - b)."""
    return -np.cos(ta - tb)


def S_pred(b):
    """S(b) = -2 (cos b + sin b) for a0 = 0, a1 = pi/2, b0 = b, b1 = -b."""
    return -2.0 * (np.cos(b) + np.sin(b))


def bob_angles(b):
    return (b, -b)


# ---- 4. Output helpers ------------------------------------------------
def say(*args):
    line = " ".join(str(a) for a in args)
    print(line)
    _log.append(line)


def macro(name, value, fmt="{:.4f}"):
    name = name.translate(_DIGITS)
    _tex[name] = value if isinstance(value, str) else fmt.format(value)


def environment():
    """Print versions and the seed (helper), and keep them for the log."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        hp.print_environment(seed=SEED)
    for line in buf.getvalue().strip().splitlines():
        say(line)
        key, val = line.rsplit(None, 1)
        macro("ver" + key.replace(" ", ""), val)


# ---- Task 1 -------------------------------------------------------------
def predictions():
    say("\n=== Task 1: analytic predictions (singlet, b = pi/3) ===")
    bb = bob_angles(B)
    E = {}
    for i, j in SETTINGS:
        E[(i, j)] = E_pred(A_ANG[i], bb[j])
        say(f"E(a{i}, b{j}) = {E[(i, j)]:+.4f}")
        macro(f"Epred{i}{j}", E[(i, j)], "{:+.4f}")
    S = S_pred(B)
    say(f"S(pi/3) = -2(cos b + sin b) = {S:+.4f};  |S| = {abs(S):.4f} > 2")
    say("|S| > 2 for b in (0, pi/2) U (pi, 3pi/2); "
        "max |S| = 2 sqrt2 = 2.8284 at b = pi/4 (S=-2sqrt2), 5pi/4 (S=+2sqrt2)")
    macro("Spred", S, "{:+.4f}")
    macro("absSpred", abs(S))
    return E, S


# ---- Task 2 -------------------------------------------------------------
def exact_E_statevector(ta, tb):
    """E from the exact outcome probabilities, textbook order:
    E = P(00) + P(11) - P(01) - P(10)."""
    sv = Statevector(build_circuit(ta, tb, measure=False)).reverse_qargs()
    pr = sv.probabilities_dict()
    E = sum(v * (1 if k[0] == k[1] else -1) for k, v in pr.items())
    return float(E), pr


def exact_check(E_hand):
    say("\n=== Task 2: exact check (Statevector, textbook order) ===")
    prep = QuantumCircuit(2)
    prepare_singlet(prep)
    sv = Statevector(prep).reverse_qargs()
    psi_minus = np.array([0, 1, -1, 0]) / np.sqrt(2)
    amps = ", ".join(f"{k}: {a.real:+.4f}" for k, a in
                     zip(["00", "01", "10", "11"], sv.data))
    ov = abs(np.vdot(psi_minus, sv.data)) ** 2
    say(f"prepared state (textbook order) {amps};  |<Psi-|psi>|^2 = {ov:.6f}")
    macro("overlapPsi", ov, "{:.6f}")

    bb = bob_angles(B)
    E_ex = {}
    for i, j in SETTINGS:
        ta, tb = A_ANG[i], bb[j]
        E_sv, pr = exact_E_statevector(ta, tb)
        # independent check: <A(a) (x) A(b)> as an operator (Qiskit labels
        # are right-to-left, so "IZ" acts on qubit 0 = Alice)
        Aa = SparsePauliOp(["IZ", "IX"], [np.cos(ta), np.sin(ta)])
        Ab = SparsePauliOp(["ZI", "XI"], [np.cos(tb), np.sin(tb)])
        E_op = Statevector(prep).expectation_value(Aa.compose(Ab)).real
        E_ex[(i, j)] = E_sv
        ps = ", ".join(f"{k}:{pr.get(k, 0):.4f}" for k in
                       ["00", "01", "10", "11"])
        say(f"E(a{i}, b{j}): from probabilities {E_sv:+.4f} [{ps}], "
            f"operator {E_op:+.4f}, hand {E_hand[(i, j)]:+.4f}")
        macro(f"Eex{i}{j}", E_sv, "{:+.4f}")
        for k in ["00", "01", "10", "11"]:
            macro(f"Pex{i}{j}x{k}", pr.get(k, 0.0))
    S_ex = sum(SIGN[i][j] * E_ex[(i, j)] for i, j in SETTINGS)
    diff = abs(S_ex - S_pred(B))
    say(f"S exact = {S_ex:+.4f}   formula {S_pred(B):+.4f}   "
        f"|difference| {'< 1e-12' if diff < 1e-12 else f'{diff:.1e}'}")
    macro("Sex", S_ex, "{:+.4f}")

    for i, j in SETTINGS:
        qc = build_circuit(A_ANG[i], bb[j])
        filename = f"circuit_{i}{j}"
        try:
            fig = qc.draw("mpl", style="bw", fold=-1)
            fig.savefig(os.path.join(OUT, filename + ".pdf"),
                        bbox_inches="tight")
            fig.savefig(os.path.join(OUT, filename + ".png"), dpi=200,
                        bbox_inches="tight")
            plt.close(fig)
        except Exception as err:     # drawing needs pylatexenc
            say(f"Circuit drawing unavailable: {err}")
        with open(os.path.join(OUT, filename + ".txt"), "w",
                  encoding="utf-8") as f:
            f.write(str(qc.draw("text")))
        say(f"\nCircuit ({i}, {j}):")
        say(str(qc.draw("text")))
    return E_ex, S_ex


# ---- Seeds: issued seed for the first run, +1 for every further run ----
class SeedCounter:
    def __init__(self, first):
        self.next = first

    def take(self):
        s = self.next
        self.next += 1
        return s


seeds = SeedCounter(SEED)


def exact_noisy_E(ta, tb, p):
    pr = hp.exact_probabilities(build_circuit(ta, tb, measure=False), p)
    return sum(v * (1 if k[0] == k[1] else -1) for k, v in pr.items())


def exact_noisy_S(b, p):
    bb = bob_angles(b)
    return sum(SIGN[i][j] * exact_noisy_E(A_ANG[i], bb[j], p)
               for i, j in SETTINGS)


def sample_S(b, shots, p=0.0, label=""):
    """Run the four settings (one seed each) and estimate E and S.
    The standard error uses the predicted E (exact noisy E when p > 0):
    se(E) = sqrt((1 - E^2)/N), se(S) = sqrt(sum of se(E)^2)."""
    bb = bob_angles(b)
    E, se, used, counts = {}, {}, [], {}
    for i, j in SETTINGS:
        s = seeds.take()
        used.append(s)
        qc = build_circuit(A_ANG[i], bb[j])
        c = hp.run_counts(qc, shots, seed=s, p=p)    # textbook order
        counts[(i, j)] = c
        E[(i, j)], n = hp.expectation_from_counts(c, [0, 1])
        e_ref = exact_noisy_E(A_ANG[i], bb[j], p) if p > 0 else \
            E_pred(A_ANG[i], bb[j])
        se[(i, j)] = hp.se_expectation(e_ref, n)
        say(f"  {label} E(a{i},b{j}) seed {s}: "
            f"N = {n}, counts {c} -> "
            f"E = {E[(i, j)]:+.4f} +/- {se[(i, j)]:.4f}")
    S = sum(SIGN[i][j] * E[(i, j)] for i, j in SETTINGS)
    seS = hp.se_sum(*se.values())
    return E, se, S, seS, used, counts


# ---- Task 3 -------------------------------------------------------------
def sampled_run(E_hand, S_hand):
    say(f"\n=== Task 3(i): sampled run, N = {SHOTS} per setting, p = 0 ===")
    E, se, S, seS, used, counts = sample_S(B, SHOTS, label="run")
    for i, j in SETTINGS:
        z = hp.z_score(E[(i, j)], E_hand[(i, j)], se[(i, j)])
        say(f"E(a{i},b{j}) = {E[(i, j)]:+.4f} +/- {se[(i, j)]:.4f}  "
            f"(pred {E_hand[(i, j)]:+.4f}, z = {z:+.2f})")
        macro(f"Esam{i}{j}", E[(i, j)], "{:+.4f}")
        macro(f"seEsam{i}{j}", se[(i, j)])
        macro(f"zEsam{i}{j}", z, "{:+.2f}")
        macro(f"seedsam{i}{j}", str(used[SETTINGS.index((i, j))]))
        for k in ["00", "01", "10", "11"]:
            macro(f"cnt{i}{j}x{k}", str(counts[(i, j)].get(k, 0)))
    zmax = max(abs(hp.z_score(E[k], E_hand[k], se[k])) for k in SETTINGS)
    say(f"largest |z| of the four correlators: {zmax:.2f}")
    macro("zmaxSam", zmax, "{:.2f}")
    zS = hp.z_score(S, S_hand, seS)
    nsig = (abs(S) - 2) / seS
    say(f"S = {S:+.4f} +/- {seS:.4f}  (pred {S_hand:+.4f}, z = {zS:+.2f})")
    say(f"|S| exceeds the classical bound 2 by {nsig:.1f} standard errors")
    macro("Ssam", S, "{:+.4f}")
    macro("seSsam", seS)
    macro("zSsam", zS, "{:+.2f}")
    macro("nsigSsam", nsig, "{:.1f}")
    return S, seS


def b_scan():
    say(f"\n=== Task 3(ii): scan b = k pi/8, k = 0..6, N = {SHOTS} ===")
    rows = []
    for k in SCAN_K:
        b = k * np.pi / 8
        E, se, S, seS, used, _ = sample_S(b, SHOTS)
        Sp = S_pred(b)
        z = hp.z_score(S, Sp, seS)
        rows.append((k, b, S, seS, Sp, z, used))
        say(f"k={k}: b = {b:.4f}  S = {S:+.4f} +/- {seS:.4f}  "
            f"pred {Sp:+.4f}  z = {z:+.2f}  seeds {used[0]}-{used[-1]}")
        t = "abcdefg"[k]
        macro(f"scanS{t}", S, "{:+.3f}")
        macro(f"scanse{t}", seS, "{:.3f}")
        macro(f"scanP{t}", Sp, "{:+.3f}")
        macro(f"scanz{t}", z, "{:+.2f}")
    zmax = max(abs(r[5]) for r in rows)
    say(f"largest |z| in the scan: {zmax:.2f}")
    macro("zmaxScan", zmax, "{:.2f}")
    macro("scanSeedFirst", str(rows[0][6][0]))
    macro("scanSeedLast", str(rows[-1][6][-1]))

    bs = np.linspace(0, 6 * np.pi / 8, 300)
    fig, ax = plt.subplots(figsize=(3.4, 2.5))
    ax.axhspan(-2, 2, color="0.92", label="local bound $|S|\\leq 2$")
    ax.plot(bs / np.pi, S_pred(bs), "k-", lw=1.2,
            label="$S(b)=-2(\\cos b+\\sin b)$")
    ax.errorbar([r[1] / np.pi for r in rows], [r[2] for r in rows],
                yerr=[r[3] for r in rows], fmt="o", ms=3.5, capsize=3,
                color="C0", label=f"sampled, $N={SHOTS}$")
    ax.axvline(B / np.pi, color="C3", ls=":", lw=1, label="issued $b=\\pi/3$")
    ax.axhline(-2 * np.sqrt(2), color="0.5", ls="--", lw=0.8)
    ax.set_xlabel("Bob's angle $b/\\pi$")
    ax.set_ylabel("$S$")
    ax.legend(fontsize=6.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "S_vs_b.pdf"))
    fig.savefig(os.path.join(OUT, "S_vs_b.png"), dpi=200)
    plt.close(fig)
    return rows


def error_against_shots(S_hand):
    say("\n=== Task 3(iii): error of S against N ===")
    errs, ses = [], []
    for N in N_LIST:
        E, se, S, seS, used, _ = sample_S(B, N, label=f"N={N}")
        error = abs(S - S_hand)
        errs.append(error)
        ses.append(seS)
        say(f"N = {N}: S = {S:+.4f} +/- {seS:.4f}, "
            f"absolute error = {error:.4f} = {error / seS:.2f} SE, "
            f"seeds {used[0]}-{used[-1]}")
        macro(f"errN{N}", error)
        macro(f"seN{N}", seS)
        macro(f"SN{N}", S, "{:+.4f}")
        macro(f"ratioN{N}", error / seS, "{:.2f}")
        macro(f"seedN{N}", f"{used[0]}--{used[-1]}")

    # se(S) = sigma_1 / sqrt(N) with sigma_1^2 = sum over settings of 1 - E^2
    sig1 = np.sqrt(sum(1 - E_pred(A_ANG[i], bob_angles(B)[j]) ** 2
                       for i, j in SETTINGS))
    say(f"se(S) = {sig1:.3f}/sqrt(N)")
    macro("sigOne", sig1, "{:.3f}")

    Ns = np.logspace(2, 4, 100)
    fig, ax = plt.subplots(figsize=(3.4, 2.5))
    ax.loglog(N_LIST, errs, "o-", color="C0", ms=4,
              label="$|S_{\\mathrm{sampled}}-S_{\\mathrm{pred}}|$")
    ax.loglog(Ns, sig1 / np.sqrt(Ns), "k--", lw=1,
              label=f"standard error ${sig1:.3f}/\\sqrt{{N}}$")
    ax.set_xlabel("shots per setting $N$")
    ax.set_ylabel("absolute error in $S$")
    ax.legend(fontsize=6.5, loc="lower left")
    ax.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "error_vs_N.pdf"))
    fig.savefig(os.path.join(OUT, "error_vs_N.png"), dpi=200)
    plt.close(fig)
    return errs, ses


# ---- Task 4 -------------------------------------------------------------
def crossing(b, lo=0.0, hi=0.16, tol=1e-7):
    """Error rate at which |S| (exact, noisy) falls to 2, by bisection."""
    f = lambda r: abs(exact_noisy_S(b, r)) - 2      # noqa: E731
    if f(lo) <= 0 or f(hi) > 0:
        return float("nan")
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return 0.5 * (lo + hi)


def S_gate_model(b, r):
    """Gate-counting check of the exact noisy S: each depolarising error
    that can reach a correlator multiplies it by (1 - r); the a0 settings
    see 4 such gates, the a1 settings 5 (see the report)."""
    return -2 * (1 - r) ** 4 * (np.cos(b) + (1 - r) * np.sin(b))


def noise_study():
    say(f"\n=== Task 4: depolarising noise, b = pi/3, N = {SHOTS} ===")
    tags = ["a", "b", "c", "d"]
    samp = []
    for t, r in zip(tags, NOISE_RATES):
        E, se, S, seS, used, _ = sample_S(B, SHOTS, p=r)
        Sx = exact_noisy_S(B, r)
        z = hp.z_score(S, Sx, seS)
        samp.append((r, S, seS, Sx, used))
        say(f"r = {r:.2f}: sampled S = {S:+.4f} +/- {seS:.4f}, exact noisy "
            f"S = {Sx:+.4f} (z = {z:+.2f}), |S|-2 = {abs(S) - 2:+.4f}, "
            f"{(abs(S) - 2) / seS:.1f} SE; seeds {used[0]}-{used[-1]}")
        macro(f"nr{t}", r, "{:.2f}")
        macro(f"nS{t}", S, "{:+.4f}")
        macro(f"nse{t}", seS)
        macro(f"nSx{t}", Sx, "{:+.4f}")
        macro(f"nz{t}", z, "{:+.2f}")
        macro(f"nsig{t}", (abs(S) - 2) / seS, "{:.1f}")
        macro(f"nseed{t}", f"{used[0]}--{used[-1]}")
        macro(f"nloss{t}", 100 * (1 - abs(Sx) / abs(S_pred(B))), "{:.1f}")
        for (i, j) in SETTINGS:
            ratio = exact_noisy_E(A_ANG[i], bob_angles(B)[j], r) / \
                E_pred(A_ANG[i], bob_angles(B)[j])
            macro(f"nfac{t}{i}{j}", ratio)

    say("exact noisy S (exact_probabilities) and gate-counting model "
        "-2(1-r)^4 [cos b + (1-r) sin b]:")
    Sgrid = np.array([exact_noisy_S(B, r) for r in EXACT_RATES])
    Sopt = np.array([exact_noisy_S(np.pi / 4, r) for r in EXACT_RATES])
    dev = 0.0
    for r, s1, s2 in zip(EXACT_RATES, Sgrid, Sopt):
        m = S_gate_model(B, r)
        dev = max(dev, abs(m - s1), abs(S_gate_model(np.pi / 4, r) - s2))
        say(f"  r = {r:.2f}: S(b=pi/3) = {s1:+.4f} (model {m:+.4f})   "
            f"S(b=pi/4) = {s2:+.4f}")
        macro(f"gS{int(round(r * 100)):02d}", s1, "{:+.3f}")
    say(f"largest |exact - model| on the grid: {dev:.1e}")
    macro("modeldev", dev, "{:.0e}")

    rc = crossing(B)
    say(f"|S| falls to 2 at r = {rc:.4f} for b = pi/3 (bisection on the "
        f"exact noisy S)")
    macro("rcross", rc, "{:.4f}")
    say("crossing rate for other Bob angles:")
    for name, b in [("pi/8", np.pi / 8), ("pi/4", np.pi / 4),
                    ("3pi/8", 3 * np.pi / 8)]:
        rb = crossing(b)
        say(f"  b = {name}: |S(0)| = {abs(S_pred(b)):.4f}, "
            f"|S| = 2 at r = {rb:.4f}")
        macro("rcross" + name.replace("/", ""), rb, "{:.4f}")

    fig, ax = plt.subplots(figsize=(3.4, 2.5))
    ax.axhspan(-2, 2, color="0.92", label="local bound $|S|\\leq 2$")
    ax.plot(EXACT_RATES, Sgrid, "k-", lw=1.2, label="exact, $b=\\pi/3$")
    ax.plot(EXACT_RATES, Sopt, "--", color="0.5", lw=1,
            label="exact, $b=\\pi/4$")
    ax.errorbar([s[0] for s in samp], [s[1] for s in samp],
                yerr=[s[2] for s in samp], fmt="o", ms=3.5, capsize=3,
                color="C0", label=f"sampled, $N={SHOTS}$", zorder=3)
    ax.axvline(rc, color="C3", ls=":", lw=1,
               label=f"$|S|=2$ at $r={rc:.4f}$")
    ax.set_xlabel("error rate $r$")
    ax.set_ylabel("$S$")
    ax.set_ylim(-3.0, 0.2)
    ax.legend(fontsize=6.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "S_vs_noise.pdf"))
    fig.savefig(os.path.join(OUT, "S_vs_noise.png"), dpi=200)
    plt.close(fig)
    return samp, rc


def main():
    environment()
    say(f"student {STUDENT_ID}  family {FAMILY}  pair {PARAMS['pair']}  "
        f"b = pi/3 = {B:.6f}  N = {SHOTS}  seed {SEED}  p = {P_ERR}")
    E_hand, S_hand = predictions()
    exact_check(E_hand)
    sampled_run(E_hand, S_hand)
    b_scan()
    error_against_shots(S_hand)
    noise_study()
    say(f"\nseeds used: {SEED} to {seeds.next - 1} "
        f"({seeds.next - SEED} runs, one seed per run, in the order above)")
    macro("seedLast", str(seeds.next - 1))
    macro("nRuns", str(seeds.next - SEED))
    with open(os.path.join(OUT, "results.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(_log) + "\n")
    with open(os.path.join(OUT, "numbers.tex"), "w", encoding="utf-8") as f:
        f.write("% generated by 0426062513_Assignment.py -- do not edit\n")
        for k, v in _tex.items():
            f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
    print(f"\nwrote {OUT}/results.txt, numbers.tex and figures")


if __name__ == "__main__":
    main()
