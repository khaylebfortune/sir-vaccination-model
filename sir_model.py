"""SIR epidemic model with vaccination, solved using Euler's method.

S (susceptible), I (infected), R (recovered) with frequency-dependent
transmission:

    dS/dt = -beta * S * I / N
    dI/dt =  beta * S * I / N - gamma * I
    dR/dt =  gamma * I

The three equations sum to zero, so S + I + R stays equal to N.
"""

import os

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

IMAGES_DIR = "images"

# --- Model parameters ---------------------------------------------------
N = 1_000_000      # total population
I0 = 10            # initial number infected
BETA = 0.3         # transmission rate (contacts per person per day)
GAMMA = 0.1        # recovery rate (1 / infectious period in days)
H = 0.1            # Euler step size (days)
DAYS = 160         # length of the baseline simulation (days)
VACC_MAX_DAYS = 12000  # safety cap for the (self-terminating) vaccination runs

R0 = BETA / GAMMA  # basic reproduction number = 3


def sir_derivs(S, I, R, beta=BETA, gamma=GAMMA, N=N):
    """Right-hand sides of the SIR system at the current state."""
    infection = beta * S * I / N
    recovery = gamma * I
    dS = -infection
    dI = infection - recovery
    dR = recovery
    return dS, dI, dR


def euler_sir(S0, I0, R0_recovered, beta=BETA, gamma=GAMMA,
              N=N, h=H, days=DAYS, stop_when_over=False):
    """Solve the SIR system with Euler's method.

    Returns numpy arrays (t, S, I, R). All three derivatives are computed
    from the values at the start of each step before any of them are
    updated, so the step is applied simultaneously.

    With stop_when_over=True the integration halts once fewer than one
    person is still infected, and `days` acts only as a safety cap. This
    matters for slow, near-threshold outbreaks: their epidemic peak can
    fall many hundreds of days out, so a fixed horizon would cut them off
    before they peak and understate both the peak and the final size.
    """
    n_steps = int(round(days / h))

    t = [0.0]
    S = [S0]
    I = [I0]
    R = [R0_recovered]

    for _ in range(n_steps):
        dS, dI, dR = sir_derivs(S[-1], I[-1], R[-1], beta, gamma, N)
        S.append(S[-1] + h * dS)
        I.append(I[-1] + h * dI)
        R.append(R[-1] + h * dR)
        t.append(t[-1] + h)
        if stop_when_over and I[-1] < 1.0:
            break

    return np.array(t), np.array(S), np.array(I), np.array(R)


def check_solution():
    """Sanity checks on the baseline run (printed, with pass/fail marks)."""
    t, S, I, R = euler_sir(S0=N - I0, I0=I0, R0_recovered=0)
    total = S + I + R

    # 1. Conservation: S + I + R should stay at N (tests the loop logic,
    #    not Euler's accuracy, because the derivatives sum to zero).
    max_drift = float(np.max(np.abs(total - N)))
    cons_ok = max_drift < 1e-3
    print(f"[{'ok' if cons_ok else 'FAIL'}] conservation: "
          f"max |S+I+R - N| = {max_drift:.2e}")

    # 2. Nothing goes negative.
    min_val = float(min(S.min(), I.min(), R.min()))
    pos_ok = min_val >= 0
    print(f"[{'ok' if pos_ok else 'FAIL'}] non-negativity: "
          f"smallest compartment value = {min_val:.1f}")

    # 3. I rises then falls (single interior peak, not at an endpoint).
    peak_k = int(np.argmax(I))
    shape_ok = 0 < peak_k < len(I) - 1
    print(f"[{'ok' if shape_ok else 'FAIL'}] I rises then falls: "
          f"peak on day {t[peak_k]:.1f} (index {peak_k} of {len(I) - 1})")

    # 4. Peak occurs when S/N ~ 1/R0 (dI/dt changes sign there).
    s_frac = S[peak_k] / N
    peak_ok = abs(s_frac - 1 / R0) < 0.01
    print(f"[{'ok' if peak_ok else 'FAIL'}] peak at S/N ~ 1/R0: "
          f"S/N = {s_frac:.4f} vs 1/R0 = {1 / R0:.4f}")

    # 5. Halving h should barely move the peak (Euler converging).
    _, _, I_fine, _ = euler_sir(S0=N - I0, I0=I0, R0_recovered=0, h=0.05)
    rel_change = abs(I_fine.max() - I.max()) / I.max()
    conv_ok = rel_change < 0.01
    print(f"[{'ok' if conv_ok else 'FAIL'}] h-refinement (h=0.1 vs 0.05): "
          f"peak changes by {rel_change * 100:.3f}%")


def plot_baseline():
    """Plot S, I, R over time for the no-vaccination baseline."""
    t, S, I, R = euler_sir(S0=N - I0, I0=I0, R0_recovered=0)

    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(t, S, label="Susceptible", color="#1f77b4")
    ax.plot(t, I, label="Infected", color="#d62728")
    ax.plot(t, R, label="Recovered", color="#2ca02c")

    peak_k = int(np.argmax(I))
    ax.axvline(t[peak_k], color="grey", linestyle="--", linewidth=1)
    ax.annotate(f"peak: {I[peak_k] / 1e3:.0f}k on day {t[peak_k]:.0f}",
                xy=(t[peak_k], I[peak_k]),
                xytext=(t[peak_k] + 12, I[peak_k]),
                va="center", fontsize=9,
                arrowprops=dict(arrowstyle="->", color="grey"))

    ax.set_title(f"SIR epidemic (Euler's method), R0 = {R0:.0f}, no vaccination")
    ax.set_xlabel("time (days)")
    ax.set_ylabel("people")
    ax.set_xlim(0, DAYS)
    ax.set_ylim(bottom=0)
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()

    os.makedirs(IMAGES_DIR, exist_ok=True)
    out = os.path.join(IMAGES_DIR, "sir_baseline.png")
    fig.savefig(out, dpi=130)
    plt.close(fig)
    print(f"saved {out}")


def run_with_vaccination(p):
    """Run the model with a fraction p vaccinated before the outbreak.

    Vaccinated people start in R, so S0 = (1 - p) * N - I0 and R0 = p * N.
    The run self-terminates when the outbreak dies out, so near-threshold
    epidemics that take hundreds of days to peak are followed to the end
    rather than being cut off by a fixed horizon.
    """
    return euler_sir(S0=(1 - p) * N - I0, I0=I0, R0_recovered=p * N,
                     days=VACC_MAX_DAYS, stop_when_over=True)


def vaccination_experiment():
    """Sweep vaccination coverage p and show the herd-immunity threshold.

    Produces two figures and prints a summary table. The predicted
    threshold is p* = 1 - 1/R0, above which R_eff = R0*(1-p) <= 1 and no
    epidemic takes off.
    """
    p_threshold = 1 - 1 / R0

    # --- Figure 1: infection curves for a few coverage levels ----------
    # A fixed display window keeps the early, sharp peaks readable; the
    # p = 0.60 curve peaks around day 390 and is captured in full.
    curve_p = [0.0, 0.2, 0.4, 0.6, 0.67]
    display_days = 700

    fig, ax = plt.subplots(figsize=(9, 5.5))
    colors = plt.cm.viridis(np.linspace(0, 0.9, len(curve_p)))
    for p, c in zip(curve_p, colors):
        t, S, I, R = run_with_vaccination(p)
        r_eff = R0 * (1 - p)
        ax.plot(t, I, color=c, label=f"p = {p:.2f}  (R_eff = {r_eff:.2f})")

    ax.set_title("Infected over time for different vaccination coverage p")
    ax.set_xlabel("time (days)")
    ax.set_ylabel("infected people")
    ax.set_xlim(0, display_days)
    ax.set_ylim(bottom=0)
    ax.legend(title=f"R0 = {R0:.0f},  threshold p* = {p_threshold:.3f}")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    os.makedirs(IMAGES_DIR, exist_ok=True)
    out1 = os.path.join(IMAGES_DIR, "vaccination_curves.png")
    fig.savefig(out1, dpi=130)
    plt.close(fig)
    print(f"saved {out1}")

    # --- Summary table (each run followed to completion) ---------------
    table_p = [0.0, 0.2, 0.4, 0.6, 0.65, 0.67, 0.8]
    print(f"\n{'p':>6} {'R_eff':>7} {'peak I':>12} {'peak day':>9} "
          f"{'total infected':>15}")
    for p in table_p:
        t, S, I, R = run_with_vaccination(p)
        peak_k = int(np.argmax(I))
        # Everyone who caught the disease during the outbreak is someone
        # who left S. The I0 seed cases began in I, not S, so they are
        # not part of this count.
        total_infected = S[0] - S[-1]
        r_eff = R0 * (1 - p)
        print(f"{p:>6.2f} {r_eff:>7.2f} {I[peak_k]:>12.0f} "
              f"{t[peak_k]:>9.1f} {total_infected:>15.0f}")

    # --- Figure 2: peak infections vs p, with the threshold line -------
    p_sweep = np.linspace(0, 0.9, 91)
    peaks = []
    for p in p_sweep:
        _, _, I, _ = run_with_vaccination(p)
        peaks.append(I.max())
    peaks = np.array(peaks)

    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(p_sweep, peaks / 1e3, color="#d62728", label="peak infections")
    ax.axvline(p_threshold, color="black", linestyle="--", linewidth=1.2,
               label=f"threshold p* = 1 - 1/R0 = {p_threshold:.3f}")
    ax.set_title("Peak infection size vs vaccination coverage")
    ax.set_xlabel("vaccination coverage p")
    ax.set_ylabel("peak infected (thousands)")
    ax.set_xlim(0, 0.9)
    ax.set_ylim(bottom=0)
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    out2 = os.path.join(IMAGES_DIR, "threshold.png")
    fig.savefig(out2, dpi=130)
    plt.close(fig)
    print(f"saved {out2}")


def compare_with_scipy():
    """Check Euler against scipy's solve_ivp on the baseline run.

    solve_ivp uses an adaptive high-order method, so it acts as a
    reference. Euler with a coarse step lags the true peak slightly;
    shrinking h moves it toward the scipy curve.
    """
    def rhs(t, y):
        S, I, R = y
        dS, dI, dR = sir_derivs(S, I, R)
        return [dS, dI, dR]

    y0 = [N - I0, I0, 0.0]
    sol = solve_ivp(rhs, (0, DAYS), y0, dense_output=True,
                    rtol=1e-8, atol=1e-6)

    fig, ax = plt.subplots(figsize=(9, 5.5))
    t_ref = np.linspace(0, DAYS, 400)
    ax.plot(t_ref, sol.sol(t_ref)[1], color="black", linewidth=2.5,
            label="scipy solve_ivp (reference)")

    for h, style in [(0.1, "--"), (0.5, ":"), (2.0, "-.")]:
        t, S, I, R = euler_sir(S0=N - I0, I0=I0, R0_recovered=0, h=h)
        err = abs(I.max() - sol.sol(t_ref)[1].max()) / sol.sol(t_ref)[1].max()
        ax.plot(t, I, style, linewidth=1.6,
                label=f"Euler h = {h}  (peak error {err * 100:.2f}%)")
        print(f"Euler h = {h:<4}: peak I = {I.max():>10.0f}  "
              f"(peak error {err * 100:.3f}%)")

    print(f"scipy peak I = {sol.sol(t_ref)[1].max():.0f}")

    ax.set_title("Euler vs scipy solve_ivp: step size and accuracy")
    ax.set_xlabel("time (days)")
    ax.set_ylabel("infected people")
    ax.set_xlim(0, DAYS)
    ax.set_ylim(bottom=0)
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    os.makedirs(IMAGES_DIR, exist_ok=True)
    out = os.path.join(IMAGES_DIR, "scipy_comparison.png")
    fig.savefig(out, dpi=130)
    plt.close(fig)
    print(f"saved {out}")


if __name__ == "__main__":
    t, S, I, R = euler_sir(S0=N - I0, I0=I0, R0_recovered=0)

    print(f"R0 = beta / gamma = {R0:.1f}")
    print(f"steps = {len(t) - 1}, final time = {t[-1]:.1f} days\n")

    print(f"{'day':>6} {'S':>14} {'I':>14} {'R':>14}")
    for day in (0, 20, 40, 60, 80, 160):
        k = int(round(day / H))
        print(f"{t[k]:>6.0f} {S[k]:>14.1f} {I[k]:>14.1f} {R[k]:>14.1f}")

    peak_k = int(np.argmax(I))
    print(f"\npeak infections = {I[peak_k]:.0f} on day {t[peak_k]:.1f}\n")

    print("Correctness checks")
    print("-" * 18)
    check_solution()

    print()
    plot_baseline()

    print("\nVaccination experiment")
    print("-" * 22)
    vaccination_experiment()

    print("\nEuler vs scipy")
    print("-" * 14)
    compare_with_scipy()
