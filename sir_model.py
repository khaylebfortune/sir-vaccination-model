"""SIR epidemic model with vaccination, solved using Euler's method.

S (susceptible), I (infected), R (recovered) with frequency-dependent
transmission:

    dS/dt = -beta * S * I / N
    dI/dt =  beta * S * I / N - gamma * I
    dR/dt =  gamma * I

The three equations sum to zero, so S + I + R stays equal to N.
"""

import numpy as np

# --- Model parameters ---------------------------------------------------
N = 1_000_000      # total population
I0 = 10            # initial number infected
BETA = 0.3         # transmission rate (contacts per person per day)
GAMMA = 0.1        # recovery rate (1 / infectious period in days)
H = 0.1            # Euler step size (days)
DAYS = 160         # length of simulation (days)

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
              N=N, h=H, days=DAYS):
    """Solve the SIR system with Euler's method.

    Returns numpy arrays (t, S, I, R). All three derivatives are computed
    from the values at the start of each step before any of them are
    updated, so the step is applied simultaneously.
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

    return np.array(t), np.array(S), np.array(I), np.array(R)


if __name__ == "__main__":
    t, S, I, R = euler_sir(S0=N - I0, I0=I0, R0_recovered=0)

    print(f"R0 = beta / gamma = {R0:.1f}")
    print(f"steps = {len(t) - 1}, final time = {t[-1]:.1f} days\n")

    print(f"{'day':>6} {'S':>14} {'I':>14} {'R':>14}")
    for day in (0, 20, 40, 60, 80, 160):
        k = int(round(day / H))
        print(f"{t[k]:>6.0f} {S[k]:>14.1f} {I[k]:>14.1f} {R[k]:>14.1f}")

    peak_k = int(np.argmax(I))
    print(f"\npeak infections = {I[peak_k]:.0f} on day {t[peak_k]:.1f}")
