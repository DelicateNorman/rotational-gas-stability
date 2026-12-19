"""Independent periodic-grid checks. These estimates are not enclosures."""

import numpy as np
from scipy.linalg import expm, svdvals


def need(x, tag):
    if not x:
        raise ValueError(tag)


def snapshot(n):
    x = 2 * np.pi * np.arange(n)[:, None] / n
    th = x.T
    e = np.cos(th - 0.27)
    k = np.fft.fftfreq(n) * n

    def dx(v, p=1):
        return np.fft.ifft((1j * k[:, None]) ** p * np.fft.fft(v, axis=0), axis=0).real

    def dt(v, p=1):
        return np.fft.ifft((1j * k) ** p * np.fft.fft(v, axis=1), axis=1).real

    def P(v):
        return v.mean(axis=1, keepdims=True)

    F = (
        1 / 3
        + 0.023 * np.sin(x + th)
        + 0.022 * np.cos(2 * x)
        - 0.009 * np.cos(3 * x - th)
        + 0.014 * np.sin(2 * x - 2 * th)
        + 0.012 * np.sin(x)
    )
    nu = 0.021
    a = 1 - P(F)
    Ft = -dx(e * F * a) + nu * dt(F, 2)
    Z = dx(F, 3)
    Zt = dx(Ft, 3)
    r = P(Z)
    W = Z / F
    ell = r / a
    # Full time derivative including both evolving denominators.
    rate = np.mean(W * Zt - 0.5 * W**2 * Ft - ell * P(Zt) - 0.5 * ell**2 * P(Ft))
    diss = nu * np.mean(F * dt(W) ** 2)
    # Order three has exactly two proper product terms.
    comm = 3 * e * dx(dx(F) * P(dx(F, 2)) + dx(F, 2) * P(dx(F)))
    terms = [
        np.mean(ell * P(e * Z) * dx(a)),
        np.mean(W * r * e * dx(F)),
        np.mean((W - ell) * comm),
    ]
    residual = rate + diss - sum(terms)
    need(abs(residual) < 1e-9 and abs(terms[1]) > 1e-6, "energy")
    print(
        n,
        "rate, dissipation, three signed terms, residual",
        *[float(v) for v in [rate, diss, *terms, residual]],
    )


def rate(n, nu, b=0.5):
    # Unit streaming frequency. Angular collocation, not the half-line reduction.
    j = np.arange(n)
    e = np.cos(2 * np.pi * j / n)
    d2 = np.fft.ifft(
        -((np.fft.fftfreq(n) * n)[:, None] ** 2) * np.fft.fft(np.eye(n), axis=0), axis=0
    ).real
    gen = nu * d2 - 1j * e[:, None] * (np.eye(n) - b / n)
    t = 1 / np.sqrt(nu)
    gap = -np.linalg.eigvals(gen).real.max()
    T = expm(gen * t)
    return np.array(
        [gap * t, svdvals(T)[0], np.linalg.norm(T.mean(axis=0)) * np.sqrt(n)]
    )


if __name__ == "__main__":
    for n in (36, 54, 72):
        snapshot(n)
    print("coupling, nu, gap/sqrt(nu), norm, density norm, grid shift")
    for b in (0.25, 0.5, 0.8):
        for nu in (1e-2, 1e-3, 1e-4, 1e-5):
            a = rate(256, nu, b)
            z = rate(384, nu, b)
            difference = np.max(abs(z - a))
            print(b, nu, *["%.9g" % v for v in z], "%.3g" % difference)
            need(np.all(z > 0) and z[1] < 1 / np.sqrt(1 - b) + 1e-8, "finite-grid norm")
            need(difference < 1e-6, "grid convergence")
