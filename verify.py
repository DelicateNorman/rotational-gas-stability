"""Exact checks of the identities in the angular-diffusion note."""

import sympy as s


def check(ok, name):
    if not ok:
        raise ValueError(name)


def zero(A):
    return all(s.expand(z) == 0 for z in A)


def chains(dim):
    a = s.Symbol("a", real=True)
    U = s.zeros(dim)
    for j in range(dim - 1):
        U[j + 1, j] = 1
    J = (U + U.T) / 2
    Ja = J.copy()
    Ja[0, 1] = Ja[1, 0] = a
    P = s.diag(1, *([0] * (dim - 1)))
    last = s.diag(*([0] * (dim - 1)), 1)
    V = s.eye(dim) + (1 - 4 * a**2) * U.T**2 + (2 * a - 1) * P
    M = s.I * (U - U.T)
    # Use just the columns unaffected by deleting the far link.
    check(zero((V * Ja - J * V)[:, :-1]), "similarity")
    check(V.det() == 2 * a, "pivot")
    check(zero(s.I * (J * M - M * J) + P - last), "boundary observation")
    check(not zero(s.I * (J * M - M * J) + P), "missed far wall")
    check(not zero(((V - P) * Ja - J * (V - P))[:, :-1]), "wrong pivot")
    n = s.diag(*range(dim))
    T = (n + s.eye(dim)) ** 2 * V - V * n**2
    # On e_j: main term 2j+1 (2a at j=0), shifted term -2j+1.
    expected = (
        2 * n
        + s.eye(dim)
        + (2 * a - 1) * P
        + (1 - 4 * a**2) * U.T**2 * (s.eye(dim) - 2 * n)
    )
    check(zero(T - expected), "shifted diffusion")
    print(dim, "similarity, diffusion, endpoint signs, 2 mutations passed")


def flux(dim):
    # Unequal rational angle weights. Differentiate the nonlinear flux directly.
    x = s.Matrix(s.symbols("f0:" + str(dim), positive=True))
    q = s.Matrix([s.Rational(2 * (j + 1), dim * (dim + 1)) for j in range(dim)])
    v = s.Matrix(s.symbols("v0:" + str(dim)))
    a = 1 - q.dot(x)
    A = (s.diag(*v) * (x * a)).jacobian(x)
    H = s.diag(*[w / z for z, w in zip(x, q)]) - q * q.T / a
    check(all(s.cancel(z) == 0 for z in H * A - A.T * H), "flux Hessian")
    wrong = H + 2 * q * q.T / a
    check(any(s.cancel(z) != 0 for z in wrong * A - A.T * wrong), "wrong sign")
    print(dim, "directions: flux symmetrized; wrong sign rejected")


def quotient():
    z, f, dz, df = s.symbols("z f dz df", real=True)
    Q = z**2 / (2 * f)
    d = s.Matrix([dz, df])
    check(
        s.cancel(d.dot(s.hessian(Q, [z, f]) * d) - (dz - z * df / f) ** 2 / f) == 0,
        "quotient diffusion",
    )
    print("diffusion square passed")


if __name__ == "__main__":
    for n in (4, 7, 12):
        chains(n)
    for n in (2, 3, 5):
        flux(n)
    quotient()
