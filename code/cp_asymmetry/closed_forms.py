"""Closed-form functions used in the paper (Thakur, 'Baryogenesis in modulus-dominated universes')."""
import numpy as np


def J(a):
    """J(a) = int_a^1 (1-s)^2 (s-a)^2 / s ds ,  a = rho^2."""
    return -a ** 4 / 12 + 2 * a ** 3 / 3 - a ** 2 * np.log(a) - 2 * a / 3 + 1 / 12


def F_closed(rho):
    """Contact-regime loop function, eps_V = |z|^2 w^2 F(rho) sin(theta),  w = M_X/m_sfermion, rho = M_Y/M_X."""
    rho = np.asarray(rho, float)
    return 3 * rho / (4 * np.pi) * J(rho ** 2)


F_MAX = 3.15e-3      # maximum of F_closed, at rho = 0.265


def gS(x):
    """Textbook self-energy function (Standard Model normalisation), x = M2^2/M1^2."""
    return np.sqrt(x) / (1 - x)


def gV(x):
    """Textbook vertex function, x = M2^2/M1^2."""
    return np.sqrt(x) * (1 - (1 + x) * np.log(1 + 1 / x))
