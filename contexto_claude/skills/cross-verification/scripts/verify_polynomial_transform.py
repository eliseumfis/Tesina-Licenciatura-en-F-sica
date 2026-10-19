#!/usr/bin/env python3
"""
Plantilla para verificar numéricamente una transformación polinomial (ej. depresión de
Tschirnhaus, cambio de variable en un polinomio, reducción P5->P3 en un límite K=0) por
composición directa con numpy.poly1d, sobre varios juegos de parámetros aleatorios.

No usar la fórmula "de memoria" para los coeficientes transformados sin correr esto primero --
ya hubo al menos un error real de coeficiente binomial en este proyecto que este tipo de
chequeo hubiera atrapado de inmediato.

Adaptar `original_poly` y `transformed_poly` (y la transformación de variable, si aplica) al
caso concreto que se esté verificando.
"""
import numpy as np


def original_poly(coeffs_original, x):
    """coeffs_original: dict o tupla con los coeficientes del polinomio original.
    Reemplazar por la construcción real del polinomio de este proyecto (ej. P5(r))."""
    return np.poly1d(coeffs_original)(x)


def transform_variable(x, *params):
    """Reemplazar por la transformación de variable real (ej. la sustitución de Tschirnhaus,
    o el límite K->0 que reduce P5 a P3)."""
    raise NotImplementedError("Definir la transformación de variable concreta acá.")


def transformed_poly(coeffs_transformed, y):
    return np.poly1d(coeffs_transformed)(y)


def random_case(rng, n_coeffs, scale=5.0):
    return rng.uniform(-scale, scale, size=n_coeffs)


def verify(n_cases=50, seed=0, tol=1e-9):
    rng = np.random.default_rng(seed)
    max_err = 0.0
    for i in range(n_cases):
        # --- Adaptar: generar parámetros físicos aleatorios razonables (M, Q, gamma, m, q, K, E...)
        # y construir coeffs_original y coeffs_transformed a partir de ellos con las fórmulas
        # que se quieren verificar. Ejemplo genérico:
        coeffs_original = random_case(rng, n_coeffs=6)   # ej. P5 tiene 6 coeficientes
        coeffs_transformed = coeffs_original  # PLACEHOLDER -- reemplazar por la fórmula real

        x = rng.uniform(-3, 3)
        try:
            y = transform_variable(x)
        except NotImplementedError:
            print("Definir transform_variable() y las fórmulas de coeficientes antes de correr "
                  "esta verificación.")
            return

        lhs = original_poly(coeffs_original, x)
        rhs = transformed_poly(coeffs_transformed, y)
        err = abs(lhs - rhs)
        max_err = max(max_err, err)

    status = "OK" if max_err < tol else "FALLA"
    print(f"[{status}] Error máximo sobre {n_cases} casos aleatorios: {max_err:.3e} "
          f"(tolerancia {tol:.0e})")


if __name__ == "__main__":
    verify()
