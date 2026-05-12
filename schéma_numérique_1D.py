import numpy as np
import matplotlib.pyplot as plt


def solve_n_p_laplace_1d(p_val, temps_fin, nb_points, nb_instants, eps=1e-10):
    longueur = 1.0
    dx = longueur / (nb_points - 1)
    dt = temps_fin / nb_instants
    points_x = np.linspace(0, longueur, nb_points)

    sol_manufacturee = -1 / 3 * points_x**3 + 1 / 2 * points_x**2
    gradient_cible = -(points_x**2) + points_x

    if p_val == 3:
        n_p_l = (
            -1 / 3 * points_x**3 * np.abs(sol_manufacturee)
            + points_x**6 / np.abs(gradient_cible + eps)
            + points_x**5 / np.abs(gradient_cible + eps)
            + 1 / 2 * points_x**2 * np.abs(sol_manufacturee)
            - 1 / 2 * points_x**4 / np.abs(gradient_cible + eps)
            - 3 * points_x**4 / np.abs(gradient_cible + eps)
            - 3 / 2 * points_x**4 / np.abs(gradient_cible + eps)
            + points_x**3 / np.abs(gradient_cible + eps)
            + 2 * points_x * np.abs(gradient_cible)
            + 5 / 2 * points_x**3 / np.abs(gradient_cible + eps)
            + 1 / 2 * points_x**3 / np.abs(gradient_cible + eps)
            - 1 / 2 * points_x**2 / np.abs(gradient_cible + eps)
            - 1 / 2 * points_x**2 / np.abs(gradient_cible + eps)
            - np.abs(gradient_cible)
        )
    elif p_val == 4:
        n_p_l = (
            -1 / 3 * points_x**3 * sol_manufacturee**2
            + 4 * points_x**5
            - points_x**4
            + 1 / 2 * points_x**2 * sol_manufacturee**2
            - 9 * points_x**4
            + 2 * points_x**3
            + 2 * points_x * gradient_cible**2
            + 6 * points_x**3
            - 2 * points_x**2
            - gradient_cible**2
        )

    source_f = -n_p_l
    u_n = np.zeros(nb_points)

    for k in range(nb_instants):
        u_suiv = np.copy(u_n)
        grad_inter = np.diff(u_n) / dx
        flux = (np.abs(grad_inter) ** (p_val - 2) + eps) * grad_inter

        terme_diff = np.diff(flux) / dx
        terme_reac = (np.abs(u_n[1:-1]) ** (p_val - 2) + eps) * u_n[1:-1]

        u_suiv[1:-1] = u_n[1:-1] + dt * (terme_diff + terme_reac + source_f[1:-1])
        u_suiv[0], u_suiv[-1] = u_suiv[1], u_suiv[-2]
        u_n = u_suiv

    return points_x, u_n, sol_manufacturee


p_choisi = 3
x, u_num, u_exact = solve_n_p_laplace_1d(
    p_val=p_choisi, temps_fin=0.5, nb_points=60, nb_instants=100000
)

plt.figure(figsize=(10, 6))
plt.plot(x, u_num, "b-", linewidth=2, label="Solution numérique (Euler)")
plt.plot(x, u_exact, "r--", linewidth=1.5, label="Solution exacte (manufacturée)")

plt.title(f"Comparaison Solution Numérique vs Manufacturée (p={p_choisi})")
plt.xlabel("Position sur le domaine (x)")
plt.ylabel("Valeur de la solution u(x)")
plt.grid(True, which="both", linestyle="--", alpha=0.5)
plt.legend()

plt.show()

print(f"Erreur maximale : {np.max(np.abs(u_num - u_exact)):.2e}")
