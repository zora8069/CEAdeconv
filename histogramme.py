from matplotlib import pyplot as plt
from scipy.optimize import curve_fit
import pandas as pd
import numpy as np
import matplotlib.colors as clr  # pour la couleur clr.to_rgba (comme ton ancien code)

# ============================================================
#   1️⃣ Création d’un histogramme pour une seule section
# ============================================================

def calculer_histogramme_section(section, nb_bin=200, mass_max=200):
    """
    Calcule l’histogramme des masses pour une seule section.

    Args:
        section (DataFrame): section contenant les masses.
        nb_bin (int): nombre de bins pour l’histogramme.
        mass_max (int): masse maximale à considérer.

    Returns:
        dict: { "H_y": np.array, "H_x": np.array }
    """
    counts, bin_edges = np.histogram(
        section['Mass'],
        bins=np.linspace(0, mass_max, num=nb_bin + 1)
    )
    H_x = bin_edges[:-1] + (bin_edges[1] - bin_edges[0]) / 2
    return {"H_y": counts, "H_x": H_x}


# ============================================================
#   2️⃣ Calcul du bruit de fond et fit
# ============================================================

import numpy as np
from scipy.optimize import curve_fit


def calculer_bruit_fond(H_y, H_x, range_back):
    n_back = []

    for (borne_min, borne_max) in range_back:
        # Sélectionne les indices de H_x compris dans la plage
        mask = (H_x >= borne_min) & (H_x <= borne_max)

        # Moyenne des comptes sur cette plage
        if np.any(mask):
            mean_y = np.sum(H_y[mask]) / np.count_nonzero(mask)
            mean_x = np.mean(H_x[mask])
            n_back.append([mean_x, mean_y])

    return np.array(n_back)


def power_law(x, a, b):
    return a * (x ** b)


def fit_bruit(n_back,fit_lineaire, nb_bin=200, mass_max=200):
    """
    Ajuste le bruit de fond soit avec une loi puissance, soit par interpolation linéaire
    selon le paramètre fit_lineaire.

    fit_lineaire : booléen
        True  -> interpolation linéaire entre les points de bruit
        False -> fit avec une loi puissance
    """
    # --- Axe X pour le fit ---
    X_trace = np.linspace(0, mass_max, num=nb_bin)

    if fit_lineaire:
        # Interpolation linéaire entre les points de bruit
        back_fit = np.interp(X_trace, n_back[:, 0], n_back[:, 1])
    else:
        # Fit  avec loi puissance
        popt, pcov = curve_fit(power_law, n_back[:, 0], n_back[:, 1])
        back_fit = power_law(X_trace, *popt)

    return X_trace, back_fit


# ============================================================
#   3️⃣ Affichage et sauvegarde
# ============================================================
def afficher_histogramme(H_counts, H_x, n_back, back_fit, dossier_sortie, idx_section, clr_bg='#CF597E'):
    """Version 100% équivalente visuellement, mais beaucoup plus rapide."""
    # --- Création figure ---
    fig, ax = plt.subplots(figsize=(10, 6))

    # --- Tracé de l'histogramme déjà calculé ---
    ax.fill_between(H_x, H_counts, step="mid", color=clr.to_rgba(clr_bg, 0.15), edgecolor='#94415b', linewidth=1)
    ax.step(H_x, H_counts, where='mid', color='#94415b', linewidth=1)

    # --- Tracés du bruit de fond ---
    if n_back is not None:
        ax.plot(n_back[:, 0], n_back[:, 1], color='black', linewidth=1.2, label="Bruit mesuré")
    if back_fit is not None:
        ax.plot(H_x, back_fit, linestyle='--', color='blue', linewidth=1.2, label="Fit du bruit")

    # --- Mise en forme identique ---
    ax.set_yscale('log')
    ax.set_xlim(0, 200)
    ax.set_xlabel("Masse (u)")
    ax.set_ylabel("Comptes (log)")
    ax.set_title(f"Spectrum – Section {idx_section + 1}")
    ax.legend()

    # --- Sauvegarde ---
    chemin = f"{dossier_sortie}/mass_spectrum_section_{idx_section + 1}.png"
    fig.savefig(chemin, dpi=150)
    plt.close(fig)


# ============================================================
#   4️⃣ Soustraction du bruit et lissage
# ============================================================

def soustraire_bruit(H_counts, back_fit):
    """Soustrait le bruit de fond fitté à l’histogramme."""
    back_fit_corrected = np.copy(back_fit)
    if len(back_fit_corrected) > 0:
        back_fit_corrected[0] = 0
    return H_counts - back_fit_corrected


def smoothing(H_substracted, H_x, smoothing_op=0, nb_points=5):
    """Lissage local par régression linéaire glissante."""
    if smoothing_op != 1:
        return H_substracted

    def smoothing_operator(x, b, c):
        return b * x + c

    step = (nb_points - 1) // 2
    H_smoothed = np.copy(H_substracted)
    for i in range(step, len(H_substracted) - step):
        x_window = H_x[i - step:i + step + 1]
        y_window = H_substracted[i - step:i + step + 1]
        popt, _ = curve_fit(smoothing_operator, x_window, y_window)
        H_smoothed[i] = smoothing_operator(H_x[i], *popt)

    return H_smoothed
