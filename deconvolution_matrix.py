# deconvolution_matricielle.py
import numpy as np
from scipy.optimize import nnls


def count_ions_in_peaks(M, H_x, H_substracted):
    """Compte les ions sous chaque pic."""
    for i in M:
        mask = (H_x >= i.start) & (H_x < i.end)
        i.n_ions_m1 = np.sum(H_substracted[mask])
        #print(i.n_ions_m1)

    nb_ions_section = sum(p.n_ions_m1 for p in M if p.start >= H_x[0] and p.end <= H_x[-1])
    return nb_ions_section



def deconvolve_group(M_groupe):
    """
    Déconvolution sur un groupe de pics (même isotope).
    Retourne le groupe traité, les matrices Z/Y et le R² associé.
    """
    # Extraction des noms uniques d'espèces et de pics
    list_spe = [j.name_spe for j in M_groupe]
    list_pea = [j.name_pea for j in M_groupe]
    list_spe_uniq = list(dict.fromkeys(list_spe))
    list_pea_uniq = list(dict.fromkeys(list_pea))

    # Construction de la matrice P et du vecteur Y
    P = np.zeros((len(list_spe_uniq), len(list_pea_uniq)))
    Y = np.zeros(len(list_pea_uniq))
    for j in M_groupe:
        P[list_spe_uniq.index(j.name_spe), list_pea_uniq.index(j.name_pea)] = j.ab_th
        Y[list_pea_uniq.index(j.name_pea)] = j.n_ions_m1

    # Résolution non-négative
    X = nnls(P.T, Y)[0]

    # Reconstruction du signal déconvolué
    Z = np.zeros((len(list_spe_uniq), len(list_pea_uniq)))
    for j in M_groupe:
        j.n_ions_true = j.n_ions_m1
        j.n_ions_m1 = j.ab_th * X[list_spe_uniq.index(j.name_spe)]
        Z[list_spe_uniq.index(j.name_spe), list_pea_uniq.index(j.name_pea)] = j.n_ions_m1

    # Calcul du R² pour le groupe
    err_sq = sum((np.sum(Z[:, col]) - Y[col]) ** 2 for col in range(len(list_pea_uniq)))
    tot_sq = sum(Y[col] ** 2 for col in range(len(list_pea_uniq)))
    r_squared = 1 - err_sq / tot_sq if tot_sq != 0 else 0

    return M_groupe, Z, Y, r_squared


def deconvolve_total(M, groupes_ignores):
    """
    Déconvolution globale : traite tous les groupes sauf ceux ignorés.
    Identifie le pic majoritaire et retourne son R².
    """
    M_final, infos_plot = [], []
    r_squared_major = 0
    peak_major_value = -np.inf
    isotope_major = None

    # Boucle sur tous les isotopes
    for isotope in range(max(m.isotope for m in M) + 1):
        if isotope in groupes_ignores:
            print(f"Isotope {isotope} ignoré.")
            continue

        M_groupe = [s for s in M if s.isotope == isotope]
        if not M_groupe:
            continue

        # Déconvolution du groupe
        M_groupe, Z, Y, r_squared = deconvolve_group(M_groupe)
        M_final.extend(M_groupe)

        # Recherche du pic le plus intense dans ce groupe
        max_ions = max(j.n_ions_true for j in M_groupe)

        # Mise à jour du groupe majoritaire global
        if max_ions > peak_major_value:
            peak_major_value = max_ions
            r_squared_major = r_squared
            isotope_major = isotope

        # Données pour le tracé
        list_spe_unique = list(dict.fromkeys(j.name_spe for j in M_groupe))
        infos_plot.append({
            "M_groupe": M_groupe,
            "Z": Z,
            "Y": Y,
            "list_spe_unique": list_spe_unique,
            "isotope": isotope
        })

    if isotope_major is not None:
        print(f"Isotope majoritaire : {isotope_major} (R² = {r_squared_major:.3f})")

    return M_final, r_squared_major, infos_plot