# calcul_concentrations.py
import numpy as np

def compute_composition(M_final, list_el, list_spe_uniq_total):
    """
    Calcule les concentrations et incertitudes d'après les ions déconvolués.
    Retourne directement des arrays prêts à être stockés dans les vecteurs C.
    """
    Comptage = np.zeros(len(list_el))
    Comptage_ions = np.zeros(len(list_spe_uniq_total))

    # Comptage par élément
    for c, el in enumerate(list_el):
        for i in M_final:
            for elt in [i.elt1, i.elt2, i.elt3, i.elt4, i.elt5, i.elt6]:
                if elt == el:
                    Comptage[c] += i.n_ions_m1

    # Comptage par espèce
    for c, spe in enumerate(list_spe_uniq_total):
        for i in M_final:
            if i.name_spe == spe:
                Comptage_ions[c] += i.n_ions_m1

    # Concentrations
    total_atomes = np.sum(Comptage)
    total_ions = np.sum(Comptage_ions)
    concentrations_array = Comptage / total_atomes
    concentrations_ions_array = Comptage_ions / total_ions

    # Incertitudes statistiques
    sigma_array = np.sqrt(concentrations_array * (1 - concentrations_array) / total_atomes)
    sigma_ions_array = np.sqrt(concentrations_ions_array * (1 - concentrations_ions_array) / total_ions)

    return concentrations_array, sigma_array, concentrations_ions_array, sigma_ions_array
