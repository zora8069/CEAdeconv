# remplissage.py

def remplir_noms(M):
    """
    Remplit les champs name_spe et name_pea de chaque Peak dans la liste M.
    Conserve les espèces comme H, HH, HHH, etc.
    """
    for i in M:
        # Liste brute des éléments non vides
        elements = [e for e in [i.elt1, i.elt2, i.elt3, i.elt4, i.elt5, i.elt6] if e]

        # Concaténation directe (H, H, H -> "HHH")
        i.name_spe = "".join(elements)

        # Ajout de la charge
        try:
            i.name_spe += "+" * int(i.charge)
        except:
            i.name_spe += "+"

        # Nom du pic pour identification
        i.name_pea = f"start{float(i.start):.3f}end{float(i.end):.3f}"

    return M


def extraire_especes_uniques(M):
    """
    Retourne la liste des espèces uniques à partir des objets M.
    """
    return list(dict.fromkeys(j.name_spe for j in M))

