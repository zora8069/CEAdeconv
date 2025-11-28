import os
from datetime import datetime

import numpy as np
import pandas as pd
from Peak import Peak
import shutil

# -------------------- Lecture du CSV principal --------------------
def lire_csv(file_path):
    """
    Lit un fichier CSV de spectre de masses et retourne un tableau structuré A_p.
    Utilise pandas pour une lecture beaucoup plus rapide que np.genfromtxt.
    """
    if not os.path.isfile(file_path):
        raise FileNotFoundError(f"Le fichier {file_path} n'existe pas.")
    
    # Lecture optimisée
    df = pd.read_csv(file_path)
    # Conversion en tableau structuré NumPy (équivalent à np.genfromtxt(names=True))
    A_p = df.to_records(index=False)
    return A_p


# -------------------- Comptage des ions --------------------
def compter_ions(A_p):
    """
    Compte le nombre total d'ions dans le tableau structuré.
    """
    nb_ions = A_p.size
    print(f"Le fichier contient : {nb_ions} ions ({nb_ions / 1e6:.2f} M events)")
    return nb_ions


# -------------------- Création du dossier de sortie --------------------
def creer_dossier_sortie(file_path):
    """
    Crée un dossier basé sur le nom du fichier (sans extension) pour enregistrer les résultats,
    avec un suffixe unique date/heure pour éviter d'écraser des dossiers existants.
    """
    # Nom de base du dossier
    base_name = os.path.splitext(os.path.basename(file_path))[0]

    # Suffixe unique date/heure
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")

    # Nom final du dossier
    dossier_sortie = f"{base_name}_{timestamp}"

    # Crée le dossier si nécessaire
    if not os.path.isdir(dossier_sortie):
        os.mkdir(dossier_sortie)

    return dossier_sortie

# -------------------- Découpage en sections --------------------
def decouper_sections(A_p, profile_mode, z_step, z_section=None, glissant=True, debug_max=10, tolerance_ratio=0.01):
    """
    Découpe le spectre en sections selon la profondeur.

    Args:
        A_p : np.ndarray structuré, provenant du CSV
        profile_mode : 0 = global, 1 = profil par tranches
        z_step : pas de déplacement entre sections
        z_section : largeur de chaque section (utilisée seulement si glissant=True)
        glissant : bool, True = découpe glissante, False = découpe normale
        debug_max : int, nombre maximum de tranches à afficher pour debug
        tolerance_ratio : float, tolérance pour le dépassement de la dernière section (fraction de z_section ou z_step)

    Returns:
        sections : liste de np.ndarray pour chaque tranche
        nb_sections : nombre total de sections
    """
    if profile_mode != 1:
        return [A_p], 1

    # Colonne de profondeur
    possibles_z = ['Position_2', 'Znm']
    col_z = next((col for col in possibles_z if col in A_p.dtype.names), None)
    if col_z is None:
        raise ValueError(f"Aucune colonne de profondeur trouvée. Colonnes : {A_p.dtype.names}")

    z = A_p[col_z]
    z_min, z_max = z.min(), z.max()
    sections = []

    if glissant:
        if z_section is None:
            raise ValueError("En mode glissant, z_section (largeur de section) doit être fourni.")
        if z_step > z_section:
            print(f"⚠️ Attention : z_step ({z_step}) > z_section ({z_section}) → certaines sections seront sautées !")
    
        start = z_min
        tolerance = tolerance_ratio * z_section
        i = 0
    
        while True:
            dépassement = (start + z_section) - z_max
    
            # Cas 1 : dépassement léger → on garde la section
            if 0 < dépassement <= tolerance:
                print(f" Section {i+1} dépasse légèrement z_max ({z_max:.6f}) de {dépassement:.6f} mais reste dans la tolérance ({tolerance:.6f}).")
                end = z_max
    
            # Cas 2 : dépassement trop grand → on arrête le découpage
            elif dépassement > tolerance:
                print(f"⚠️ Section {i+1} dépasse z_max ({z_max:.6f}) de {dépassement:.6f} > tolérance ({tolerance:.6f}). Découpage arrêté.")
                break
    
            # Cas normal
            else:
                end = start + z_section
    
            # Construction de la section
            mask = (z >= start) & (z <= end)
            tranche = A_p[mask]
            if len(tranche) > 0:
                sections.append(tranche)
                vrai_start = z[mask].min()
                vrai_end = z[mask].max()
                print(f"Section {i+1}: vrai start={vrai_start:.6f}, vrai end={vrai_end:.6f}, taille={len(tranche)}")
            else:
                print(f"⚠️ Section {i+1} vide : start={start:.6f}, end={end:.6f}")
    
            # Avance à la section suivante
            start += z_step
            i += 1
    
            # Si la dernière section a atteint z_max, on sort proprement
            if end >= z_max:
                break

    else:
        # Mode non glissant
        if z_step > (z_max - z_min):
            print(f"⚠️ Attention : z_step ({z_step}) est plus grand que le cylindre total ({z_max - z_min}) → aucune section ne sera créée !")
        start = z_min
        tolerance = tolerance_ratio * z_step
        i = 0
        while start < z_max:
            end = start + z_step
            dépassement = end - z_max
            # Cas où on dépasse légèrement z_max
            if dépassement > 0 and dépassement <= tolerance:
                print(f" Section {i+1} dépasse légèrement z_max ({z_max:.6f}) de {dépassement:.6f} mais reste dans la tolérance ({tolerance:.6f}).")
                end = z_max  # on ajuste la fin pour ne pas dépasser
            # Cas où on dépasse trop → on arrête
            elif dépassement > tolerance:
                print(f"⚠  Section {i+1} dépasse z_max ({z_max:.6f}) de {dépassement:.6f} > tolérance ({tolerance:.6f}). Découpage arrêté.")
                break
            mask = (z >= start) & (z <= end)  # on inclut le point final exact
            tranche = A_p[mask]
            if len(tranche) > 0:
                sections.append(tranche)
                if i < debug_max:
                    print(f"Section {i+1}: vrai start={z[mask].min():.6f}, vrai end={z[mask].max():.6f}, taille={len(tranche)}")
            else:
                print(f"⚠️ Section {i+1} vide : start={start:.3f}, end={end:.3f}")
            start += z_step
            i += 1


    nb_sections = len(sections)
    return sections, nb_sections

# -------------------- Lecture du fichier de pics --------------------
def lire_peaks(fichier):
    """
    Lit un CSV avec en-tête et crée une liste de Peak avec tous les attributs.
    Version optimisée : utilise pandas pour charger toutes les données d'un coup.
    """
    try:
        # Lecture du CSV avec Pandas (très rapide)
        df = pd.read_csv(fichier, dtype=str).fillna("")

        # Conversion des colonnes numériques connues
        colonnes_float = ["start", "end", "largeur_pic", "ab_th", "ab_calc_m1", "ab_calc_m2"]
        colonnes_int = ["charge", "n_ions_m1", "n_ions_true", "n_ions_m2", "fit_peak_m2"]

        for col in colonnes_float:
            if col in df.columns:
                df[col] = pd.to_numeric(df[col], errors="coerce").fillna(0.0)

        for col in colonnes_int:
            if col in df.columns:
                df[col] = pd.to_numeric(df[col], errors="coerce").fillna(0).astype(int)

        # Création des objets Peak avec list comprehension (plus rapide qu'une boucle classique)
        M = [
            Peak(
                isotope=row.get("isotope", ""),
                start=row.get("start", 0.0),
                end=row.get("end", 0.0),
                elt1=row.get("elt1", ""),
                elt2=row.get("elt2", ""),
                elt3=row.get("elt3", ""),
                elt4=row.get("elt4", ""),
                elt5=row.get("elt5", ""),
                elt6=row.get("elt6", ""),
                charge=row.get("charge", 0),
                n_ions_m1=row.get("n_ions_m1", 0),
                n_ions_true=row.get("n_ions_true", 0),
                fit_peak_m2=row.get("fit_peak_m2", 0),
                largeur_pic=row.get("largeur_pic", 0.0),
                ab_th=row.get("ab_th", 0.0),
                ab_calc_m1=row.get("ab_calc_m1", 0.0),
                n_ions_m2=row.get("n_ions_m2", 0),
                ab_calc_m2=row.get("ab_calc_m2", 0.0),
                name_spe=row.get("name_spe", ""),
                name_pea=row.get("name_pea", "")
            )
            for _, row in df.iterrows()
        ]

        return M

    except Exception as e:
        print(f"❌ Erreur lors de la lecture du fichier {fichier} : {e}")
        return []

# -------------------- Création des vecteurs C --------------------
def creer_vecteurs_C(list_el, list_spe_uniq_total, nb_sections):
    """
    Initialise les vecteurs C (profils et incrémentaux) 
    pour les éléments et les espèces uniques.

    Args:
        list_el (list): liste des éléments chimiques (str)
        list_spe_uniq_total (list): liste des espèces uniques (str)
        nb_sections (int): nombre de sections (tranches)

    Returns:
        dict: dictionnaire contenant les vecteurs C
              {
                "C_profile": ...,
                "C_inc_profile": ...,
                "C_profile_ions": ...,
                "C_inc_profile_ions": ...
              }
    """
    n_el = len(list_el)
    n_spe = len(list_spe_uniq_total)

    return {
        "C_profile": np.zeros((n_el, nb_sections)),
        "C_inc_profile": np.zeros((n_el, nb_sections)),
        "C_profile_ions": np.zeros((n_spe, nb_sections)),
        "C_inc_profile_ions": np.zeros((n_spe, nb_sections)),
     }


def enregistrer_profil(dossier, X_plot, list_el, list_spe_uniq_total,
                       C_profile, C_inc_profile, C_profile_ions, C_inc_profile_ions):
    """
    Enregistre les profils atomiques et ioniques dans un fichier CSV.

    Args:
        dossier (str): dossier de sortie
        X_plot (array-like): positions/z pour chaque section
        list_el (list): liste des éléments chimiques
        list_spe_uniq_total (list): liste des espèces uniques
        C_profile (np.ndarray): matrice concentrations atomiques
        C_inc_profile (np.ndarray): matrice erreurs atomiques
        C_profile_ions (np.ndarray): matrice concentrations ioniques
        C_inc_profile_ions (np.ndarray): matrice erreurs ioniques
    """
    # Vérifications pour éviter les vecteurs vides
    if len(list_el) == 0 and len(list_spe_uniq_total) == 0:
        print("⚠️ Aucune donnée à enregistrer (list_el et list_spe_uniq_total sont vides)")
        return
    
    os.makedirs(dossier, exist_ok=True)
    fichier_csv = os.path.join(dossier, os.path.basename(dossier) + "_profile.csv")

    n_points = len(X_plot)
    
    for j in range(n_points):
        d_profile = {}
        d_profile["X"] = X_plot[j]
        
        # Profils atomiques
        for k, el in enumerate(list_el):
            if C_profile.size > 0:
                d_profile[el] = C_profile[k, j]
                d_profile[el + "_inc"] = C_inc_profile[k, j]
        
        # Profils ioniques
        for l, es in enumerate(list_spe_uniq_total):
            if C_profile_ions.size > 0:
                d_profile[es + "_ion"] = C_profile_ions[l, j]
                d_profile[es + "_ion_inc"] = C_inc_profile_ions[l, j]

        # Écriture CSV (en mode append après la première ligne)
        df = pd.DataFrame(data=d_profile, index=[0])
        if j == 0:
            df.to_csv(fichier_csv, sep=';', index=False)
        else:
            df.to_csv(fichier_csv, sep=';', index=False, mode='a', header=False)
            
            
def save_config(dossier_sortie: str, nom_fichier: str):
    fichier_source = "config.csv"
    if not os.path.exists(fichier_source):
        print(f"❌ Fichier source '{fichier_source}' introuvable.")
        return

    os.makedirs(dossier_sortie, exist_ok=True)
    
    # Ajout du préfixe 'config_' au nom du fichier
    fichier_destination = os.path.join(dossier_sortie, f"config_{nom_fichier}")

    try:
        shutil.copyfile(fichier_source, fichier_destination)
        print(f"✅ Fichier copié vers : {fichier_destination}")
    except Exception as e:
        print(f"❌ Erreur lors de la copie : {e}")            