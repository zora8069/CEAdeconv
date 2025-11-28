import matplotlib.pyplot as plt
import numpy as np
import os
from matplotlib import cm

def afficher_pics_et_barres(
    M, Z, Y, list_spe_uniq, H_x, H_substracted,
    dossier_sauvegarde, nom_fichier="combined.png"
):
    """
    Trace et sauvegarde le graphique d’un groupe isotopique après déconvolution.
    """

    os.makedirs(dossier_sauvegarde, exist_ok=True)

    # Empêche les valeurs négatives
    Z = np.maximum(Z, 0)
    Y = np.maximum(Y, 0)

    # === Style global moderne ===
    plt.style.use("seaborn-v0_8-whitegrid")
    plt.rcParams.update({
        "axes.titlesize": 12,
        "axes.labelsize": 10,
        "legend.fontsize": 8,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "font.family": "DejaVu Sans",
        "axes.edgecolor": "#666666",
        "axes.linewidth": 1.0
    })

    # === Création figure ===
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 5))
    fig.patch.set_facecolor("#fafafa")

    # === Couleurs harmonieuses ===
    cmap = cm.get_cmap("tab10", len(list_spe_uniq))

    # === Histogramme isotopique empilé ===
    n_points = len(Y)
    bottom = np.zeros_like(Z)
    x_vals = np.linspace(0, n_points - 1, num=n_points)

    for q, specie in enumerate(list_spe_uniq):
        ax1.bar(
            x_vals,
            Z[q, :],
            label=specie,
            bottom=bottom[q, :],
            color=cmap(q),
            edgecolor="white",
            linewidth=0.3,
            alpha=0.9
        )
        if q < len(list_spe_uniq) - 1:
            bottom[q + 1, :] = bottom[q, :] + Z[q, :]

    # Contour noir du signal total (⚠️ très important, conservé)
    ax1.bar(
        np.linspace(0, len(Z[0, :]) - 1, num=len(Z[0, :])) ,
        Y,
        color=(0, 0, 0, 0),   # transparent
        edgecolor='black',
        linewidth=1.0
    )

    ax1.set_xlabel("Index (points)")
    ax1.set_ylabel("Intensité")
    ax1.set_title("Déconvolution isotopique", pad=10, weight="bold")
    ax1.legend(
        loc="upper right",
        frameon=True,
        facecolor="white",
        edgecolor="#cccccc"
    )

    # === Tracé du spectre corrigé ===
    ax2.plot(H_x, H_substracted, color="#e63946", linewidth=1.2, label="Spectre corrigé")

    # Traits verticaux pour les pics du groupe
    for j in M:
        ax2.axvline(x=j.start, color="#444444", linestyle="--", linewidth=0.8)
        ax2.axvline(x=j.end, color="#444444", linestyle="--", linewidth=0.8)

    ax2.set_yscale('log')
    ax2.set(
        xlim=(M[0].start - 1, M[-1].end + 1),
        ylim=(0.1, 1.2 * np.max(H_substracted[(H_x > M[0].start - 1) & (H_x < M[-1].end + 1)]))
    )
    ax2.set_title("Spectre corrigé (échelle log)", pad=10, weight="bold")
    ax2.set_xlabel("m/z")
    ax2.set_ylabel("Intensité (log)")
    ax2.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#cccccc")

    # === Ajustement & sauvegarde ===
    plt.tight_layout(pad=2.0)
    chemin_complet = os.path.join(dossier_sauvegarde, nom_fichier)
    fig.savefig(chemin_complet, dpi=300, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)

    print(f"✅ Image enregistrée : {chemin_complet}")
    

    
# =====================================================
#   1️⃣  PROFILS ATOMIQUES
# =====================================================
def afficher_profils_atomiques(
    dossier_sortie,
    list_el,
    X_plot,
    C_profile,
    C_inc_profile,
    tracer_majoritaire,
    tracer_minoritaire,
    ylim_majoritaire,
    ylim_minoritaire,
    palette_atomique
):
    """Affiche et sauvegarde les profils de concentrations atomiques."""

    cmap = plt.get_cmap(palette_atomique, len(list_el))
    colors = [cmap(i) for i in range(len(list_el))]

    # --- Majoritaires ---
    if tracer_majoritaire:
        fig, ax = plt.subplots()
        for k in range(len(list_el)):
            ax.plot(X_plot, 100 * C_profile[k, :], label=list_el[k], color=colors[k])
            ax.fill_between(X_plot,
                            100 * (C_profile[k, :] - C_inc_profile[k, :]),
                            100 * (C_profile[k, :] + C_inc_profile[k, :]),
                            alpha=0.3, color=colors[k])
        ax.set(ylim=ylim_majoritaire)
        plt.xlabel('Position (nm)')
        plt.ylabel('Concentration (at.%)')
        plt.legend()
        plt.tight_layout()
        fig.savefig(os.path.join(dossier_sortie, "Concentrations_atomiques_majoritaires.png"), dpi=300)

    # --- Minoritaires ---
    if tracer_minoritaire:
        fig, ax = plt.subplots()
        for k in range(len(list_el)):
            ax.plot(X_plot, 100 * C_profile[k, :], label=list_el[k], color=colors[k])
            ax.fill_between(X_plot,
                            100 * (C_profile[k, :] - C_inc_profile[k, :]),
                            100 * (C_profile[k, :] + C_inc_profile[k, :]),
                            alpha=0.3, color=colors[k])
        ax.set(ylim=ylim_minoritaire)
        plt.xlabel('Position (nm)')
        plt.ylabel('Concentration (at.%)')
        plt.legend()
        plt.tight_layout()
        fig.savefig(os.path.join(dossier_sortie, "Concentrations_atomiques_minoritaires.png"), dpi=300)


# =====================================================
#   2️⃣  PROFILS IONIQUES
# =====================================================
def afficher_profils_ioniques(
    dossier_sortie,
    list_spe_uniq_total,
    X_plot,
    C_profile_ions,
    C_inc_profile_ions,
    tracer_majoritaire,
    tracer_minoritaire,
    ylim_majoritaire,
    ylim_minoritaire,
    palette_ionique
):
    """Affiche et sauvegarde les profils de concentrations ioniques."""

    cmap = plt.get_cmap(palette_ionique, len(list_spe_uniq_total))
    colors = [cmap(i) for i in range(len(list_spe_uniq_total))]

    # --- Majoritaires ---
    if tracer_majoritaire:
        fig, ax = plt.subplots()
        for k in range(len(list_spe_uniq_total)):
            ax.plot(X_plot, 100 * C_profile_ions[k, :], label=list_spe_uniq_total[k], color=colors[k])
            ax.fill_between(X_plot,
                            100 * (C_profile_ions[k, :] - C_inc_profile_ions[k, :]),
                            100 * (C_profile_ions[k, :] + C_inc_profile_ions[k, :]),
                            alpha=0.3, color=colors[k])
        ax.set(ylim=ylim_majoritaire)
        plt.xlabel('Position (nm)')
        plt.ylabel('Concentration ionique (%)')
        plt.legend(fontsize=8)
        plt.tight_layout()
        fig.savefig(os.path.join(dossier_sortie, "Concentrations_ioniques_majoritaires.png"), dpi=300)

    # --- Minoritaires ---
    if tracer_minoritaire:
        fig, ax = plt.subplots()
        for k in range(len(list_spe_uniq_total)):
            ax.plot(X_plot, 100 * C_profile_ions[k, :], label=list_spe_uniq_total[k], color=colors[k])
            ax.fill_between(X_plot,
                            100 * (C_profile_ions[k, :] - C_inc_profile_ions[k, :]),
                            100 * (C_profile_ions[k, :] + C_inc_profile_ions[k, :]),
                            alpha=0.3, color=colors[k])
        ax.set(ylim=ylim_minoritaire)
        plt.xlabel('Position (nm)')
        plt.ylabel('Concentration ionique (%)')
        plt.legend(fontsize=8)
        plt.tight_layout()
        fig.savefig(os.path.join(dossier_sortie, "Concentrations_ioniques_minoritaires.png"), dpi=300)


# =====================================================
#   3️⃣  PROFILS DE RATIOS
# =====================================================
def afficher_profils_ratios(
    dossier_sortie,
    list_el,
    X_plot,
    C_profile,
    C_inc_profile,
    tracer_majoritaire,
    tracer_minoritaire,
    ylim_majoritaire,
    ylim_minoritaire,
    palette_ratio
):
    """Affiche et sauvegarde les profils de ratios atomiques."""

    ref_el = list_el[0]
    cmap = plt.get_cmap(palette_ratio, len(list_el))
    colors = [cmap(i) for i in range(len(list_el))]

    # --- Ratios majoritaires ---
    if tracer_majoritaire:
        fig, ax = plt.subplots()
        for k in range(len(list_el) - 1):
            ratio = C_profile[k + 1, :] / C_profile[0, :]
            inc = C_inc_profile[k + 1, :] / C_profile[0, :]
            ax.plot(X_plot, ratio, label=list_el[k + 1], color=colors[k])
            ax.fill_between(X_plot, ratio - inc, ratio + inc, alpha=0.3, color=colors[k])
        ax.set(ylim=ylim_majoritaire)
        plt.xlabel('Position (nm)')
        plt.ylabel(f'Ratio espèce/{ref_el}')
        plt.legend()
        plt.tight_layout()
        fig.savefig(os.path.join(dossier_sortie, "Ratios_majoritaires.png"), dpi=300)

    # --- Ratios minoritaires ---
    if tracer_minoritaire:
        fig, ax = plt.subplots()
        for k in range(len(list_el) - 1):
            ratio = C_profile[k + 1, :] / C_profile[0, :]
            inc = C_inc_profile[k + 1, :] / C_profile[0, :]
            ax.plot(X_plot, ratio, label=list_el[k + 1], color=colors[k])
            ax.fill_between(X_plot, ratio - inc, ratio + inc, alpha=0.3, color=colors[k])
        ax.set(ylim=ylim_minoritaire)
        plt.xlabel('Position (nm)')
        plt.ylabel(f'Ratio espèce/{ref_el}')
        plt.legend()
        plt.tight_layout()
        fig.savefig(os.path.join(dossier_sortie, "Ratios_minoritaires.png"), dpi=300)


# =====================================================
#   4️⃣  DENSITÉ ATOMIQUE / IONIQUE PAR SECTION
# =====================================================
def afficher_densite_atomique(
        dossier_sortie,
        X_plot,
        nb_ions_sections,
        tailles_sections,
        tracer_densite_ionique,
        nom_fichier="densite_atomique.png",
        couleur="#2a9d8f",
        alpha=0.8,
        ylim=None
):
    """
    Affiche et sauvegarde la densité atomique/ionique par section.

    Parameters:
    - dossier_sortie : dossier où sauvegarder l'image
    - X_plot : positions des sections (liste ou array)
    - nb_ions_sections : liste ou array du nombre d'ions par section
    - tailles_sections : liste ou array de la taille de chaque section
    - tracer_densite : bool, si True affiche le graphique
    - nom_fichier : nom du fichier image
    - couleur : couleur du graphique
    - alpha : transparence de la courbe
    - ylim : limites en ordonnée
    """

    if not tracer_densite_ionique:
        return

    plt.style.use("seaborn-v0_8-whitegrid")

    # Calcul de la densité section par section
    densite = [nb_ions_sections[i] / tailles_sections[i] for i in range(len(nb_ions_sections))]

    fig, ax = plt.subplots(figsize=(8, 4))
    ax.plot(X_plot, densite, color=couleur, linewidth=1.5, alpha=alpha, label="Densité atomique/ionique")
    ax.set_xlabel("Position (nm)")
    ax.set_ylabel("Densité (ions / unité de section)")
    ax.set_title("Profil de densité atomique/ionique")
    if ylim is not None:
        ax.set_ylim(ylim)
    ax.legend()
    plt.tight_layout()
    fig.savefig(f"{dossier_sortie}/{nom_fichier}", dpi=300)
    plt.close(fig)

def afficher_ratio_peaks(
    dossier_sortie: str,
    X_plot: np.ndarray,
    tracer_ratio_peaks,
    nb_ions_peak1: np.ndarray,
    nb_ions_peak2: np.ndarray,
    nom_fichier: str = "Ratio_peaks.png",
    couleur: str = "purple"
):
    """
    Affiche et sauvegarde le profil du ratio entre deux peaks sur toutes les sections.

    Parameters:
    - dossier_sortie : dossier où sauvegarder l'image
    - X_plot : positions des sections (array ou liste)
    - nb_ions_peak1 : nombre d'ions du peak 1 par section
    - nb_ions_peak2 : nombre d'ions du peak 2 par section
    - nom_fichier : nom du fichier image
    - couleur : couleur de la courbe
    """
    if not tracer_ratio_peaks:
        return

    # Vérification pour éviter division par zéro
    nb_ions_peak2_safe = np.where(nb_ions_peak2 == 0, np.nan, nb_ions_peak2)
    ratios = nb_ions_peak1 / nb_ions_peak2_safe

    # Tracé
    plt.style.use("seaborn-v0_8-whitegrid")
    plt.figure(figsize=(8, 4))
    plt.plot(X_plot, ratios, marker='o', linestyle='-', color=couleur)
    plt.xlabel("Position (nm)")
    plt.ylabel("Ratio Peak1 / Peak2")
    plt.title("Profil du ratio ions Peak1 / Peak2 par section")
    plt.grid(True)
    plt.tight_layout()

    # Création du dossier si inexistant
    os.makedirs(dossier_sortie, exist_ok=True)
    chemin_complet = os.path.join(dossier_sortie, nom_fichier)
    plt.savefig(chemin_complet, dpi=300)
    plt.close()

    print(f"✅ Graphique du ratio charge enregistré dans {chemin_complet}")


def afficher_ratio_concentration(dossier_sortie, ion1, ion2, tracer_ratio_concentration, list_el, C_profile, X_plot):
    """
    Calcule et trace le ratio des concentrations de deux ions donnés (insensible à la casse).
    Affiche de nombreux logs pour debug.
    """
    print("\n========== Début affichage ratio concentration ==========")

    if not tracer_ratio_concentration:
        print("⚠️ tracer_ratio_concentration est False → sortie de la fonction")
        return

    print(f"🔹 Ion 1 demandé : {ion1}")
    print(f"🔹 Ion 2 demandé : {ion2}")

    # Normalisation des noms
    ion1_norm = ion1.strip().lower() if ion1 else None
    ion2_norm = ion2.strip().lower() if ion2 else None
    list_el_norm = [el.strip().lower() for el in list_el]

    print(f"🔹 Ion1 normalisé : {ion1_norm}")
    print(f"🔹 Ion2 normalisé : {ion2_norm}")
    print(f"🔹 Liste des ions normalisée : {list_el_norm}")

    # Vérification des ions
    if ion1_norm not in list_el_norm or ion2_norm not in list_el_norm:
        print(f"❌ Ion(s) non trouvé(s) dans list_el : {ion1}, {ion2}")
        print(f"🔹 Ions disponibles : {', '.join(list_el)}")
        return

    # Indices
    idx1 = list_el_norm.index(ion1_norm)
    idx2 = list_el_norm.index(ion2_norm)
    print(f"🔹 Indices trouvés : idx1={idx1}, idx2={idx2}")

    # Extraction des concentrations
    conc1 = np.array(C_profile[idx1, :], dtype=float)
    conc2 = np.array(C_profile[idx2, :], dtype=float)
    print(f"🔹 Concentrations ion1 : {conc1}")
    print(f"🔹 Concentrations ion2 : {conc2}")

    # Calcul du ratio avec protection contre la division par zéro
    with np.errstate(divide='ignore', invalid='ignore'):
        ratios = np.where(conc2 != 0, conc1 / conc2, np.nan)
    print(f"🔹 Ratios calculés : {ratios}")

    # Vérification si tous les ratios sont NaN
    if np.all(np.isnan(ratios)):
        print("⚠️ Tous les ratios sont NaN → rien à tracer")
        return

    # --- Tracé ---
    plt.figure(figsize=(8, 4))
    plt.plot(X_plot, ratios, marker='o', linestyle='-', color='purple')
    plt.xlabel("Position (nm)")
    plt.ylabel(f"Ratio {list_el[idx1]} / {list_el[idx2]}")
    plt.title(f"Profil du ratio {list_el[idx1]} / {list_el[idx2]} par section")
    plt.grid(True)
    plt.tight_layout()

    # Sauvegarde
    nom_fichier = f"Ratio_{list_el[idx1].replace('+', 'p')}_{list_el[idx2].replace('+', 'p')}.png"
    chemin_fichier = os.path.join(dossier_sortie, nom_fichier)
    plt.savefig(chemin_fichier, dpi=300)
    plt.close()
    print(f"✅ Graphique enregistré dans : {chemin_fichier}")

    print("========== Fin affichage ratio concentration ==========")
