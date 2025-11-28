import warnings
import numpy as np
import user_inputs
import athena
import remplissage
import histogramme
import deconvolution_matrix as deconv
from calcul_concentrations import compute_composition
import plot
import time

warnings.filterwarnings("ignore", category=RuntimeWarning)

# ==========================================================
# 1️⃣ CONFIGURATION INITIALE
# ==========================================================
print("\n========== INITIALISATION ==========")
config = user_inputs.lire_config() 
file = config.get("file")
print(f"📁 Fichier chargé : {file}")

# ==========================================================
# 2️⃣ LECTURE DU FICHIER CSV ET CRÉATION DU DOSSIER DE SORTIE
# ==========================================================
print("\n========== LECTURE DU FICHIER ==========")
A_p = athena.lire_csv(file)
print(f"✅ {len(A_p)} lignes importées")

dossier_sortie = athena.creer_dossier_sortie(file)
print(f"📂 Dossier de sortie : {dossier_sortie}")

# ==========================================================
# 3️⃣ COMPTAGE DES IONS
# ==========================================================
print("\n========== COMPTAGE DES IONS ==========")
nb_ions = athena.compter_ions(A_p)
print(f"✅ {nb_ions} ions détectés")

# ==========================================================
# 5️⃣ DÉCOUPAGE EN SECTIONS
# ==========================================================
print("\n========== DÉCOUPAGE EN SECTIONS ==========")
sections, nb_sections = athena.decouper_sections(
    A_p,
    config.get("profile_mode"),
    config.get("z_step"),
    config.get("z_section"),
    glissant=True,
    tolerance_ratio=0.01
)
print(f"✅ {nb_sections} section(s) créées")

# ==========================================================
# 6️⃣ CHARGEMENT DES PEAKS ET EXTRACTION DES ESPÈCES UNIQUES
# ==========================================================
print("\n========== LECTURE DES PEAKS ==========")
M = remplissage.remplir_noms(athena.lire_peaks(config.get("fichier_peaks")))
print(f"✅ {len(M)} peaks chargés")
list_spe_uniq_total = remplissage.extraire_especes_uniques(M)
print(f"✅ {len(list_spe_uniq_total)} espèces uniques identifiées")

# ==========================================================
# 8️⃣ INITIALISATION DES VECTEURS DE CONCENTRATION
# ==========================================================
print("\n========== CRÉATION DES VECTEURS ==========")
list_el = config.get("list_el", [])
vecteurs_C = athena.creer_vecteurs_C(list_el, list_spe_uniq_total, nb_sections)

nb_ions_sections = []
tailles_sections = []


# ==========================================================
# Paramètres des peaks pour le ratio depuis config
# ==========================================================
peak1_range = config.get("peak1_range")  # par ex. [start1, end1]
peak2_range = config.get("peak2_range")  # par ex. [start2, end2]

# Trouver les indices correspondants dans M
idx_peak1 = next(i for i, p in enumerate(M) if p.start == peak1_range[0] and p.end == peak1_range[1])
idx_peak2 = next(i for i, p in enumerate(M) if p.start == peak2_range[0] and p.end == peak2_range[1])

# Initialisation du stockage des ions uniquement pour les peaks d’intérêt
nb_ions_peak1 = np.zeros(nb_sections)
nb_ions_peak2 = np.zeros(nb_sections)


# ==========================================================
# 🔟 TRAITEMENT SECTION PAR SECTION
# ==========================================================
print("\n========== TRAITEMENT DES SECTIONS ==========")
for idx_section, section in enumerate(sections):
    print(f"\n——— SECTION {idx_section + 1}/{nb_sections} ———")



    # -------------------- Histogramme principal --------------------
    print("Calcul de l'histogramme .....")
    histo = histogramme.calculer_histogramme_section(section, nb_bin=config.get("nb_bin"))
    H_y, H_x = histo["H_y"], histo["H_x"]
    # Taille de la section
    tailles_sections.append(H_x[-1] - H_x[0])

    # -------------------- Gestion du bruit de fond --------------------
    n_back, back_fit = None, None
    if config.get("bruit_fond"):
        range_back = config.get("range_back")
        n_back = histogramme.calculer_bruit_fond(H_y, H_x, range_back)
        X_trace, back_fit = histogramme.fit_bruit(n_back,config.get("fit_lineaire"), config.get("nb_bin", 200), 200)
        H_sub = histogramme.soustraire_bruit(H_y, back_fit)
    else:
        H_sub = H_y

    # -------------------- Lissage du signal --------------------
    H_sub = histogramme.smoothing(H_sub, H_x, smoothing_op=config.get("smoothing_op"))

    # -------------------- Comptage des ions --------------------
    nb_ions_section = deconv.count_ions_in_peaks(M, H_x, H_sub)

    # Stocker le nombre d’ions uniquement pour les deux peaks
    nb_ions_peak1[idx_section] = M[idx_peak1].n_ions_m1
    nb_ions_peak2[idx_section] = M[idx_peak2].n_ions_m1

    # -------------------- Tracé et sauvegarde --------------------
    histogramme.afficher_histogramme( H_y, H_x, n_back, back_fit, dossier_sortie, idx_section)

    # -------------------- Déconvolution isotopique --------------------
    M_final, r_squared_major, infos_plot = deconv.deconvolve_total(M, config.get("groupes_ignores_M"))

    # -------------------- Calcul des concentrations --------------------
    conc_el, sigma_el, conc_spe, sigma_spe = compute_composition(M_final, list_el, list_spe_uniq_total)
    print(f"Nombre total d’ions dans la section {idx_section + 1} : {nb_ions_section}")

    # -------------------- Passage éventuel à M_alt --------------------
    element = config.get("elementPassageM_alt")
    concMaxElem = config.get("concentationElem")
    seuilErrDeconv = config.get("seuilErrDeconv")
    conc_value = conc_el[list_el.index(element)] if element in list_el else 0

    if r_squared_major < float(seuilErrDeconv) and float(conc_value) > float(concMaxElem):
        print(f"⚠️ R²={r_squared_major:.2f}, {element}={conc_value*100:.1f}% → passage à M_alt")
        M_alt = remplissage.remplir_noms(athena.lire_peaks(config.get("fichier_peaks_alt")))
        nb_ions_section = deconv.count_ions_in_peaks(M_alt, H_x, H_sub)
        M_final, r_squared_list_alt, infos_plot = deconv.deconvolve_total(M_alt, config.get("groupes_ignores_M_alt"))
        conc_el, sigma_el, conc_spe, sigma_spe = compute_composition(M_final, list_el, list_spe_uniq_total)

    nb_ions_sections.append(nb_ions_section)

    # -------------------- Mise à jour des vecteurs --------------------
    vecteurs_C["C_profile"][:, idx_section] = conc_el
    vecteurs_C["C_inc_profile"][:, idx_section] = sigma_el
    vecteurs_C["C_profile_ions"][:, idx_section] = conc_spe
    vecteurs_C["C_inc_profile_ions"][:, idx_section] = sigma_spe

    # -------------------- Visualisation des groupes isotopiques --------------------
    if config.get("tracer_deconvolution"):
        for info in infos_plot:
            plot.afficher_pics_et_barres(
                M=info["M_groupe"],
                Z=info["Z"],
                Y=info["Y"],
                list_spe_uniq=info["list_spe_unique"],
                H_x=H_x,
                H_substracted=H_sub,
                dossier_sauvegarde=dossier_sortie,
                nom_fichier=f"section_{idx_section + 1}_iso_{info['isotope']}.png"
            )


# ==========================================================
# 11️⃣ ENREGISTREMENT DE LA CONFIGURATION
# ==========================================================
athena.save_config(dossier_sortie, file)

# ==========================================================
# 12️⃣ ENREGISTREMENT ET AFFICHAGE DU PROFIL FINAL
# ==========================================================
if config.get("profile_mode") == 1:
    print("\n========== ENREGISTREMENT DU PROFIL ==========")

    # Axe spatial pour le profil
    X_plot = np.linspace(
        0,
        config.get("z_section") * nb_sections,
        num=nb_sections
    )

    # Sauvegarde des résultats
    athena.enregistrer_profil(
        dossier=dossier_sortie,
        X_plot=X_plot,
        list_el=list_el,
        list_spe_uniq_total=list_spe_uniq_total,
        C_profile=vecteurs_C["C_profile"],
        C_inc_profile=vecteurs_C["C_inc_profile"],
        C_profile_ions=vecteurs_C["C_profile_ions"],
        C_inc_profile_ions=vecteurs_C["C_inc_profile_ions"]
    )

    # — Affichage des profils —
    print("\n========== AFFICHAGE DES PROFILS ==========")
    C_profile = vecteurs_C["C_profile"]
    C_inc_profile = vecteurs_C["C_inc_profile"]
    C_profile_ions = vecteurs_C["C_profile_ions"]
    C_inc_profile_ions = vecteurs_C["C_inc_profile_ions"]

    plot.afficher_profils_atomiques(
        dossier_sortie=dossier_sortie,
        list_el=list_el,
        X_plot=X_plot,
        C_profile=C_profile,
        C_inc_profile=C_inc_profile,
        tracer_majoritaire=config["tracer_atomique_majoritaire"],
        tracer_minoritaire=config["tracer_atomique_minoritaire"],
        ylim_majoritaire=config["ylim_atomique_majoritaire"],
        ylim_minoritaire=config["ylim_atomique_minoritaire"],
        palette_atomique=config["palette_atomique"]
    )

    plot.afficher_profils_ioniques(
        dossier_sortie=dossier_sortie,
        list_spe_uniq_total=list_spe_uniq_total,
        X_plot=X_plot,
        C_profile_ions=C_profile_ions,
        C_inc_profile_ions=C_inc_profile_ions,
        tracer_majoritaire=config["tracer_ionique_majoritaire"],
        tracer_minoritaire=config["tracer_ionique_minoritaire"],
        ylim_majoritaire=config["ylim_ionique_majoritaire"],
        ylim_minoritaire=config["ylim_ionique_minoritaire"],
        palette_ionique=config["palette_ionique"]
    )

    plot.afficher_profils_ratios(
        dossier_sortie=dossier_sortie,
        list_el=list_el,
        X_plot=X_plot,
        C_profile=C_profile,
        C_inc_profile=C_inc_profile,
        tracer_majoritaire=config["tracer_ratios_majoritaires"],
        tracer_minoritaire=config["tracer_ratios_minoritaires"],
        ylim_majoritaire=config["ylim_ratio_majoritaire"],
        ylim_minoritaire=config["ylim_ratio_minoritaire"],
        palette_ratio=config["palette_ratio"]
    )

    plot.afficher_densite_atomique(
        dossier_sortie=dossier_sortie,
        X_plot=X_plot,  # positions des sections
        nb_ions_sections=nb_ions_sections,  # tableau des nb d'ions par section
        tailles_sections=tailles_sections,  # tableau des tailles de sections
        tracer_densite_ionique=config["tracer_densite_ionique"],
        nom_fichier="densite_atomique.png",
        couleur="#e76f51",
        alpha=0.9,
        ylim=(0, max([n / t for n, t in zip(nb_ions_sections, tailles_sections)]) * 1.1)
    )

    plot.afficher_ratio_peaks(
        dossier_sortie=dossier_sortie,
        X_plot=X_plot,
        tracer_ratio_peaks=config["tracer_ratio_peaks"],
        nb_ions_peak1=nb_ions_peak1,
        nb_ions_peak2=nb_ions_peak2
    )

    plot.afficher_ratio_concentration(
        dossier_sortie=dossier_sortie,
        ion1=config.get("ratio_ion1"),
        ion2=config.get("ratio_ion2"),
        tracer_ratio_concentration=config["tracer_ratio_concentration"],
        list_el=list_el + list_spe_uniq_total,
        C_profile=np.concatenate((vecteurs_C["C_profile"], vecteurs_C["C_profile_ions"]),axis=0) ,
        X_plot=X_plot
        )



print("\n✅ Pipeline terminé avec succès !")
