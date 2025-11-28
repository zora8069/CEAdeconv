import csv

# -------------------- Explication des paramètres --------------------

# file : Chemin vers le fichier CSV généré à partir d'un fichier APT.
#        → Doit impérativement se terminer par ".csv"
#        Format : "mes_donnees.csv"
file = "karim.CSV"

# list_el : Liste Python des éléments chimiques à traiter.
#           → Chaque élément entre guillemets et séparé par une virgule, le tout entre crochets.
#           Format : "['C', 'Cr', 'Ni', 'Fe']"
list_el = ['Zr','H','O','Nb','Fe']

# profile_mode : Mode d’analyse :
#                0 = mode global (analyse globale du volume)
#                1 = mode profil (analyse par tranches de profondeur)
#                Format : 1
profile_mode = 1

# z_section : Profondeur de la section échantillonée en z (nm).
#             Format : 60
z_section = 100

# z_step : Déplacement de la section échantillonée en z (nm) si profile_mode = 1.
#          Format : 40
z_step = 60

# nb_bin : Nombre de bins utilisés pour construire les histogrammes de masse.
#          Format : 200000
nb_bin = 200000

# smoothing_op : Option de lissage :
#                0 = pas de lissage
#                1 = lissage appliqué sur les histogrammes
#                Format : 1
smoothing_op = 1

# fichier_peaks : Fichier CSV contenant la configuration des pics utilisés
#                 pour la déconvolution principale.
#                 Format : "M.csv"
fichier_peaks = "M.csv"

# fichier_peaks_alt : Fichier CSV alternatif pour relancer la déconvolution
#                     en cas de mauvais fit (R² trop faible ou condition non respectée).
#                     Format : "M_alt.csv"
fichier_peaks_alt = "M_alt.csv"

# bruit_fond : booléen indiquant si le bruit de fond doit être ajusté (fit)
#                  True  → on estime et retire le bruit de fond
#                  False → on ignore cette étape
bruit_fond = True

# fit_lineaire : booléen indiquant si le fit du bruit de fond doit être linéaire
# True → le bruit de fond est ajusté avec un modèle linéaire
# False → le bruit de fond est ajusté avec un modèle non linéaire
fit_lineaire = True


# range_back : Liste Python de couples (borne_min, borne_max) servant à estimer le bruit de fond.
#              Chaque couple définit une plage [min, max] utilisée pour le calcul.
#              Format : "[(0.2, 0.3), (0.8, 0.9), (4.0, 4.1), (8.0, 8.4), (19.0, 19.5), ...]"
range_back = [(0.2, 0.3), (0.8, 0.9), (4.0, 4.1), (8.0, 8.4), (19.0, 19.5), (41.5, 41.8), (77.0, 77.4), (87.5, 87.9), (118.5, 118.9)]


# elementPassageM_alt : Élément chimique surveillé pour décider du passage à M_alt.
#                       → Si cet élément dépasse une concentration donnée, on relance la déconvolution avec M_alt.
#                       Format : 'O' (pour oxygène)
elementPassageM_alt = "O"

# concentationElem : Concentration maximale tolérée (%) pour l’élément surveillé avant passage à M_alt.
#                    → Valeur entre 0 et 1 (0.55 = 55%)
#                    Format : 0.55
concentationElem = 0.55

# seuilErrDeconv : Seuil de qualité (R²) en dessous duquel le fit est jugé mauvais.
#                  → Si R² moyen < seuilErrDeconv, passage à M_alt.
#                  Format : 0.5
seuilErrDeconv = 0.5

# groupes_ignores_M : liste des numéros de groupes de pics à ignorer
#                     (ces groupes ne seront pas déconvolués dans le modèle M)
groupes_ignores_M = []

# groupes_ignores_M_alt : liste des numéros de groupes de pics à ignorer
#                         (ces groupes ne seront pas déconvolués dans le modèle M_alt)
groupes_ignores_M_alt = []

peak1_range = [35.10,35.56]
peak2_range = [52.64,53.30]

ratio_ion1 = "Zr+++"
ratio_ion2 = "Zr+"

# --- Activation des graphiques ---
tracer_deconvolution          = False
tracer_atomique_majoritaire   = False
tracer_atomique_minoritaire   = False
tracer_ionique_majoritaire    = False
tracer_ionique_minoritaire    = False
tracer_ratios_majoritaires    = False
tracer_ratios_minoritaires    = False
tracer_densite_ionique        = False
tracer_ratio_concentration    = True
tracer_ratio_peaks            = False

# --- Limites Y ---
ylim_atomique_majoritaire = [0, 100]
ylim_atomique_minoritaire = [0, 10]
ylim_ionique_majoritaire  = [0, 50]
ylim_ionique_minoritaire  = [0, 5]
ylim_ratio_majoritaire    = [0, 2.2]
ylim_ratio_minoritaire    = [0, 0.01]

# --- Palettes de couleurs ---
palette_atomique = "plasma"
palette_ionique  = "viridis"
palette_ratio    = "cividis"

# -------------------- Génération du fichier config.csv --------------------

# Nom du fichier de configuration
config_filename = "config.csv"

headers = [
    # --- Paramètres généraux ---
    "file", "list_el", "profile_mode", "z_section", "z_step", "nb_bin",
    "smoothing_op", "fichier_peaks", "fichier_peaks_alt", "bruit_fond","fit_lineaire",
    "range_back", "elementPassageM_alt", "concentationElem", "seuilErrDeconv",
    "groupes_ignores_M", "groupes_ignores_M_alt","tracer_deconvolution",
    "peak1_range" , "peak2_range", "ratio_ion1" , "ratio_ion2",


    # --- Profils atomiques ---
    "tracer_atomique_majoritaire", "tracer_atomique_minoritaire",
    "ylim_atomique_majoritaire", "ylim_atomique_minoritaire",
    "palette_atomique",

    # --- Profils ioniques ---
    "tracer_ionique_majoritaire", "tracer_ionique_minoritaire",
    "ylim_ionique_majoritaire", "ylim_ionique_minoritaire",
    "palette_ionique",

    # --- Profils de ratios ---
    "tracer_ratios_majoritaires", "tracer_ratios_minoritaires",
    "ylim_ratio_majoritaire", "ylim_ratio_minoritaire",
    "palette_ratio",

    #Densité
    "tracer_densite_ionique" , "tracer_ratio_concentration" , "tracer_ratio_peaks"

]


# =====================================================
#   VALEURS CORRESPONDANTES
# =====================================================

values = [
    # --- Paramètres généraux ---
    file, list_el, profile_mode, z_section, z_step, nb_bin,
    smoothing_op, fichier_peaks, fichier_peaks_alt, bruit_fond,fit_lineaire,
    range_back, elementPassageM_alt, concentationElem, seuilErrDeconv,
    groupes_ignores_M, groupes_ignores_M_alt,tracer_deconvolution,
    peak1_range , peak2_range,ratio_ion1,ratio_ion2,

    # --- Profils atomiques ---
    tracer_atomique_majoritaire, tracer_atomique_minoritaire,
    ylim_atomique_majoritaire, ylim_atomique_minoritaire,
    palette_atomique,

    # --- Profils ioniques ---
    tracer_ionique_majoritaire, tracer_ionique_minoritaire,
    ylim_ionique_majoritaire, ylim_ionique_minoritaire,
    palette_ionique,

    # --- Profils de ratios ---
    tracer_ratios_majoritaires, tracer_ratios_minoritaires,
    ylim_ratio_majoritaire, ylim_ratio_minoritaire,
    palette_ratio,

    tracer_densite_ionique,tracer_ratio_concentration,tracer_ratio_peaks
]

# Écriture dans le fichier CSV
with open(config_filename, mode="w", newline="", encoding="utf-8") as f:
    writer = csv.writer(f)
    writer.writerow(headers)
    writer.writerow(values)

print("✅ Fichier 'config.csv' généré avec succès !")
