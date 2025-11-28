import numpy as np
import csv
import ast

def lire_config():
    config = {}

    with open("config.csv", "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        row = next(reader)  # une seule ligne attendue

        # fichier principal
        config["file"] = row["file"]

        # liste des éléments
        config["list_el"] = ast.literal_eval(row["list_el"])

        # mode profil
        config["profile_mode"] = int(row["profile_mode"])
        if config["profile_mode"] == 1:
            config["z_section"] = float(row["z_section"])
            config["z_step"] = float(row["z_step"])

        # nb_bin pour histogramme
        config["nb_bin"] = int(row["nb_bin"])

        # smoothing_op
        config["smoothing_op"] = row["smoothing_op"]

        # fichiers des peaks
        config["fichier_peaks"] = row.get("fichier_peaks", "")
        config["fichier_peaks_alt"] = row.get("fichier_peaks_alt", "")

        # --- Booléens (conversion sûre avec literal_eval) ---
        def parse_bool(val):
            try:
                return bool(ast.literal_eval(val))
            except Exception:
                return False

        # Choix du bruit de fond
        config["bruit_fond"] = parse_bool(row.get("bruit_fond"))

        # Choix fit lineaire ou non
        config["fit_lineaire"] = parse_bool(row.get("fit_lineaire"))

        # intervalles pour le bruit de fond
        config["range_back"] = np.array(ast.literal_eval(row.get("range_back", "[]")))

        # Données pour condition de passage à M_alt
        config["seuilErrDeconv"] = row.get("seuilErrDeconv")
        config["elementPassageM_alt"] = row.get("elementPassageM_alt")
        config["ratio_ion1"] = row.get("ratio_ion1")

        # Groupes de pics à ignorer
        config["groupes_ignores_M_alt"] = np.array(ast.literal_eval(row.get("groupes_ignores_M_alt", "[]")))
        config["groupes_ignores_M"] = np.array(ast.literal_eval(row.get("groupes_ignores_M", "[]")))

        # --- Tracé de la déconv ---
        config["tracer_deconvolution"] = parse_bool(row.get("tracer_deconvolution"))

        # --- Profils atomiques ---
        config["tracer_atomique_majoritaire"] = parse_bool(row.get("tracer_atomique_majoritaire"))
        config["tracer_atomique_minoritaire"] = parse_bool(row.get("tracer_atomique_minoritaire"))
        config["ylim_atomique_majoritaire"] = np.array(ast.literal_eval(row.get("ylim_atomique_majoritaire", "[0,100]")))
        config["ylim_atomique_minoritaire"] = np.array(ast.literal_eval(row.get("ylim_atomique_minoritaire", "[0,10]")))
        config["palette_atomique"] = row.get("palette_atomique", "plasma")

        # --- Profils ioniques ---
        config["tracer_ionique_majoritaire"] = parse_bool(row.get("tracer_ionique_majoritaire"))
        config["tracer_ionique_minoritaire"] = parse_bool(row.get("tracer_ionique_minoritaire"))
        config["ylim_ionique_majoritaire"] = np.array(ast.literal_eval(row.get("ylim_ionique_majoritaire", "[0,50]")))
        config["ylim_ionique_minoritaire"] = np.array(ast.literal_eval(row.get("ylim_ionique_minoritaire", "[0,5]")))
        config["palette_ionique"] = row.get("palette_ionique", "viridis")

        # --- Profils de ratios ---
        config["tracer_ratios_majoritaires"] = parse_bool(row.get("tracer_ratios_majoritaires"))
        config["tracer_ratios_minoritaires"] = parse_bool(row.get("tracer_ratios_minoritaires"))
        config["ylim_ratio_majoritaire"] = np.array(ast.literal_eval(row.get("ylim_ratio_majoritaire", "[0,2]")))
        config["ylim_ratio_minoritaire"] = np.array(ast.literal_eval(row.get("ylim_ratio_minoritaire", "[0,0.2]")))
        config["palette_ratio"] = row.get("palette_ratio", "cividis")

        config["tracer_densite_ionique"] = parse_bool(row.get("tracer_densite_ionique"))

        config["tracer_ratio_peaks"] = parse_bool(row.get("tracer_ratio_peaks"))
        config["peak1_range"] = np.array(ast.literal_eval(row.get("peak1_range", "[]")))
        config["peak2_range"] = np.array(ast.literal_eval(row.get("peak2_range", "[]")))

        config["tracer_ratio_concentration"] = parse_bool(row.get("tracer_ratio_concentration"))
        config["ratio_ion1"] = row.get("ratio_ion1")
        config["ratio_ion2"] = row.get("ratio_ion2")

    return config
