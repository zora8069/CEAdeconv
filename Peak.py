# Peak.py
class Peak:
    def __init__(
        self,
        isotope=0, start=0.0, end=0.0,
        elt1="", elt2="", elt3="", elt4="", elt5="", elt6="",
        charge=0,
        n_ions_m1=0, n_ions_true=0,
        fit_peak_m2=0, largeur_pic=0.0,
        ab_th=0.0, ab_calc_m1=0.0,
        n_ions_m2=0, ab_calc_m2=0.0,
        name_spe="", name_pea=""
    ):
        # conversions sécurisées (str -> int/float si possible)
        self.isotope = int(isotope) if str(isotope).strip() else 0
        self.start = float(start) if str(start).strip() else 0.0
        self.end = float(end) if str(end).strip() else 0.0

        self.elt1 = elt1
        self.elt2 = elt2
        self.elt3 = elt3
        self.elt4 = elt4
        self.elt5 = elt5
        self.elt6 = elt6

        self.charge = int(charge) if str(charge).strip() else 0
        self.n_ions_m1 = int(n_ions_m1) if str(n_ions_m1).strip() else 0
        self.n_ions_true = int(n_ions_true) if str(n_ions_true).strip() else 0
        self.fit_peak_m2 = int(fit_peak_m2) if str(fit_peak_m2).strip() else 0
        self.largeur_pic = float(largeur_pic) if str(largeur_pic).strip() else 0.0

        self.ab_th = float(ab_th) if str(ab_th).strip() else 0.0
        self.ab_calc_m1 = float(ab_calc_m1) if str(ab_calc_m1).strip() else 0.0
        self.n_ions_m2 = int(n_ions_m2) if str(n_ions_m2).strip() else 0
        self.ab_calc_m2 = float(ab_calc_m2) if str(ab_calc_m2).strip() else 0.0

        self.name_spe = name_spe
        self.name_pea = name_pea

    def __repr__(self):
        return (
            f"Peak(\n"
            f"  isotope={self.isotope}, start={self.start}, end={self.end}, charge={self.charge},\n"
            f"  elt1='{self.elt1}', elt2='{self.elt2}', elt3='{self.elt3}', elt4='{self.elt4}', elt5='{self.elt5}', elt6='{self.elt6}',\n"
            f"  n_ions_m1={self.n_ions_m1}, n_ions_true={self.n_ions_true}, fit_peak_m2={self.fit_peak_m2}, largeur_pic={self.largeur_pic},\n"
            f"  ab_th={self.ab_th}, ab_calc_m1={self.ab_calc_m1}, n_ions_m2={self.n_ions_m2}, ab_calc_m2={self.ab_calc_m2},\n"
            f"  name_spe='{self.name_spe}', name_pea='{self.name_pea}'\n"
            f")"
        )