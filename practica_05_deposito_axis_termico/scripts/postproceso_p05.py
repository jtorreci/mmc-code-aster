# -*- coding: utf-8 -*-
"""Postproceso analitico y verificacion CSV de la Practica 5 (deposito AXIS).

Herramienta en Python 3 estandar (cero dependencias externas) que:
1. Calcula el numero gordo analitico completo del deposito cilindrico de
   hormigon armado (membrana, Lame, teoria de borde elastico de Timoshenko,
   conduccion logaritmica 1D, tensiones termicas coartadas y relajacion
   viscoelastica de Maxwell/Lemaitre).
2. Parsea los ficheros CSV exportados por Code_Aster v16.5 mediante
   ``IMPR_TABLE(..., FORMAT='TABLEAU', SEPARATEUR=',')`` (tolerando cabeceras
   comentadas con ``#``, espacios alrededor de las comas y multiples tablas
   concatenadas en un mismo fichero).
3. Contrasta las tres etapas numericas (membrana, termoelastico empotrado y
   fluencia LEMAITRE) contra el calculo manual e integra la resultante
   circunferencial ``N_theta = int_{R_i}^{R_e} SIZZ dr`` a media altura para
   verificar la invarianza de los esfuerzos de equilibrio frente a la
   relajacion de los esfuerzos termicos impuestos.

Uso:
    python3 postproceso_p05.py --demo
    python3 postproceso_p05.py --dir ../resultados_reales
"""

import argparse
import csv
import io
import math
import sys
from pathlib import Path


# ---------------------------------------------------------------------------
# Parametros fisicos y geometricos de la Practica 5 (SI)
# ---------------------------------------------------------------------------
PARAMS = {
    "R_i": 6.0,                 # radio interior [m]
    "e": 0.30,                  # espesor de pared [m]
    "R_e": 6.30,                # radio exterior [m]
    "R": 6.15,                  # radio medio [m]
    "H": 5.0,                   # altura de la pared [m]
    "E": 30.0e9,                # modulo de elasticidad del hormigon [Pa]
    "nu": 0.20,                 # coeficiente de Poisson [-]
    "rho": 2500.0,              # densidad del hormigon [kg/m3]
    "alpha": 1.0e-5,            # coeficiente de dilatacion termica [K^-1]
    "lambda_t": 1.6,            # conductividad termica [W/(m*K)]
    "gamma_w": 9810.0,          # peso especifico del agua [N/m3]
    "T_int": 20.0,              # temperatura paramento interior [C]
    "T_ext": 0.0,               # temperatura paramento exterior [C]
    "T_ref": 20.0,              # temperatura de referencia sin tensiones [C]
    "f_ctm": 2.9e6,             # resistencia media a traccion hormigon C30 [Pa]
    "lemaitre_n": 1.0,          # exponente n de Norton-Lemaitre (lineal)
    "lemaitre_un_sur_k": 1.333333333333e-12,  # 1/K [Pa^-1 s^-1]
    "lemaitre_un_sur_m": 0.0,   # 1/m (0 -> fluencia secundaria tipo Maxwell)
    "t_rampa": 1.0,             # fin de rampa de carga [u.t.]
    "t_final": 100.0,           # instante final de relajacion [u.t.]
}


# ---------------------------------------------------------------------------
# 1. Calculo analitico ("numero gordo")
# ---------------------------------------------------------------------------
def presion_hidrostatica(y, params=None):
    """Presion hidrostatica p(y) = gamma_w * (H - y) en Pa."""
    p = PARAMS if params is None else params
    return p["gamma_w"] * max(0.0, p["H"] - y)


def temperatura_estacionaria(r, params=None):
    """Perfil radial estacionario exacto T(r) en cilindro hueco axisimetrico."""
    p = PARAMS if params is None else params
    t_int = p["T_int"]
    t_ext = p["T_ext"]
    return t_int - (t_int - t_ext) * math.log(r / p["R_i"]) / math.log(p["R_e"] / p["R_i"])


def temperatura_media_logaritmica(params=None):
    """Temperatura media exacta (1/e) * int_{R_i}^{R_e} T(r) dr."""
    p = PARAMS if params is None else params
    r_i = p["R_i"]
    r_e = p["R_e"]
    e = p["e"]
    # int_{R_i}^{R_e} ln(r/R_i) dr = R_e * ln(R_e/R_i) - (R_e - R_i)
    integral_ln = r_e * math.log(r_e / r_i) - e
    media_frac = integral_ln / (e * math.log(r_e / r_i))
    return p["T_int"] - (p["T_int"] - p["T_ext"]) * media_frac


def flecha_clamped_hidrostatica(y, beta, params=None):
    """Desplazamiento radial w(y) de lamina cilindrica empotrada bajo carga hidrostatica.

    Aproximacion de cilindro suficientemente alto (beta * H = 4.80 > pi),
    Timoshenko & Woinowsky-Krieger (viga sobre fundacion elastica).
    """
    p = PARAMS if params is None else params
    p_max = p["gamma_w"] * p["H"]
    coef = p_max * (p["R"] ** 2) / (p["E"] * p["e"])
    by = beta * y
    bh = beta * p["H"]
    return coef * (
        (1.0 - y / p["H"])
        - math.exp(-by) * (math.cos(by) + (1.0 - 1.0 / bh) * math.sin(by))
    )


def calcular_numero_gordo(params=None):
    """Calcula todas las magnitudes analiticas de referencia (unidades SI)."""
    p = PARAMS if params is None else params
    r_i = p["R_i"]
    r_e = p["R_e"]
    r_m = p["R"]
    e = p["e"]
    h = p["H"]
    E = p["E"]
    nu = p["nu"]
    alpha = p["alpha"]
    dT = p["T_int"] - p["T_ext"]

    # --- A. Membrana y Lame (etapa 2: base deslizante) ---
    p_max = p["gamma_w"] * h
    n_theta_0 = p_max * r_m
    sigma_mem_0 = n_theta_0 / e
    u_r_mem_0 = sigma_mem_0 * r_m / E

    # Solucion exacta de Lame (cilindro grueso en y = 0)
    sigma_lame_int_0 = p_max * (r_e ** 2 + r_i ** 2) / (r_e ** 2 - r_i ** 2)
    sigma_lame_ext_0 = p_max * (2.0 * r_i ** 2) / (r_e ** 2 - r_i ** 2)

    p_media = presion_hidrostatica(0.5 * h, p)
    n_theta_media = p_media * r_m
    sigma_mem_media = n_theta_media / e

    # --- B. Teoria de borde elastico de Timoshenko (base empotrada) ---
    D_flex = E * (e ** 3) / (12.0 * (1.0 - nu ** 2))
    beta = (3.0 * (1.0 - nu ** 2) / ((r_m ** 2) * (e ** 2))) ** 0.25
    L_c = math.pi / beta
    beta_H = beta * h

    m0_hidro = (p_max / (2.0 * beta ** 2)) * (1.0 - 1.0 / beta_H)
    q0_hidro = (p_max / beta) * (1.0 - 1.0 / (2.0 * beta_H))
    sigma_flex_hidro_0 = 6.0 * m0_hidro / (e ** 2)

    # Maximo de tension circunferencial hidrostatica con base empotrada
    n_pts = 500
    sig_th_max_emp = -1.0e30
    y_sig_th_max_emp = 0.0
    for k in range(n_pts + 1):
        yk = h * k / float(n_pts)
        wk = flecha_clamped_hidrostatica(yk, beta, p)
        sig_k = E * wk / r_m
        if sig_k > sig_th_max_emp:
            sig_th_max_emp = sig_k
            y_sig_th_max_emp = yk

    w_hidro_media = flecha_clamped_hidrostatica(0.5 * h, beta, p)
    sigma_th_emp_media = E * w_hidro_media / r_m

    # --- C. Termoelasticidad (gradiente + enfriamiento medio) ---
    T_media_log = temperatura_media_logaritmica(p)
    dT_unif_lin = 0.5 * (p["T_int"] + p["T_ext"]) - p["T_ref"]
    dT_unif_log = T_media_log - p["T_ref"]

    # Tension biaxial coartada por gradiente transversal Delta T = 20 K
    sigma_th_grad = E * alpha * dT / (2.0 * (1.0 - nu))

    # Momento de empotramiento por enfriamiento uniforme medio Delta T_unif
    w_libre_unif = r_m * alpha * dT_unif_lin
    m0_unif = 2.0 * D_flex * (beta ** 2) * abs(w_libre_unif)
    sigma_flex_unif_0 = 6.0 * m0_unif / (e ** 2)

    # Estimacion analitica combinada en cara_ext (media altura y pie)
    sigma_yy_media_ext_el = sigma_th_grad
    sigma_zz_media_ext_el = sigma_th_grad + sigma_th_emp_media
    sigma_yy_pie_ext_el = -sigma_flex_hidro_0 + sigma_flex_unif_0 + sigma_th_grad

    # --- D. Fluencia / relajacion lineal de Maxwell-Lemaitre ---
    tau_uni = 1.0 / (E * p["lemaitre_un_sur_k"])
    tau_biax = 2.0 * (1.0 - nu) * tau_uni
    dt_relaj = p["t_final"] - p["t_rampa"]
    factor_relaj_uni = math.exp(-dt_relaj / tau_uni)
    factor_relaj_biax = math.exp(-dt_relaj / tau_biax)

    # Prediccion analitica a t = 100 en media_ext (y = 2.5 m, x = 6.30 m)
    sigma_yy_media_ext_t100 = sigma_th_grad * factor_relaj_biax
    sigma_zz_media_ext_t100 = sigma_th_emp_media + sigma_th_grad * factor_relaj_biax

    return {
        "p_max_Pa": p_max,
        "N_theta_0_N_m": n_theta_0,
        "sigma_mem_0_Pa": sigma_mem_0,
        "u_r_mem_0_m": u_r_mem_0,
        "sigma_lame_int_0_Pa": sigma_lame_int_0,
        "sigma_lame_ext_0_Pa": sigma_lame_ext_0,
        "p_media_Pa": p_media,
        "N_theta_media_N_m": n_theta_media,
        "sigma_mem_media_Pa": sigma_mem_media,
        "D_flex_Nm": D_flex,
        "beta_m_inv": beta,
        "L_c_m": L_c,
        "beta_H": beta_H,
        "M0_hidro_Nm_m": m0_hidro,
        "Q0_hidro_N_m": q0_hidro,
        "sigma_flex_hidro_0_Pa": sigma_flex_hidro_0,
        "sigma_th_max_emp_Pa": sig_th_max_emp,
        "y_sigma_th_max_emp_m": y_sig_th_max_emp,
        "sigma_th_emp_media_Pa": sigma_th_emp_media,
        "T_media_log_C": T_media_log,
        "dT_unif_lin_K": dT_unif_lin,
        "dT_unif_log_K": dT_unif_log,
        "sigma_th_grad_Pa": sigma_th_grad,
        "ratio_th_fctm": sigma_th_grad / p["f_ctm"],
        "ratio_th_mem0": sigma_th_grad / sigma_mem_0,
        "M0_unif_Nm_m": m0_unif,
        "sigma_flex_unif_0_Pa": sigma_flex_unif_0,
        "sigma_yy_media_ext_el_Pa": sigma_yy_media_ext_el,
        "sigma_zz_media_ext_el_Pa": sigma_zz_media_ext_el,
        "sigma_yy_pie_ext_el_Pa": sigma_yy_pie_ext_el,
        "tau_uni": tau_uni,
        "tau_biax": tau_biax,
        "factor_relaj_uni": factor_relaj_uni,
        "factor_relaj_biax": factor_relaj_biax,
        "pct_relaj_biax": 100.0 * (1.0 - factor_relaj_biax),
        "sigma_yy_media_ext_t100_Pa": sigma_yy_media_ext_t100,
        "sigma_zz_media_ext_t100_Pa": sigma_zz_media_ext_t100,
    }


# ---------------------------------------------------------------------------
# 2. Parser tolerante de tablas CSV de Code_Aster (FORMAT='TABLEAU', ',')
# ---------------------------------------------------------------------------
def _convertir_valor(texto):
    """Convierte una celda CSV a float si es numerica, o devuelve str limpio."""
    limpio = texto.strip()
    if not limpio or limpio == "-":
        return limpio
    try:
        return float(limpio.replace("D", "E").replace("d", "e"))
    except ValueError:
        return limpio


def parsear_csv_code_aster(contenido_o_ruta):
    """Parsea un fichero CSV generado por IMPR_TABLE(FORMAT='TABLEAU', SEPARATEUR=',').

    Tolera:
    - multiples tablas concatenadas en el mismo archivo (cada bloque comienza
      tras lineas comentadas ``#`` con una nueva fila de cabecera),
    - espacios arbitrarios alrededor de las comas y en los nombres de columna,
    - lineas vacias o separadores ``#----...``.

    Devuelve un diccionario ``{intitule: [fila_dict, ...]}`` conservando el
    orden de lectura de las filas. Si una tabla no tiene columna ``INTITULE``,
    usa ``"tabla_<indice>"`` como clave.
    """
    if isinstance(contenido_o_ruta, Path):
        texto = contenido_o_ruta.read_text(encoding="utf-8", errors="replace")
    elif isinstance(contenido_o_ruta, str) and "\n" not in contenido_o_ruta and Path(contenido_o_ruta).is_file():
        texto = Path(contenido_o_ruta).read_text(encoding="utf-8", errors="replace")
    else:
        texto = str(contenido_o_ruta)

    tablas = {}
    cabecera = None
    esperando_cabecera = True
    contador_sin_titulo = 0

    for linea_raw in texto.splitlines():
        linea = linea_raw.strip()
        if not linea:
            esperando_cabecera = True
            continue
        if linea.startswith("#"):
            esperando_cabecera = True
            continue

        lector = csv.reader(io.StringIO(linea))
        celdas = [c.strip() for c in next(lector)]
        if not any(celdas):
            continue

        # Detecta una nueva cabecera cuando venimos de bloque de comentarios o
        # cuando todas las celdas son identificadores no numericos y coincide
        # con nombres tipicos de Code_Aster (INTITULE, NUME_ORDRE, ABSC_CURV...).
        es_cabecera = esperando_cabecera
        if not es_cabecera and cabecera is not None:
            if len(celdas) != len(cabecera):
                es_cabecera = True
            elif celdas[0] in ("INTITULE", "RESU", "NOEUD", "NUME_ORDRE", "INST", "ABSC_CURV"):
                es_cabecera = True

        if es_cabecera:
            cabecera = [c.strip() for c in celdas if c.strip() != ""]
            esperando_cabecera = False
            continue

        if cabecera is None:
            continue

        fila = {}
        for idx, col in enumerate(cabecera):
            if idx < len(celdas):
                fila[col] = _convertir_valor(celdas[idx])
            else:
                fila[col] = ""

        clave = str(fila.get("INTITULE", "")).strip()
        if not clave:
            contador_sin_titulo += 1
            clave = "tabla_{0}".format(contador_sin_titulo)
        tablas.setdefault(clave, []).append(fila)

    return tablas


def extraer_extremo(tablas, intitule, tipo="MAX"):
    """Extrae el valor MAX o MIN de una tabla POST_RELEVE_T(OPERATION='EXTREMA')."""
    filas = tablas.get(intitule, [])
    tipo_up = tipo.upper()
    for fila in filas:
        etiqueta = str(fila.get("EXTREMA", "")).upper()
        if etiqueta.startswith(tipo_up):
            return float(fila["VALE"])
    raise KeyError("No se encontro extremo '{0}' en la tabla '{1}'.".format(tipo, intitule))


def integrar_trapecio(xs, ys):
    """Integracion numerica por la regla del trapecio (stdlib pura)."""
    if len(xs) != len(ys) or len(xs) < 2:
        raise ValueError("Se requieren al menos dos puntos con igual longitud.")
    pares = sorted(zip(xs, ys), key=lambda par: par[0])
    total = 0.0
    for i in range(len(pares) - 1):
        x0, y0 = pares[i]
        x1, y1 = pares[i + 1]
        total += 0.5 * (y0 + y1) * (x1 - x0)
    return total


def integrar_resultante_aro(filas_perfil_radial):
    """Integra N_theta = int_{R_i}^{R_e} SIZZ(r) dr sobre un perfil radial."""
    xs = [float(f["COOR_X"]) for f in filas_perfil_radial]
    sizz = [float(f["SIZZ"]) for f in filas_perfil_radial]
    return integrar_trapecio(xs, sizz)


# ---------------------------------------------------------------------------
# 3. Generacion de datos sinteticos para modo --demo
# ---------------------------------------------------------------------------
def generar_csvs_demo(params=None):
    """Genera textos CSV con el formato exacto de Code_Aster para modo --demo."""
    p = PARAMS if params is None else params
    ng = calcular_numero_gordo(p)

    # --- Etapa 2: resultados_membrana.csv ---
    csv_mem_res = "\n".join([
        "#--------------------------------------------------------------------------------",
        "# ASTER 16.5.0 - DEMO SINTETICA PRACTICA 5 (MEMBRANA)",
        "INTITULE, RESU, NOM_CHAM, NUME_ORDRE, EXTREMA, NOEUD, CMP, VALE",
        "mem_sizz_ext, resu, SIGM_NOEU, 1, MAX, N1, SIZZ, {0:.6e}".format(ng["sigma_lame_int_0_Pa"]),
        "mem_sizz_ext, resu, SIGM_NOEU, 1, MIN, N51, SIZZ, 0.000000e+00",
        "#",
        "INTITULE, RESU, NOM_CHAM, NUME_ORDRE, EXTREMA, NOEUD, CMP, VALE",
        "mem_siyy_ext, resu, SIGM_NOEU, 1, MAX, N1, SIYY, 1.200000e+03",
        "mem_siyy_ext, resu, SIGM_NOEU, 1, MIN, N1, SIYY, -1.200000e+03",
        "#",
        "INTITULE, RESU, NOM_CHAM, NUME_ORDRE, EXTREMA, NOEUD, CMP, VALE",
        "mem_dx_ext, resu, DEPL, 1, MAX, N1, DX, {0:.6e}".format(ng["u_r_mem_0_m"]),
        "mem_dx_ext, resu, DEPL, 1, MIN, N51, DX, 0.000000e+00",
        "#",
        "INTITULE, NOEUD, RESU, NOM_CHAM, NUME_ORDRE, COOR_X, COOR_Y, SIXX, SIYY, SIZZ",
        "mem_pie_int_sigm, N1, resu, SIGM_NOEU, 1, 6.0, 0.0, {0:.6e}, 0.0, {1:.6e}".format(
            -ng["p_max_Pa"], ng["sigma_lame_int_0_Pa"]
        ),
        "#",
        "INTITULE, NOEUD, RESU, NOM_CHAM, NUME_ORDRE, COOR_X, COOR_Y, SIXX, SIYY, SIZZ",
        "mem_pie_ext_sigm, N7, resu, SIGM_NOEU, 1, 6.3, 0.0, 0.0, 0.0, {0:.6e}".format(
            ng["sigma_lame_ext_0_Pa"]
        ),
    ])

    # --- Etapa 3: resultados_termoelastico.csv y perfil_termoelastico.csv ---
    csv_termo_res = "\n".join([
        "# ASTER 16.5.0 - DEMO SINTETICA PRACTICA 5 (TERMOELASTICO)",
        "INTITULE, RESU, NOM_CHAM, NUME_ORDRE, EXTREMA, NOEUD, CMP, VALE",
        "termo_temp_ext, res_th, TEMP, 0, MAX, N1, TEMP, 2.000000e+01",
        "termo_temp_ext, res_th, TEMP, 0, MIN, N7, TEMP, 0.000000e+00",
        "#",
        "INTITULE, RESU, NOM_CHAM, NUME_ORDRE, EXTREMA, NOEUD, CMP, VALE",
        "termo_siyy_ext, resu, SIGM_NOEU, 1, MAX, N7, SIYY, {0:.6e}".format(ng["sigma_yy_pie_ext_el_Pa"]),
        "termo_siyy_ext, resu, SIGM_NOEU, 1, MIN, N1, SIYY, {0:.6e}".format(-ng["sigma_yy_pie_ext_el_Pa"]),
        "#",
        "INTITULE, RESU, NOM_CHAM, NUME_ORDRE, EXTREMA, NOEUD, CMP, VALE",
        "termo_sizz_ext, resu, SIGM_NOEU, 1, MAX, N7, SIZZ, {0:.6e}".format(7.50e6),
        "termo_sizz_ext, resu, SIGM_NOEU, 1, MIN, N1, SIZZ, {0:.6e}".format(-3.75e6),
        "#",
        "INTITULE, NOEUD, RESU, NOM_CHAM, NUME_ORDRE, COOR_X, COOR_Y, SIXX, SIYY, SIZZ",
        "th_pie_ext_sig, N7, resu, SIGM_NOEU, 1, 6.3, 0.0, 0.0, {0:.6e}, {1:.6e}".format(
            ng["sigma_yy_pie_ext_el_Pa"], 7.50e6
        ),
        "#",
        "INTITULE, NOEUD, RESU, NOM_CHAM, NUME_ORDRE, COOR_X, COOR_Y, SIXX, SIYY, SIZZ",
        "th_med_ext_sig, N182, resu, SIGM_NOEU, 1, 6.3, 2.5, 0.0, {0:.6e}, {1:.6e}".format(
            ng["sigma_yy_media_ext_el_Pa"], ng["sigma_zz_media_ext_el_Pa"]
        ),
    ])

    lineas_rad_termo = [
        "# PERFIL RADIAL Y = 2.5 m (TERMOELASTICO)",
        "INTITULE, ABSC_CURV, COOR_X, COOR_Y, SIXX, SIYY, SIZZ",
    ]
    for i in range(7):
        frac = i / 6.0
        x_i = p["R_i"] + frac * p["e"]
        s_th = ng["sigma_th_grad_Pa"] * (2.0 * frac - 1.0)
        s_zz = ng["sigma_mem_media_Pa"] + s_th
        lineas_rad_termo.append(
            "th_rad_y25_sig, {0:.4f}, {1:.4f}, 2.5000, {2:.6e}, {3:.6e}, {4:.6e}".format(
                frac * p["e"], x_i, -ng["p_media_Pa"] * (1.0 - frac), s_th, s_zz
            )
        )
    csv_termo_prof = "\n".join(lineas_rad_termo)

    # --- Etapa 4: historia_fluencia.csv y perfil_fluencia_final.csv ---
    instantes = [0.0, 0.5, 1.0, 5.0, 10.0, 25.0, 50.0, 75.0, 100.0]
    lineas_hist_med = [
        "# HISTORIA FLUENCIA MEDIA_EXT",
        "INTITULE, NOEUD, RESU, NOM_CHAM, NUME_ORDRE, INST, COOR_X, COOR_Y, SIXX, SIYY, SIZZ",
    ]
    lineas_hist_pie = [
        "# HISTORIA FLUENCIA PIE_EXT",
        "INTITULE, NOEUD, RESU, NOM_CHAM, NUME_ORDRE, INST, COOR_X, COOR_Y, SIXX, SIYY, SIZZ",
    ]
    for idx, t in enumerate(instantes):
        if t <= 1.0:
            rampa = t
            dec = 1.0
        else:
            rampa = 1.0
            dec = math.exp(-(t - 1.0) / ng["tau_biax"])
        siyy_m = rampa * ng["sigma_th_grad_Pa"] * dec
        sizz_m = rampa * (ng["sigma_th_emp_media_Pa"] + ng["sigma_th_grad_Pa"] * dec)
        lineas_hist_med.append(
            "flu_hist_med_e, N182, resu, SIGM_NOEU, {0}, {1:.2f}, 6.3, 2.5, 0.0, {2:.6e}, {3:.6e}".format(
                idx, t, siyy_m, sizz_m
            )
        )
        # En pie_ext: la componente termica (flex_unif + grad) se relaja y queda
        # la compresion hidrostatica de empotramiento (-sigma_flex_hidro_0).
        siyy_p = rampa * (
            -ng["sigma_flex_hidro_0_Pa"]
            + (ng["sigma_flex_unif_0_Pa"] + ng["sigma_th_grad_Pa"]) * dec
        )
        sizz_p = rampa * (7.50e6 * dec)
        lineas_hist_pie.append(
            "flu_hist_pie_ext, N7, resu, SIGM_NOEU, {0}, {1:.2f}, 6.3, 0.0, 0.0, {2:.6e}, {3:.6e}".format(
                idx, t, siyy_p, sizz_p
            )
        )
    csv_flu_hist = "\n".join(lineas_hist_med + ["#"] + lineas_hist_pie)

    lineas_rad_flu = [
        "# PERFIL RADIAL Y = 2.5 m (FLUENCIA t = 1 y t = 100)",
        "INTITULE, ABSC_CURV, COOR_X, COOR_Y, SIXX, SIYY, SIZZ",
    ]
    for i in range(7):
        frac = i / 6.0
        x_i = p["R_i"] + frac * p["e"]
        s_th_1 = ng["sigma_th_grad_Pa"] * (2.0 * frac - 1.0)
        lineas_rad_flu.append(
            "flu_rad_y25_t1, {0:.4f}, {1:.4f}, 2.5000, {2:.6e}, {3:.6e}, {4:.6e}".format(
                frac * p["e"], x_i, -ng["p_media_Pa"] * (1.0 - frac), s_th_1,
                ng["sigma_mem_media_Pa"] + s_th_1
            )
        )
    lineas_rad_flu.append("#")
    lineas_rad_flu.append("INTITULE, ABSC_CURV, COOR_X, COOR_Y, SIXX, SIYY, SIZZ")
    for i in range(7):
        frac = i / 6.0
        x_i = p["R_i"] + frac * p["e"]
        s_th_100 = ng["sigma_th_grad_Pa"] * (2.0 * frac - 1.0) * ng["factor_relaj_biax"]
        lineas_rad_flu.append(
            "flu_rad_y25_t100, {0:.4f}, {1:.4f}, 2.5000, {2:.6e}, {3:.6e}, {4:.6e}".format(
                frac * p["e"], x_i, -ng["p_media_Pa"] * (1.0 - frac), s_th_100,
                ng["sigma_mem_media_Pa"] + s_th_100
            )
        )
    csv_flu_prof = "\n".join(lineas_rad_flu)

    return {
        "resultados_membrana.csv": csv_mem_res,
        "resultados_termoelastico.csv": csv_termo_res,
        "perfil_termoelastico.csv": csv_termo_prof,
        "historia_fluencia.csv": csv_flu_hist,
        "perfil_fluencia_final.csv": csv_flu_prof,
    }


# ---------------------------------------------------------------------------
# 4. Comparacion y generacion de informe
# ---------------------------------------------------------------------------
def _fila_en_instante(filas, inst_obj, tol=1.0e-3):
    """Devuelve la fila mas cercana al instante inst_obj en una historia."""
    if not filas:
        raise ValueError("Lista de filas vacia.")
    mejor = min(filas, key=lambda f: abs(float(f.get("INST", 0.0)) - inst_obj))
    if abs(float(mejor.get("INST", 0.0)) - inst_obj) > tol:
        raise KeyError("No hay registro cercano a INST={0}.".format(inst_obj))
    return mejor


def evaluar_resultados(tablas_mem, tablas_termo_res, tablas_termo_prof,
                       tablas_flu_hist, tablas_flu_prof, params=None):
    """Extrae metricas clave de las 3 etapas y las contrasta con el numero gordo."""
    p = PARAMS if params is None else params
    ng = calcular_numero_gordo(p)
    metricas = {"numero_gordo": ng}

    # --- Etapa 2: Membrana ---
    if tablas_mem:
        sizz_max = extraer_extremo(tablas_mem, "mem_sizz_ext", "MAX")
        dx_max = extraer_extremo(tablas_mem, "mem_dx_ext", "MAX")
        err_sizz_mem_pct = 100.0 * (sizz_max - ng["sigma_mem_0_Pa"]) / ng["sigma_mem_0_Pa"]
        err_sizz_lame_pct = 100.0 * (sizz_max - ng["sigma_lame_int_0_Pa"]) / ng["sigma_lame_int_0_Pa"]
        metricas["membrana"] = {
            "sizz_max_Pa": sizz_max,
            "dx_max_m": dx_max,
            "error_vs_membrana_pct": err_sizz_mem_pct,
            "error_vs_lame_pct": err_sizz_lame_pct,
        }

    # --- Etapa 3: Termoelastico empotrado ---
    if tablas_termo_res:
        siyy_max = extraer_extremo(tablas_termo_res, "termo_siyy_ext", "MAX")
        sizz_max = extraer_extremo(tablas_termo_res, "termo_sizz_ext", "MAX")
        pie_ext = tablas_termo_res.get("th_pie_ext_sig", [{}])[0]
        med_ext = tablas_termo_res.get("th_med_ext_sig", [{}])[0]
        datos_termo = {
            "siyy_max_Pa": siyy_max,
            "sizz_max_Pa": sizz_max,
            "pie_ext_siyy_Pa": float(pie_ext["SIYY"]) if "SIYY" in pie_ext else None,
            "pie_ext_sizz_Pa": float(pie_ext["SIZZ"]) if "SIZZ" in pie_ext else None,
            "media_ext_siyy_Pa": float(med_ext["SIYY"]) if "SIYY" in med_ext else None,
            "media_ext_sizz_Pa": float(med_ext["SIZZ"]) if "SIZZ" in med_ext else None,
        }
        if tablas_termo_prof and "th_rad_y25_sig" in tablas_termo_prof:
            n_th_termo = integrar_resultante_aro(tablas_termo_prof["th_rad_y25_sig"])
            datos_termo["N_theta_y25_N_m"] = n_th_termo
            datos_termo["err_N_theta_y25_pct"] = (
                100.0 * (n_th_termo - ng["N_theta_media_N_m"]) / ng["N_theta_media_N_m"]
            )
        metricas["termoelastico"] = datos_termo

    # --- Etapa 4: Fluencia / relajacion LEMAITRE ---
    if tablas_flu_hist:
        hist_med = tablas_flu_hist.get("flu_hist_med_e", [])
        hist_pie = tablas_flu_hist.get("flu_hist_pie_ext", [])
        datos_flu = {}
        if hist_med:
            f1 = _fila_en_instante(hist_med, p["t_rampa"])
            f100 = _fila_en_instante(hist_med, p["t_final"])
            siyy_1 = float(f1["SIYY"])
            siyy_100 = float(f100["SIYY"])
            sizz_1 = float(f1["SIZZ"])
            sizz_100 = float(f100["SIZZ"])
            relaj_siyy_pct = 100.0 * (1.0 - siyy_100 / siyy_1) if abs(siyy_1) > 1.0 else 0.0
            datos_flu.update({
                "media_ext_siyy_t1_Pa": siyy_1,
                "media_ext_siyy_t100_Pa": siyy_100,
                "media_ext_sizz_t1_Pa": sizz_1,
                "media_ext_sizz_t100_Pa": sizz_100,
                "relajacion_siyy_media_pct": relaj_siyy_pct,
            })
        if hist_pie:
            fp1 = _fila_en_instante(hist_pie, p["t_rampa"])
            fp100 = _fila_en_instante(hist_pie, p["t_final"])
            datos_flu.update({
                "pie_ext_siyy_t1_Pa": float(fp1["SIYY"]),
                "pie_ext_siyy_t100_Pa": float(fp100["SIYY"]),
                "pie_ext_sizz_t1_Pa": float(fp1["SIZZ"]),
                "pie_ext_sizz_t100_Pa": float(fp100["SIZZ"]),
            })
        if tablas_flu_prof:
            if "flu_rad_y25_t1" in tablas_flu_prof:
                datos_flu["N_theta_y25_t1_N_m"] = integrar_resultante_aro(
                    tablas_flu_prof["flu_rad_y25_t1"]
                )
            if "flu_rad_y25_t100" in tablas_flu_prof:
                datos_flu["N_theta_y25_t100_N_m"] = integrar_resultante_aro(
                    tablas_flu_prof["flu_rad_y25_t100"]
                )
            if "N_theta_y25_t1_N_m" in datos_flu and "N_theta_y25_t100_N_m" in datos_flu:
                n1 = datos_flu["N_theta_y25_t1_N_m"]
                n100 = datos_flu["N_theta_y25_t100_N_m"]
                datos_flu["variacion_N_theta_relaj_pct"] = 100.0 * (n100 - n1) / n1
        metricas["fluencia"] = datos_flu

    return metricas


def formatear_informe(metricas, modo_demo=False):
    """Formatea un informe legible en texto plano para consola."""
    ng = metricas["numero_gordo"]
    lineas = [
        "=" * 78,
        "PRACTICA 5: DEPOSITO CILINDRICO AXIS (HIDROSTATICA + TERMICA + FLUENCIA)",
        "Modo: {0}".format("DEMO SINTETICA" if modo_demo else "RESULTADOS CODE_ASTER"),
        "=" * 78,
        "",
        "1. NUMERO GORDO ANALITICO",
        "  Presion hidrostatica en base:   p_max       = {0:8.3f} kPa".format(ng["p_max_Pa"] / 1e3),
        "  Esfuerzo de membrana en base:   N_theta(0)  = {0:8.3f} kN/m".format(ng["N_theta_0_N_m"] / 1e3),
        "  Tension de aro (membrana):      sig_mem(0)  = {0:8.4f} MPa".format(ng["sigma_mem_0_Pa"] / 1e6),
        "  Tension de aro (Lame int/ext):  sig_Lame    = {0:8.4f} / {1:.4f} MPa".format(
            ng["sigma_lame_int_0_Pa"] / 1e6, ng["sigma_lame_ext_0_Pa"] / 1e6
        ),
        "  Desplazamiento radial membrana: u_r(0)      = {0:8.4f} mm".format(ng["u_r_mem_0_m"] * 1e3),
        "  Parametro de borde Timoshenko:  beta        = {0:8.4f} m^-1  (L_c = {1:.3f} m)".format(
            ng["beta_m_inv"], ng["L_c_m"]
        ),
        "  Momento empotramiento hidro:    M0_hidro    = {0:8.3f} kN*m/m (sig_flex = +-{1:.3f} MPa)".format(
            ng["M0_hidro_Nm_m"] / 1e3, ng["sigma_flex_hidro_0_Pa"] / 1e6
        ),
        "  Tension termica coartada:       sig_th_grad = +-{0:6.3f} MPa  ({1:.2f} x f_ctm, {2:.2f} x sig_mem)".format(
            ng["sigma_th_grad_Pa"] / 1e6, ng["ratio_th_fctm"], ng["ratio_th_mem0"]
        ),
        "  Flexion empotr. enfriam. medio: sig_unif    = +-{0:6.3f} MPa  (M0_unif = {1:.2f} kN*m/m)".format(
            ng["sigma_flex_unif_0_Pa"] / 1e6, ng["M0_unif_Nm_m"] / 1e3
        ),
        "  Constantes relajacion LEMAITRE: tau_uni = {0:.1f}, tau_biax = {1:.1f} -> relajacion {2:.1f} % en t=100".format(
            ng["tau_uni"], ng["tau_biax"], ng["pct_relaj_biax"]
        ),
    ]

    if "membrana" in metricas:
        m = metricas["membrana"]
        lineas.extend([
            "",
            "2. ETAPA 2 - MODELO SIMPLE LINEAL (MEMBRANA, BASE DESLIZANTE)",
            "  SIZZ_max (Code_Aster) = {0:8.4f} MPa  (desv. vs membrana: {1:+.2f} %, vs Lame: {2:+.2f} %)".format(
                m["sizz_max_Pa"] / 1e6, m["error_vs_membrana_pct"], m["error_vs_lame_pct"]
            ),
            "  DX_max   (Code_Aster) = {0:8.4f} mm   (analitico membrana: {1:.4f} mm)".format(
                m["dx_max_m"] * 1e3, ng["u_r_mem_0_m"] * 1e3
            ),
        ])

    if "termoelastico" in metricas:
        t = metricas["termoelastico"]
        lineas.extend([
            "",
            "3. ETAPA 3 - MODELO COMPLETO LINEAL (EMPOTRADO + GRADIENTE TERMICO)",
            "  SIYY_max global       = {0:8.3f} MPa".format(t["siyy_max_Pa"] / 1e6),
            "  SIZZ_max global       = {0:8.3f} MPa".format(t["sizz_max_Pa"] / 1e6),
        ])
        if t.get("media_ext_siyy_Pa") is not None:
            lineas.append(
                "  media_ext (y=2.5 m):    SIYY = {0:7.3f} MPa (an. {1:.3f}), SIZZ = {2:7.3f} MPa (an. {3:.3f})".format(
                    t["media_ext_siyy_Pa"] / 1e6,
                    ng["sigma_yy_media_ext_el_Pa"] / 1e6,
                    t["media_ext_sizz_Pa"] / 1e6,
                    ng["sigma_zz_media_ext_el_Pa"] / 1e6,
                )
            )
        if t.get("pie_ext_siyy_Pa") is not None:
            lineas.append(
                "  pie_ext   (y=0.0 m):    SIYY = {0:7.3f} MPa, SIZZ = {1:7.3f} MPa".format(
                    t["pie_ext_siyy_Pa"] / 1e6, t["pie_ext_sizz_Pa"] / 1e6
                )
            )
        if "N_theta_y25_N_m" in t:
            lineas.append(
                "  Equilibrio aro y=2.5 m: N_theta = {0:7.2f} kN/m (teorico {1:.2f} kN/m, desv. {2:+.2f} %)".format(
                    t["N_theta_y25_N_m"] / 1e3,
                    ng["N_theta_media_N_m"] / 1e3,
                    t["err_N_theta_y25_pct"],
                )
            )

    if "fluencia" in metricas:
        f = metricas["fluencia"]
        lineas.extend([
            "",
            "4. ETAPA 4 - RELAJACION POR FLUENCIA (LEMAITRE, t = 1 -> t = 100)",
        ])
        if "media_ext_siyy_t1_Pa" in f:
            lineas.extend([
                "  media_ext SIYY (termica pura):   {0:7.3f} MPa -> {1:7.3f} MPa (relajada {2:.1f} %)".format(
                    f["media_ext_siyy_t1_Pa"] / 1e6,
                    f["media_ext_siyy_t100_Pa"] / 1e6,
                    f["relajacion_siyy_media_pct"],
                ),
                "  media_ext SIZZ (term. + hidro):  {0:7.3f} MPa -> {1:7.3f} MPa (asintota hidro ~ {2:.3f} MPa)".format(
                    f["media_ext_sizz_t1_Pa"] / 1e6,
                    f["media_ext_sizz_t100_Pa"] / 1e6,
                    ng["sigma_th_emp_media_Pa"] / 1e6,
                ),
            ])
        if "pie_ext_siyy_t1_Pa" in f:
            lineas.append(
                "  pie_ext   SIYY (base empotrada): {0:7.3f} MPa -> {1:7.3f} MPa".format(
                    f["pie_ext_siyy_t1_Pa"] / 1e6, f["pie_ext_siyy_t100_Pa"] / 1e6
                )
            )
        if "N_theta_y25_t1_N_m" in f and "N_theta_y25_t100_N_m" in f:
            lineas.append(
                "  Invarianza N_theta(2.5 m):       {0:7.2f} kN/m (t=1) -> {1:7.2f} kN/m (t=100) [delta {2:+.2f} %]".format(
                    f["N_theta_y25_t1_N_m"] / 1e3,
                    f["N_theta_y25_t100_N_m"] / 1e3,
                    f["variacion_N_theta_relaj_pct"],
                )
            )

    lineas.append("=" * 78)
    return "\n".join(lineas)


def _cargar_si_existe(carpeta, nombre):
    """Carga y parsea un CSV dentro de carpeta si existe; si no, devuelve {}."""
    ruta = Path(carpeta) / nombre
    if ruta.is_file():
        return parsear_csv_code_aster(ruta)
    return {}


def main(argv=None):
    """CLI principal de postproceso de la Practica 5."""
    parser = argparse.ArgumentParser(
        description="Postproceso analitico y verificacion CSV de la Practica 5."
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        help="Ejecuta el contraste completo sobre tablas sinteticas de demostracion.",
    )
    parser.add_argument(
        "--dir",
        default=None,
        help="Directorio que contiene los ficheros CSV exportados por Code_Aster.",
    )
    args = parser.parse_args(argv)

    if args.demo or args.dir is None:
        csvs = generar_csvs_demo()
        tablas_mem = parsear_csv_code_aster(csvs["resultados_membrana.csv"])
        tablas_termo_res = parsear_csv_code_aster(csvs["resultados_termoelastico.csv"])
        tablas_termo_prof = parsear_csv_code_aster(csvs["perfil_termoelastico.csv"])
        tablas_flu_hist = parsear_csv_code_aster(csvs["historia_fluencia.csv"])
        tablas_flu_prof = parsear_csv_code_aster(csvs["perfil_fluencia_final.csv"])
        metricas = evaluar_resultados(
            tablas_mem, tablas_termo_res, tablas_termo_prof, tablas_flu_hist, tablas_flu_prof
        )
        print(formatear_informe(metricas, modo_demo=True))
        return 0

    carpeta = Path(args.dir)
    if not carpeta.is_dir():
        print("Error: el directorio no existe: {0}".format(carpeta), file=sys.stderr)
        return 1

    tablas_mem = _cargar_si_existe(carpeta, "resultados_membrana.csv")
    tablas_termo_res = _cargar_si_existe(carpeta, "resultados_termoelastico.csv")
    tablas_termo_prof = _cargar_si_existe(carpeta, "perfil_termoelastico.csv")
    tablas_flu_hist = _cargar_si_existe(carpeta, "historia_fluencia.csv")
    tablas_flu_prof = _cargar_si_existe(carpeta, "perfil_fluencia_final.csv")
    metricas = evaluar_resultados(
        tablas_mem, tablas_termo_res, tablas_termo_prof, tablas_flu_hist, tablas_flu_prof
    )
    print(formatear_informe(metricas, modo_demo=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
