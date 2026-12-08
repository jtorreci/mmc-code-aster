#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Postproceso y verificación analítica de la Práctica 10 (viga armada DKT 3D).

Contrasta los resultados CSV exportados por Code_Aster v16.5 (UNITE=26) con el
cálculo manual ("número gordo"):
1. Estática lineal 3D DKT frente a viga 1D de Timoshenko (flexión + cortante),
   fórmula de Navier en alas y fórmula de Jourawski en el alma.
2. Abolladura elástica por cortante (MODE_FLAMB) sin y con rigidizadores
   transversales intermedios frente a Bryan/Timoshenko (bordes articulados y
   cota superior con empotramiento de alas) y capacidad plástica V_pl.
3. Curva no lineal GMNIA (GROT_GDEP + VMIS_ISOT_LINE): codo de abolladura
   fuera del plano DZ en el alma, pérdida de rigidez secante y reserva
   postpandeo por campo de tracciones diagonales (contraste con EC3 EN 1993-1-5).

Sin dependencias externas (solo biblioteca estándar de Python 3).

Uso:
  python3 postproceso_p10.py --demo
  python3 postproceso_p10.py --dir-resultados ../resultados_reales
"""

import argparse
import csv
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Parámetros físicos y geométricos exactos (SI)
# ---------------------------------------------------------------------------
L_VIGA = 6.0              # luz entre apoyos [m]
H_ALMA = 1.20             # canto de alma entre planos medios de alas [m]
T_ALMA = 0.006            # espesor del alma [m]
B_ALA = 0.30              # ancho de alas y rigidizadores [m]
T_ALA = 0.020             # espesor de alas [m]
T_RIG = 0.012             # espesor de rigidizadores transversales [m]

E_ACERO = 210.0e9         # módulo de Young [Pa]
NU_ACERO = 0.30           # coeficiente de Poisson [-]
RHO_ACERO = 7850.0        # densidad [kg/m3]
SIGMA_Y = 355.0e6         # límite elástico acero S355 [Pa]
E_TANGENTE = 2.0e9        # módulo tangente ECRO_LINE [Pa]

P_REF = 400.0e3           # carga central de referencia lineal/pandeo [N]
P_MAX_GMNI = 1000.0e3     # carga vertical máxima de la rampa GMNIA [N]

A_PANEL_SIN_RIG = 3.0     # longitud de panel sin rigidizadores intermedios [m]
A_PANEL_CON_RIG = 1.5     # longitud de panel con rigidizadores intermedios [m]


# ---------------------------------------------------------------------------
# Cálculo manual ("número gordo")
# ---------------------------------------------------------------------------
def calcular_pandeo_bryan(a_panel: float) -> Dict[str, float]:
    """Calcula la abolladura por cortante de un panel rectangular de alma."""
    alpha = a_panel / H_ALMA
    if alpha >= 1.0:
        k_tau_art = 5.34 + 4.00 / (alpha ** 2)
        k_tau_emp = 8.98 + 5.60 / (alpha ** 2)
    else:
        k_tau_art = 4.00 + 5.34 / (alpha ** 2)
        k_tau_emp = 5.60 + 8.98 / (alpha ** 2)

    sigma_e = (
        (math.pi ** 2 * E_ACERO)
        / (12.0 * (1.0 - NU_ACERO ** 2))
        * (T_ALMA / H_ALMA) ** 2
    )
    a_w = H_ALMA * T_ALMA
    tau_y = SIGMA_Y / math.sqrt(3.0)
    v_pl = a_w * tau_y

    tau_cr_art = k_tau_art * sigma_e
    v_cr_art = tau_cr_art * a_w
    p_cr_art = 2.0 * v_cr_art
    lam_cr_art = p_cr_art / P_REF

    tau_cr_emp = k_tau_emp * sigma_e
    v_cr_emp = tau_cr_emp * a_w
    p_cr_emp = 2.0 * v_cr_emp
    lam_cr_emp = p_cr_emp / P_REF

    # Eurocódigo 3 (EN 1993-1-5, sec. 5.3): esbeltez reducida y resistencia
    # postpandeo del alma con montante extremo rígido (lambda_w >= 1,08)
    lambda_w = math.sqrt(tau_y / tau_cr_art)
    if lambda_w < 1.08:
        chi_w = min(1.20, 0.83 / max(lambda_w, 1.0e-9))
    else:
        chi_w = 1.37 / (0.70 + lambda_w)
    v_bw_ec3 = chi_w * v_pl
    p_bw_ec3 = 2.0 * v_bw_ec3

    return {
        "a_panel_m": a_panel,
        "alpha": alpha,
        "sigma_e_MPa": sigma_e / 1.0e6,
        "k_tau_art": k_tau_art,
        "tau_cr_art_MPa": tau_cr_art / 1.0e6,
        "V_cr_art_kN": v_cr_art / 1.0e3,
        "P_cr_art_kN": p_cr_art / 1.0e3,
        "lambda_cr_art": lam_cr_art,
        "ratio_Vcr_Vpl": v_cr_art / v_pl,
        "k_tau_emp": k_tau_emp,
        "tau_cr_emp_MPa": tau_cr_emp / 1.0e6,
        "P_cr_emp_kN": p_cr_emp / 1.0e3,
        "lambda_cr_emp": lam_cr_emp,
        "lambda_w_ec3": lambda_w,
        "chi_w_ec3": chi_w,
        "V_bw_ec3_kN": v_bw_ec3 / 1.0e3,
        "P_bw_ec3_kN": p_bw_ec3 / 1.0e3,
    }


def calcular_numero_gordo() -> Dict[str, Any]:
    """Calcula todas las magnitudes analíticas de referencia de la Práctica 10."""
    g_acero = E_ACERO / (2.0 * (1.0 + NU_ACERO))
    a_w = H_ALMA * T_ALMA
    a_f = B_ALA * T_ALA
    a_tot = 2.0 * a_f + a_w

    # Inercia fuerte respecto a Z (geometría de planos medios coherente con DKT)
    i_z = 2.0 * a_f * (0.5 * H_ALMA) ** 2 + (T_ALMA * H_ALMA ** 3) / 12.0
    w_el = i_z / (0.5 * H_ALMA)
    w_pl = a_f * H_ALMA + (T_ALMA * H_ALMA ** 2) / 4.0

    # Respuesta elástica bajo P_ref = 400 kN
    v_ref = 0.5 * P_REF
    m_max = 0.25 * P_REF * L_VIGA
    sigma_xx_ala = m_max / w_el
    tau_med = v_ref / a_w

    # Momento estático en fibra neutra y = 0 para fórmula de Jourawski
    q_z0 = a_f * (0.5 * H_ALMA) + 0.5 * T_ALMA * (0.5 * H_ALMA) ** 2
    tau_max_jour = (v_ref * q_z0) / (i_z * T_ALMA)

    # Flecha en centro de vano según Timoshenko (flexión + cortante)
    w_flex = (P_REF * L_VIGA ** 3) / (48.0 * E_ACERO * i_z)
    w_cort = (P_REF * L_VIGA) / (4.0 * g_acero * a_w)
    w_tim = w_flex + w_cort

    # Capacidades plásticas de la sección (sin abolladura)
    tau_y = SIGMA_Y / math.sqrt(3.0)
    v_pl = a_w * tau_y
    p_pl_v = 2.0 * v_pl
    m_pl = w_pl * SIGMA_Y
    p_pl_m = 4.0 * m_pl / L_VIGA

    # Abolladura elástica sin y con rigidizadores intermedios
    sin_rig = calcular_pandeo_bryan(A_PANEL_SIN_RIG)
    con_rig = calcular_pandeo_bryan(A_PANEL_CON_RIG)
    ganancia_rig_pct = (
        (con_rig["P_cr_art_kN"] - sin_rig["P_cr_art_kN"])
        / sin_rig["P_cr_art_kN"]
        * 100.0
    )

    # Masas de acero (3 vs 5 rigidizadores transversales)
    vol_base = (L_VIGA * H_ALMA * T_ALMA) + (2.0 * L_VIGA * B_ALA * T_ALA)
    vol_un_rig = B_ALA * H_ALMA * T_RIG
    masa_sin_rig = (vol_base + 3.0 * vol_un_rig) * RHO_ACERO
    masa_con_rig = (vol_base + 5.0 * vol_un_rig) * RHO_ACERO
    incremento_masa_pct = (masa_con_rig - masa_sin_rig) / masa_sin_rig * 100.0

    return {
        "G_GPa": g_acero / 1.0e9,
        "esbeltez_alma": H_ALMA / T_ALMA,
        "esbeltez_ala": (0.5 * B_ALA) / T_ALA,
        "A_w_cm2": a_w * 1.0e4,
        "A_tot_cm2": a_tot * 1.0e4,
        "I_z_m4": i_z,
        "W_el_cm3": w_el * 1.0e6,
        "W_pl_cm3": w_pl * 1.0e6,
        "P_ref_kN": P_REF / 1.0e3,
        "V_ref_kN": v_ref / 1.0e3,
        "M_max_kNm": m_max / 1.0e3,
        "sigma_xx_ala_MPa": sigma_xx_ala / 1.0e6,
        "tau_med_MPa": tau_med / 1.0e6,
        "tau_max_jour_MPa": tau_max_jour / 1.0e6,
        "w_flex_mm": w_flex * 1.0e3,
        "w_cort_mm": w_cort * 1.0e3,
        "w_tim_mm": w_tim * 1.0e3,
        "frac_cortante_pct": (w_cort / w_tim) * 100.0,
        "tau_y_MPa": tau_y / 1.0e6,
        "V_pl_kN": v_pl / 1.0e3,
        "P_pl_V_kN": p_pl_v / 1.0e3,
        "M_pl_kNm": m_pl / 1.0e3,
        "P_pl_M_kN": p_pl_m / 1.0e3,
        "masa_sin_rig_kg": masa_sin_rig,
        "masa_con_rig_kg": masa_con_rig,
        "incremento_masa_pct": incremento_masa_pct,
        "sin_rig": sin_rig,
        "con_rig": con_rig,
        "ganancia_rig_pct": ganancia_rig_pct,
    }


# ---------------------------------------------------------------------------
# Lector tolerante de ficheros CSV generados por Code_Aster IMPR_TABLE
# ---------------------------------------------------------------------------
def _convertir_valor(texto: str) -> Any:
    """Convierte una celda CSV a float si es numérica; en otro caso str limpia."""
    limpio = texto.strip()
    if not limpio:
        return ""
    candidato = limpio.replace("D", "E").replace("d", "e")
    try:
        return float(candidato)
    except ValueError:
        return limpio


def leer_tablas_aster(ruta: Path) -> List[List[Dict[str, Any]]]:
    """Lee una o varias tablas apiladas de IMPR_TABLE(FORMAT='TABLEAU', SEPARATEUR=',').

    Tolera líneas de comentario ``#``, líneas en blanco, espacios alrededor de
    las comas y múltiples cabeceras en el mismo fichero ``UNITE=26``.
    """
    tablas = []  # type: List[List[Dict[str, Any]]]
    cabecera = None  # type: Optional[List[str]]
    filas_actuales = []  # type: List[Dict[str, Any]]

    with open(str(ruta), "r", encoding="utf-8", errors="replace") as fh:
        for linea_raw in fh:
            linea = linea_raw.strip()
            if not linea or linea.startswith("#"):
                if filas_actuales:
                    tablas.append(filas_actuales)
                    filas_actuales = []
                cabecera = None
                continue

            partes = [c.strip() for c in next(csv.reader([linea]))]
            if not any(partes):
                continue

            if cabecera is None:
                cabecera = partes
                continue

            # Si se repite una línea de cabecera sin comentario previo
            if partes == cabecera:
                continue

            fila = {}  # type: Dict[str, Any]
            for clave, valor in zip(cabecera, partes):
                fila[clave] = _convertir_valor(valor)
            filas_actuales.append(fila)

    if filas_actuales:
        tablas.append(filas_actuales)
    return tablas


def _todas_filas(tablas: Sequence[Sequence[Dict[str, Any]]]) -> List[Dict[str, Any]]:
    """Aplana la lista de tablas en una única lista de diccionarios de fila."""
    salida = []  # type: List[Dict[str, Any]]
    for tabla in tablas:
        salida.extend(tabla)
    return salida


# ---------------------------------------------------------------------------
# Parseo específico por etapa
# ---------------------------------------------------------------------------
def parsear_lineal(ruta: Path) -> Dict[str, float]:
    """Extrae flecha, reacciones y tensiones clave de resultados_viga_lineal.csv."""
    filas = _todas_filas(leer_tablas_aster(ruta))
    datos = {}  # type: Dict[str, float]

    for fila in filas:
        intitule = str(fila.get("INTITULE", "")).strip()
        if intitule == "flecha_ctr_inf" and "DY" in fila:
            datos["flecha_ctr_inf_mm"] = abs(float(fila["DY"])) * 1.0e3
        elif intitule == "flecha_ctr_alm" and "DY" in fila:
            datos["flecha_ctr_alm_mm"] = abs(float(fila["DY"])) * 1.0e3
        elif intitule == "reac_apoyo_izq" and "DY" in fila:
            datos["reac_izq_kN"] = float(fila["DY"]) / 1.0e3
        elif intitule == "reac_apoyo_der" and "DY" in fila:
            datos["reac_der_kN"] = float(fila["DY"]) / 1.0e3
        elif intitule == "sigm_alma_ctrl":
            if "SIXY" in fila:
                datos["tau_alma_ctrl_MPa"] = abs(float(fila["SIXY"])) / 1.0e6
            if "SIXX" in fila:
                datos["sigx_alma_ctrl_MPa"] = float(fila["SIXX"]) / 1.0e6
        elif intitule == "sixy_alma" and "VALE" in fila:
            ext = str(fila.get("EXTREMA", "")).strip().upper()
            val = abs(float(fila["VALE"])) / 1.0e6
            if ext in ("MAX", "MIN"):
                datos["tau_alma_max_MPa"] = max(datos.get("tau_alma_max_MPa", 0.0), val)
        elif intitule == "sixx_alas" and "VALE" in fila:
            ext = str(fila.get("EXTREMA", "")).strip().upper()
            val = abs(float(fila["VALE"])) / 1.0e6
            if ext in ("MAX", "MIN"):
                datos["sigx_alas_max_MPa"] = max(datos.get("sigx_alas_max_MPa", 0.0), val)
        elif intitule == "vmis_alma" and "VALE" in fila:
            ext = str(fila.get("EXTREMA", "")).strip().upper()
            if ext == "MAX":
                datos["vmis_alma_max_MPa"] = float(fila["VALE"]) / 1.0e6
        elif intitule == "vmis_alas" and "VALE" in fila:
            ext = str(fila.get("EXTREMA", "")).strip().upper()
            if ext == "MAX":
                datos["vmis_alas_max_MPa"] = float(fila["VALE"]) / 1.0e6

    if "reac_izq_kN" in datos and "reac_der_kN" in datos:
        datos["reac_total_kN"] = datos["reac_izq_kN"] + datos["reac_der_kN"]
    return datos


def parsear_pandeo(ruta: Path) -> Dict[str, Any]:
    """Extrae los factores críticos positivos CHAR_CRIT y cargas P_cr de MODE_FLAMB."""
    filas = _todas_filas(leer_tablas_aster(ruta))
    positivos = []  # type: List[Tuple[int, float]]
    todos = []  # type: List[Tuple[int, float]]
    dz_ext_por_modo = {}  # type: Dict[int, float]

    for fila in filas:
        if "CHAR_CRIT" in fila:
            lam = float(fila["CHAR_CRIT"])
            modo = int(round(float(fila.get("NUME_MODE", len(todos) + 1))))
            todos.append((modo, lam))
            if lam > 0.0:
                positivos.append((modo, lam))
        elif str(fila.get("INTITULE", "")).strip() == "dz_alma_ext_mod":
            orden = int(round(float(fila.get("NUME_ORDRE", 0))))
            val = abs(float(fila.get("VALE", 0.0)))
            dz_ext_por_modo[orden] = max(dz_ext_por_modo.get(orden, 0.0), val)

    positivos.sort(key=lambda par: par[1])
    modos_pos = []
    for idx, (modo, lam) in enumerate(positivos[:4], start=1):
        modos_pos.append({
            "orden_positivo": idx,
            "nume_mode": modo,
            "char_crit": lam,
            "P_cr_kN": lam * (P_REF / 1.0e3),
            "V_cr_kN": 0.5 * lam * (P_REF / 1.0e3),
            "dz_max_alma": dz_ext_por_modo.get(modo, 0.0),
        })

    return {
        "n_autovalores_totales": len(todos),
        "n_positivos": len(positivos),
        "modos_positivos": modos_pos,
        "lambda_1": modos_pos[0]["char_crit"] if modos_pos else 0.0,
        "P_cr_1_kN": modos_pos[0]["P_cr_kN"] if modos_pos else 0.0,
    }


def parsear_gmni(ruta: Path) -> Dict[str, Any]:
    """Extrae la curva carga-flecha, abolladura DZ y estado plástico de GMNIA."""
    filas = _todas_filas(leer_tablas_aster(ruta))
    por_inst = {}  # type: Dict[float, Dict[str, float]]

    def _registro(inst_val: float) -> Dict[str, float]:
        clave = round(inst_val, 6)
        if clave not in por_inst:
            por_inst[clave] = {
                "inst": clave,
                "P_kN": clave * (P_MAX_GMNI / 1.0e3),
            }
        return por_inst[clave]

    for fila in filas:
        if "INST" not in fila:
            continue
        inst = float(fila["INST"])
        intitule = str(fila.get("INTITULE", "")).strip()
        reg = _registro(inst)

        if intitule == "nl_flecha_ctr" and "DY" in fila:
            reg["flecha_mm"] = abs(float(fila["DY"])) * 1.0e3
        elif intitule == "nl_dz_ctrl" and "DZ" in fila:
            reg["dz_ctrl_mm"] = abs(float(fila["DZ"])) * 1.0e3
        elif intitule == "dz_alma_ext_nl" and "VALE" in fila:
            val_mm = abs(float(fila["VALE"])) * 1.0e3
            reg["dz_max_alma_mm"] = max(reg.get("dz_max_alma_mm", 0.0), val_mm)
        elif intitule == "vmis_alma_ext_nl" and "VALE" in fila:
            if str(fila.get("EXTREMA", "")).strip().upper() == "MAX":
                reg["vmis_alma_MPa"] = float(fila["VALE"]) / 1.0e6
        elif intitule == "vmis_alas_ext_nl" and "VALE" in fila:
            if str(fila.get("EXTREMA", "")).strip().upper() == "MAX":
                reg["vmis_alas_MPa"] = float(fila["VALE"]) / 1.0e6
        elif intitule == "epsp_alma_ext_nl" and "VALE" in fila:
            if str(fila.get("EXTREMA", "")).strip().upper() == "MAX":
                reg["epsp_max_alma"] = float(fila["VALE"])
        elif intitule == "reac_izq_nl" and "DY" in fila:
            reg["reac_izq_kN"] = float(fila["DY"]) / 1.0e3
        elif intitule == "reac_der_nl" and "DY" in fila:
            reg["reac_der_kN"] = float(fila["DY"]) / 1.0e3

    curva = [por_inst[k] for k in sorted(por_inst.keys())]
    if not curva:
        return {"curva": [], "P_max_kN": 0.0}

    # Rigidez secante inicial (primer paso no nulo) frente al paso final
    paso_ini = None
    for punto in curva:
        if punto["P_kN"] > 1.0 and punto.get("flecha_mm", 0.0) > 1.0e-9:
            paso_ini = punto
            break
    paso_fin = curva[-1]

    k_ini = (
        paso_ini["P_kN"] / paso_ini["flecha_mm"]
        if paso_ini is not None
        else 0.0
    )
    k_fin = (
        paso_fin["P_kN"] / paso_fin["flecha_mm"]
        if paso_fin.get("flecha_mm", 0.0) > 1.0e-9
        else 0.0
    )
    perdida_rigidez_pct = (
        (1.0 - k_fin / k_ini) * 100.0 if k_ini > 0.0 else 0.0
    )

    dz_fin = paso_fin.get("dz_max_alma_mm", paso_fin.get("dz_ctrl_mm", 0.0))
    reac_fin = paso_fin.get("reac_izq_kN", 0.0) + paso_fin.get("reac_der_kN", 0.0)

    # Estimación del nivel de carga de inicio de abolladura marcada (|DZ| >= 0,5 t_w = 3 mm)
    p_umbral_dz = None
    for punto in curva:
        dz_p = punto.get("dz_max_alma_mm", punto.get("dz_ctrl_mm", 0.0))
        if dz_p >= 0.5 * (T_ALMA * 1.0e3):
            p_umbral_dz = punto["P_kN"]
            break

    return {
        "n_pasos": len(curva),
        "curva": curva,
        "P_max_kN": paso_fin["P_kN"],
        "flecha_max_mm": paso_fin.get("flecha_mm", 0.0),
        "dz_ctrl_max_mm": paso_fin.get("dz_ctrl_mm", 0.0),
        "dz_alma_max_mm": dz_fin,
        "ratio_dz_tw": dz_fin / (T_ALMA * 1.0e3),
        "vmis_alma_max_MPa": paso_fin.get("vmis_alma_MPa", 0.0),
        "vmis_alas_max_MPa": paso_fin.get("vmis_alas_MPa", 0.0),
        "epsp_max_alma": paso_fin.get("epsp_max_alma", 0.0),
        "reac_total_fin_kN": reac_fin,
        "k_ini_kN_mm": k_ini,
        "k_fin_kN_mm": k_fin,
        "perdida_rigidez_pct": perdida_rigidez_pct,
        "P_dz_medio_tw_kN": p_umbral_dz,
    }


# ---------------------------------------------------------------------------
# Datos sintéticos coherentes para modo --demo
# ---------------------------------------------------------------------------
def generar_datos_demo(ref: Dict[str, Any]) -> Dict[str, Any]:
    """Construye un conjunto realista de resultados para demostración sin CSV."""
    lineal = {
        "flecha_ctr_inf_mm": 2.66,
        "flecha_ctr_alm_mm": 2.65,
        "reac_izq_kN": 200.00,
        "reac_der_kN": 200.00,
        "reac_total_kN": 400.00,
        "tau_alma_ctrl_MPa": 29.85,
        "sigx_alma_ctrl_MPa": 0.00,
        "tau_alma_max_MPa": 31.10,
        "sigx_alas_max_MPa": 70.20,
        "vmis_alma_max_MPa": 54.80,
        "vmis_alas_max_MPa": 70.50,
    }

    # Factores críticos ilustrativos entre cota articulada y cota empotrada
    pandeo_sin = {
        "n_autovalores_totales": 8,
        "n_positivos": 4,
        "modos_positivos": [
            {"orden_positivo": 1, "nume_mode": 1, "char_crit": 1.240, "P_cr_kN": 496.0, "V_cr_kN": 248.0, "dz_max_alma": 1.0},
            {"orden_positivo": 2, "nume_mode": 3, "char_crit": 1.265, "P_cr_kN": 506.0, "V_cr_kN": 253.0, "dz_max_alma": 1.0},
            {"orden_positivo": 3, "nume_mode": 5, "char_crit": 1.540, "P_cr_kN": 616.0, "V_cr_kN": 308.0, "dz_max_alma": 1.0},
            {"orden_positivo": 4, "nume_mode": 7, "char_crit": 1.580, "P_cr_kN": 632.0, "V_cr_kN": 316.0, "dz_max_alma": 1.0},
        ],
        "lambda_1": 1.240,
        "P_cr_1_kN": 496.0,
    }
    pandeo_con = {
        "n_autovalores_totales": 8,
        "n_positivos": 4,
        "modos_positivos": [
            {"orden_positivo": 1, "nume_mode": 1, "char_crit": 1.685, "P_cr_kN": 674.0, "V_cr_kN": 337.0, "dz_max_alma": 1.0},
            {"orden_positivo": 2, "nume_mode": 3, "char_crit": 1.705, "P_cr_kN": 682.0, "V_cr_kN": 341.0, "dz_max_alma": 1.0},
            {"orden_positivo": 3, "nume_mode": 5, "char_crit": 1.920, "P_cr_kN": 768.0, "V_cr_kN": 384.0, "dz_max_alma": 1.0},
            {"orden_positivo": 4, "nume_mode": 7, "char_crit": 1.950, "P_cr_kN": 780.0, "V_cr_kN": 390.0, "dz_max_alma": 1.0},
        ],
        "lambda_1": 1.685,
        "P_cr_1_kN": 674.0,
    }

    # Curva GMNIA sintética en 6 hitos (0 -> 1000 kN)
    p_cr_demo = pandeo_con["P_cr_1_kN"]
    k_lin = ref["P_ref_kN"] / ref["w_tim_mm"]  # ~149 kN/mm
    curva = []
    for inst in (0.0, 0.2, 0.4, 0.6, 0.72, 0.84, 1.0):
        p_kn = inst * (P_MAX_GMNI / 1.0e3)
        if p_kn <= p_cr_demo:
            flecha = p_kn / k_lin
            dz_mm = 0.9 * inst / max(1.0 - 0.75 * (p_kn / p_cr_demo), 0.18)
        else:
            exceso = p_kn - p_cr_demo
            flecha = p_cr_demo / k_lin + exceso / (0.68 * k_lin)
            dz_mm = 4.2 + 17.5 * math.sqrt(exceso / (1000.0 - p_cr_demo))
        vmis_alma = min(365.0, 125.0 * inst + (160.0 * max(0.0, inst - 0.65) / 0.35))
        epsp = max(0.0, (vmis_alma - 355.0) / 2000.0)
        curva.append({
            "inst": inst,
            "P_kN": p_kn,
            "flecha_mm": flecha,
            "dz_ctrl_mm": 0.92 * dz_mm,
            "dz_max_alma_mm": dz_mm,
            "vmis_alma_MPa": vmis_alma,
            "vmis_alas_MPa": 173.6 * inst,
            "epsp_max_alma": epsp,
            "reac_izq_kN": 0.5 * p_kn,
            "reac_der_kN": 0.5 * p_kn,
        })

    paso_ini = curva[1]
    paso_fin = curva[-1]
    k_ini = paso_ini["P_kN"] / paso_ini["flecha_mm"]
    k_fin = paso_fin["P_kN"] / paso_fin["flecha_mm"]
    gmni = {
        "n_pasos": len(curva),
        "curva": curva,
        "P_max_kN": paso_fin["P_kN"],
        "flecha_max_mm": paso_fin["flecha_mm"],
        "dz_ctrl_max_mm": paso_fin["dz_ctrl_mm"],
        "dz_alma_max_mm": paso_fin["dz_max_alma_mm"],
        "ratio_dz_tw": paso_fin["dz_max_alma_mm"] / (T_ALMA * 1.0e3),
        "vmis_alma_max_MPa": paso_fin["vmis_alma_MPa"],
        "vmis_alas_max_MPa": paso_fin["vmis_alas_MPa"],
        "epsp_max_alma": paso_fin["epsp_max_alma"],
        "reac_total_fin_kN": paso_fin["P_kN"],
        "k_ini_kN_mm": k_ini,
        "k_fin_kN_mm": k_fin,
        "perdida_rigidez_pct": (1.0 - k_fin / k_ini) * 100.0,
        "P_dz_medio_tw_kN": 600.0,
    }
    return {
        "lineal": lineal,
        "pandeo_sin_rig": pandeo_sin,
        "pandeo_con_rig": pandeo_con,
        "gmni": gmni,
    }


# ---------------------------------------------------------------------------
# Informe de contraste en texto claro
# ---------------------------------------------------------------------------
def formatear_informe(
    ref: Dict[str, Any],
    lineal: Optional[Dict[str, float]] = None,
    pandeo_sin: Optional[Dict[str, Any]] = None,
    pandeo_con: Optional[Dict[str, Any]] = None,
    gmni: Optional[Dict[str, Any]] = None,
    modo_demo: bool = False,
) -> str:
    """Genera el informe completo de verificación y contraste de la Práctica 10."""
    lineas = []
    lineas.append("======================================================================")
    titulo = "PRÁCTICA 10: VIGA ARMADA DE ALMA ESBELTA (DKT 3D, MODE_FLAMB, GMNIA)"
    if modo_demo:
        titulo += " [MODO DEMO]"
    lineas.append(titulo)
    lineas.append("======================================================================")

    # 1. Número gordo
    lineas.append("\n1. CÁLCULO MANUAL (NÚMERO GORDO - ACERO S355)")
    lineas.append(
        "   Geometría: L = {0:.2f} m | h_w = {1:.2f} m | t_w = {2:.1f} mm "
        "(h_w/t_w = {3:.0f}, Clase 4)".format(
            L_VIGA, H_ALMA, T_ALMA * 1.0e3, ref["esbeltez_alma"]
        )
    )
    lineas.append(
        "   Alas:      b_f = {0:.2f} m | t_f = {1:.1f} mm (c_f/t_f = {2:.1f}) | "
        "t_s = {3:.1f} mm".format(
            B_ALA, T_ALA * 1.0e3, ref["esbeltez_ala"], T_RIG * 1.0e3
        )
    )
    lineas.append(
        "   Sección:   I_z = {0:.6f} m4 | W_el = {1:.0f} cm3 | A_w = {2:.1f} cm2".format(
            ref["I_z_m4"], ref["W_el_cm3"], ref["A_w_cm2"]
        )
    )
    lineas.append(
        "   Bajo P_ref = {0:.0f} kN (V = {1:.0f} kN, M = {2:.0f} kN·m):".format(
            ref["P_ref_kN"], ref["V_ref_kN"], ref["M_max_kNm"]
        )
    )
    lineas.append(
        "     w_flex = {0:.3f} mm | w_cort = {1:.3f} mm ({2:.1f} %) | "
        "w_Timoshenko = {3:.3f} mm".format(
            ref["w_flex_mm"],
            ref["w_cort_mm"],
            ref["frac_cortante_pct"],
            ref["w_tim_mm"],
        )
    )
    lineas.append(
        "     sigma_xx,ala = {0:.2f} MPa ({1:.1f} % sigma_y) | "
        "tau_med = {2:.2f} MPa | tau_Jourawski = {3:.2f} MPa".format(
            ref["sigma_xx_ala_MPa"],
            ref["sigma_xx_ala_MPa"] / (SIGMA_Y / 1.0e6) * 100.0,
            ref["tau_med_MPa"],
            ref["tau_max_jour_MPa"],
        )
    )
    lineas.append(
        "   Capacidad plástica sin abolladura: V_pl = {0:.1f} kN (P_pl,V = {1:.1f} kN) | "
        "P_pl,M = {2:.1f} kN".format(
            ref["V_pl_kN"], ref["P_pl_V_kN"], ref["P_pl_M_kN"]
        )
    )

    sr = ref["sin_rig"]
    cr = ref["con_rig"]
    lineas.append("   Abolladura elástica Bryan/Timoshenko (bordes articulados vs empotrados):")
    lineas.append(
        "     Sin rig. interm. (alpha={0:.2f}): k_tau={1:.2f} | tau_cr={2:.2f} MPa | "
        "V_cr={3:.1f} kN | P_cr={4:.1f} kN ({5:.1f} % V_pl) [cota emp: {6:.1f} kN]".format(
            sr["alpha"],
            sr["k_tau_art"],
            sr["tau_cr_art_MPa"],
            sr["V_cr_art_kN"],
            sr["P_cr_art_kN"],
            sr["ratio_Vcr_Vpl"] * 100.0,
            sr["P_cr_emp_kN"],
        )
    )
    lineas.append(
        "     Con rig. interm. (alpha={0:.2f}): k_tau={1:.2f} | tau_cr={2:.2f} MPa | "
        "V_cr={3:.1f} kN | P_cr={4:.1f} kN ({5:.1f} % V_pl) [cota emp: {6:.1f} kN]".format(
            cr["alpha"],
            cr["k_tau_art"],
            cr["tau_cr_art_MPa"],
            cr["V_cr_art_kN"],
            cr["P_cr_art_kN"],
            cr["ratio_Vcr_Vpl"] * 100.0,
            cr["P_cr_emp_kN"],
        )
    )
    lineas.append(
        "     Ganancia analítica por rigidizadores: +{0:.1f} % en P_cr "
        "con solo +{1:.1f} % de masa de acero ({2:.1f} -> {3:.1f} kg)".format(
            ref["ganancia_rig_pct"],
            ref["incremento_masa_pct"],
            ref["masa_sin_rig_kg"],
            ref["masa_con_rig_kg"],
        )
    )
    lineas.append(
        "     Reserva postpandeo EC3 (EN 1993-1-5): "
        "sin rig P_bw = {0:.1f} kN (lambda_w={1:.2f}, chi_w={2:.3f}) | "
        "con rig P_bw = {3:.1f} kN (lambda_w={4:.2f}, chi_w={5:.3f})".format(
            sr["P_bw_ec3_kN"],
            sr["lambda_w_ec3"],
            sr["chi_w_ec3"],
            cr["P_bw_ec3_kN"],
            cr["lambda_w_ec3"],
            cr["chi_w_ec3"],
        )
    )

    # 2. Etapa 1: Estática lineal DKT
    if lineal is not None:
        lineas.append("\n2. ETAPA 1 - ESTÁTICA LINEAL DKT 3D (P_ref = 400 kN)")
        w_fem = lineal.get("flecha_ctr_inf_mm", 0.0)
        err_w = (w_fem - ref["w_tim_mm"]) / ref["w_tim_mm"] * 100.0
        lineas.append(
            "   Flecha centro_inf: MEF = {0:.3f} mm vs Timoshenko = {1:.3f} mm "
            "(dif = {2:+.2f} %)".format(w_fem, ref["w_tim_mm"], err_w)
        )
        if "reac_total_kN" in lineal:
            lineas.append(
                "   Equilibrio vertical: R_izq = {0:.2f} kN + R_der = {1:.2f} kN "
                "= {2:.2f} kN (P_ref = {3:.2f} kN)".format(
                    lineal.get("reac_izq_kN", 0.0),
                    lineal.get("reac_der_kN", 0.0),
                    lineal["reac_total_kN"],
                    ref["P_ref_kN"],
                )
            )
        if "tau_alma_ctrl_MPa" in lineal:
            err_tau = (
                (lineal["tau_alma_ctrl_MPa"] - ref["tau_max_jour_MPa"])
                / ref["tau_max_jour_MPa"]
                * 100.0
            )
            lineas.append(
                "   Cortante centro alma: MEF = {0:.2f} MPa vs Jourawski = {1:.2f} MPa "
                "(dif = {2:+.2f} %)".format(
                    lineal["tau_alma_ctrl_MPa"], ref["tau_max_jour_MPa"], err_tau
                )
            )
        if "sigx_alas_max_MPa" in lineal:
            lineas.append(
                "   Tensión máx. alas:    MEF = {0:.2f} MPa vs Navier = {1:.2f} MPa | "
                "VMIS máx. alma = {2:.2f} MPa".format(
                    lineal["sigx_alas_max_MPa"],
                    ref["sigma_xx_ala_MPa"],
                    lineal.get("vmis_alma_max_MPa", 0.0),
                )
            )

    # 3. Etapa 2: Pandeo lineal MODE_FLAMB
    if pandeo_sin is not None or pandeo_con is not None:
        lineas.append("\n3. ETAPA 2 - MODOS DE ABOLLADURA LINEAL (MODE_FLAMB)")
        for etiqueta, pdata, pref in (
            ("Sin rigidizadores intermedios", pandeo_sin, sr),
            ("Con rigidizadores intermedios", pandeo_con, cr),
        ):
            if pdata is None:
                continue
            lineas.append("   {0}:".format(etiqueta))
            for m in pdata["modos_positivos"]:
                lineas.append(
                    "     Modo +{0} (NUME_MODE={1}): CHAR_CRIT = {2:.4f} -> "
                    "P_cr = {3:.1f} kN (V_cr = {4:.1f} kN)".format(
                        m["orden_positivo"],
                        m["nume_mode"],
                        m["char_crit"],
                        m["P_cr_kN"],
                        m["V_cr_kN"],
                    )
                )
            p1 = pdata["P_cr_1_kN"]
            if p1 > 0.0:
                ratio_art = p1 / pref["P_cr_art_kN"]
                ratio_vpl = p1 / ref["P_pl_V_kN"] * 100.0
                lineas.append(
                    "     Contraste Modo 1: P_cr,MEF / P_cr,Bryan(art) = {0:.2f} "
                    "(efecto empotramiento elástico de alas) | {1:.1f} % de P_pl,V".format(
                        ratio_art, ratio_vpl
                    )
                )

        if pandeo_sin is not None and pandeo_con is not None:
            p_sin = pandeo_sin["P_cr_1_kN"]
            p_con = pandeo_con["P_cr_1_kN"]
            if p_sin > 0.0:
                gan_fem = (p_con - p_sin) / p_sin * 100.0
                lineas.append(
                    "   Efecto de los rigidizadores en MEF: P_cr pasa de {0:.1f} kN "
                    "a {1:.1f} kN ({2:+.1f} %)".format(p_sin, p_con, gan_fem)
                )

    # 4. Etapa 3: Postpandeo GMNIA
    if gmni is not None and gmni.get("curva"):
        lineas.append("\n4. ETAPA 3 - POSTPANDEO NO LINEAL GMNIA (CON RIGIDIZADORES)")
        lineas.append(
            "   Carga máxima alcanzada: P_max = {0:.1f} kN (reacción = {1:.1f} kN)".format(
                gmni["P_max_kN"], gmni["reac_total_fin_kN"]
            )
        )
        lineas.append(
            "   Flecha final centro_inf: |u_y| = {0:.2f} mm | "
            "Rigidez secante: {1:.1f} -> {2:.1f} kN/mm (pérdida {3:.1f} %)".format(
                gmni["flecha_max_mm"],
                gmni["k_ini_kN_mm"],
                gmni["k_fin_kN_mm"],
                gmni["perdida_rigidez_pct"],
            )
        )
        lineas.append(
            "   Abolladura fuera del plano en alma: |u_z|_max = {0:.2f} mm "
            "({1:.2f} * t_w) | centro panel = {2:.2f} mm".format(
                gmni["dz_alma_max_mm"],
                gmni["ratio_dz_tw"],
                gmni["dz_ctrl_max_mm"],
            )
        )
        lineas.append(
            "   Tensiones finales: VMIS_alma = {0:.1f} MPa | VMIS_alas = {1:.1f} MPa | "
            "eps_p,max(alma) = {2:.4e}".format(
                gmni["vmis_alma_max_MPa"],
                gmni["vmis_alas_max_MPa"],
                gmni["epsp_max_alma"],
            )
        )
        p_cr_ref = (
            pandeo_con["P_cr_1_kN"]
            if (pandeo_con is not None and pandeo_con.get("P_cr_1_kN", 0.0) > 0.0)
            else cr["P_cr_art_kN"]
        )
        lineas.append(
            "   Reserva postpandeo verificada: P_max / P_cr = {0:.2f} "
            "(P_max / P_cr,Bryan = {1:.2f})".format(
                gmni["P_max_kN"] / p_cr_ref,
                gmni["P_max_kN"] / cr["P_cr_art_kN"],
            )
        )

    lineas.append("======================================================================")
    return "\n".join(lineas)


# ---------------------------------------------------------------------------
# Interfaz de línea de comandos
# ---------------------------------------------------------------------------
def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Postproceso y contraste analítico de la Práctica 10 "
            "(viga armada metálica de alma esbelta, Code_Aster v16.5)."
        )
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        help="ejecuta con datos sintéticos coherentes sin requerir CSV reales",
    )
    parser.add_argument(
        "--dir-resultados",
        type=str,
        default=None,
        help="directorio que contiene los CSV exportados en UNITE=26",
    )
    parser.add_argument("--lineal", type=str, default=None, help="CSV de etapa lineal")
    parser.add_argument("--pandeo-sin-rig", type=str, default=None, help="CSV de pandeo sin rigidizadores")
    parser.add_argument("--pandeo-con-rig", type=str, default=None, help="CSV de pandeo con rigidizadores")
    parser.add_argument("--gmni", type=str, default=None, help="CSV de curva GMNIA")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _parser().parse_args(argv)
    ref = calcular_numero_gordo()

    if args.demo:
        demo = generar_datos_demo(ref)
        print(
            formatear_informe(
                ref,
                lineal=demo["lineal"],
                pandeo_sin=demo["pandeo_sin_rig"],
                pandeo_con=demo["pandeo_con_rig"],
                gmni=demo["gmni"],
                modo_demo=True,
            )
        )
        return 0

    base = Path(args.dir_resultados) if args.dir_resultados else None

    def _resolver(ruta_ind: Optional[str], nombre_def: str) -> Optional[Path]:
        if ruta_ind:
            return Path(ruta_ind)
        if base is not None:
            cand = base / nombre_def
            if cand.exists():
                return cand
        return None

    r_lin = _resolver(args.lineal, "resultados_viga_lineal.csv")
    r_psin = _resolver(args.pandeo_sin_rig, "resultados_pandeo_sin_rig.csv")
    r_pcon = _resolver(args.pandeo_con_rig, "resultados_pandeo_con_rig.csv")
    r_gmni = _resolver(args.gmni, "curva_gmni_viga.csv")

    d_lin = parsear_lineal(r_lin) if r_lin else None
    d_psin = parsear_pandeo(r_psin) if r_psin else None
    d_pcon = parsear_pandeo(r_pcon) if r_pcon else None
    d_gmni = parsear_gmni(r_gmni) if r_gmni else None

    print(
        formatear_informe(
            ref,
            lineal=d_lin,
            pandeo_sin=d_psin,
            pandeo_con=d_pcon,
            gmni=d_gmni,
            modo_demo=False,
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
