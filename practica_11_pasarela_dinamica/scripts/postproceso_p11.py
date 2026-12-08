#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Postproceso y verificacion analitica de la Practica 11 (Pasarela peatonal mixta).

Compara las cuatro etapas del flujo de calculo:
1. Numero gordo a mano (Euler-Bernoulli / Timoshenko, masa modal M1*,
   aceleracion resonante peatonal y diseno optimo del TMD segun Den Hartog).
2. Modelo estatico lineal (``pasarela_estatico.comm``, UNITE=26): flecha de
   sobrecarga frente a L/500, flecha total, reacciones y momento en vigas.
3. Modelo modal y armonico sin TMD (``pasarela_modal_dinamico.comm``, UNITE=26/27):
   frecuencias propias, masa modal M1* y pico de aceleracion |a_z(f)| en centro.
4. Modelo dinamico con TMD (``pasarela_tmd.comm``, UNITE=26/27): desdoblamiento
   modal (f1a, f1b), atenuacion del pico de aceleracion y recorrido de la masa.

Dependencias: exclusivamente biblioteca estandar de Python 3.

Ejecucion:
- Modo demostracion (datos sinteticos de referencia analitica):
  ``python3 postproceso_p11.py --demo``
- Modo real sobre carpeta con CSV exportados por Code_Aster:
  ``python3 postproceso_p11.py --dir ./resultados``
"""

import argparse
import csv
import math
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Constantes fisicas y geometricas canonicas (unidades SI)
# ---------------------------------------------------------------------------
L_VANO = 32.0
W_TABLERO = 3.0
H_LOSA = 0.14
L_TMD = 0.50

E_C = 30.0e9
NU_C = 0.20
RHO_C = 2500.0

E_S = 210.0e9
NU_S = 0.30
RHO_S = 7850.0
G_GRAV = 9.81

H_VIGA = 1.15
B_ALA = 0.32
T_ALA = 0.025
T_ALMA = 0.012

Q_SC_AREA = 4000.0       # sobrecarga peatonal uniforme [N/m2]
XI_ESTRUCT = 0.01        # amortiguamiento estructural (1.0 %)
F0_PEATON = 2500.0       # amplitud armonica peatonal en centro [N]
MU_TMD = 0.05            # relacion de masas m_TMD / M1*

# Umbrales de confort vertical Setra / HiVoSS [m/s2]
LIM_CONFORT_MAX = 0.50   # Clase 1: confort maximo (< 0.5 m/s2)
LIM_CONFORT_MED = 1.00   # Clase 2: confort medio (0.5 - 1.0 m/s2)
LIM_EUROCODE_VERT = 0.70 # Criterio habitual Eurocodigo / EN 1990 (< 0.7 m/s2)
LIM_CONFORT_MIN = 2.50   # Clase 3: confort minimo (1.0 - 2.5 m/s2; > 2.5 inaceptable)


# ---------------------------------------------------------------------------
# Calculo analitico exacto ("numero gordo")
# ---------------------------------------------------------------------------
def clasificar_confort_setra(a_max: float) -> str:
    """Clasifica la aceleracion vertical maxima segun Setra / HiVoSS."""
    if a_max < LIM_CONFORT_MAX:
        return "Clase 1 - Confort maximo (< 0.50 m/s2)"
    if a_max < LIM_EUROCODE_VERT:
        return "Clase 2 - Confort medio / Aceptable EC0 (< 0.70 m/s2)"
    if a_max < LIM_CONFORT_MED:
        return "Clase 2 - Confort medio (> 0.70 m/s2, revisar EC0)"
    if a_max < LIM_CONFORT_MIN:
        return "Clase 3 - Confort minimo (1.00 - 2.50 m/s2)"
    return "Clase 4 - Inaceptable (> 2.50 m/s2)"


def evaluar_frf_1dof(
    freqs: Sequence[float],
    m1: float,
    k1: float,
    c1: float,
    f0: float,
) -> List[Tuple[float, float, float]]:
    """Evalua la FRF analitica de 1 GDL: devuelve [(f, |a(f)|, |u(f)|), ...]."""
    salida = []  # type: List[Tuple[float, float, float]]
    for freq in freqs:
        omega = 2.0 * math.pi * freq
        z_imp = complex(k1 - m1 * (omega ** 2), omega * c1)
        u_amp = abs(f0 / z_imp)
        a_amp = (omega ** 2) * u_amp
        salida.append((freq, a_amp, u_amp))
    return salida


def evaluar_frf_2dof(
    freqs: Sequence[float],
    m1: float,
    k1: float,
    c1: float,
    m2: float,
    k2: float,
    c2: float,
    f0: float,
) -> List[Tuple[float, float, float, float]]:
    """Evalua la FRF analitica 2 GDL (estructura + TMD).

    Devuelve lista de tuplas ``(f, |a1(f)|, |u1(f)|, |u2(f)|)``.
    """
    salida = []  # type: List[Tuple[float, float, float, float]]
    for freq in freqs:
        omega = 2.0 * math.pi * freq
        z11 = complex(k1 + k2 - m1 * (omega ** 2), omega * (c1 + c2))
        z12 = complex(-k2, -omega * c2)
        z22 = complex(k2 - m2 * (omega ** 2), omega * c2)
        det = z11 * z22 - z12 * z12
        u1 = f0 * z22 / det
        u2 = -f0 * z12 / det
        u1_amp = abs(u1)
        u2_amp = abs(u2)
        a1_amp = (omega ** 2) * u1_amp
        salida.append((freq, a1_amp, u1_amp, u2_amp))
    return salida


def calcular_analitico() -> Dict[str, float]:
    """Calcula todas las magnitudes analiticas de referencia de la Practica 11."""
    # Seccion de una viga armada doble T
    h_alma = H_VIGA - 2.0 * T_ALA
    a_v = 2.0 * B_ALA * T_ALA + h_alma * T_ALMA
    d_ala = 0.5 * (H_VIGA - T_ALA)
    iy_v = (
        2.0 * (B_ALA * (T_ALA ** 3) / 12.0 + B_ALA * T_ALA * (d_ala ** 2))
        + T_ALMA * (h_alma ** 3) / 12.0
    )
    iz_v = 2.0 * (T_ALA * (B_ALA ** 3) / 12.0) + h_alma * (T_ALMA ** 3) / 12.0
    jx_v = (2.0 * B_ALA * (T_ALA ** 3) + h_alma * (T_ALMA ** 3)) / 3.0
    a_sz = h_alma * T_ALMA
    a_sy = (5.0 / 6.0) * (2.0 * B_ALA * T_ALA)
    ay_v = a_v / a_sy
    az_v = a_v / a_sz

    # Masas y rigideces
    m_losa = RHO_C * W_TABLERO * H_LOSA
    m_viga = RHO_S * a_v
    m_tot = m_losa + 2.0 * m_viga
    masa_total = m_tot * L_VANO
    m1_star = 0.5 * m_tot * L_VANO

    i_losa = W_TABLERO * (H_LOSA ** 3) / 12.0
    ei_losa = E_C * i_losa
    ei_vigas = 2.0 * E_S * iy_v
    ei_tot = ei_vigas + ei_losa

    g_s = E_S / (2.0 * (1.0 + NU_S))
    ga_tot = 2.0 * g_s * a_sz

    # Estatico
    q_pp = m_tot * G_GRAV
    q_sc = Q_SC_AREA * W_TABLERO
    q_tot = q_pp + q_sc
    w_sc_eb = 5.0 * q_sc * (L_VANO ** 4) / (384.0 * ei_tot)
    w_sc_timo = w_sc_eb + q_sc * (L_VANO ** 2) / (8.0 * ga_tot)
    w_pp_eb = 5.0 * q_pp * (L_VANO ** 4) / (384.0 * ei_tot)
    w_tot_eb = 5.0 * q_tot * (L_VANO ** 4) / (384.0 * ei_tot)
    w_tot_timo = w_tot_eb + q_tot * (L_VANO ** 2) / (8.0 * ga_tot)
    w_lim_500 = L_VANO / 500.0
    r_apoyo_tot = 0.5 * q_tot * L_VANO
    m_max_tot = q_tot * (L_VANO ** 2) / 8.0
    m_viga_tot = 0.5 * (ei_vigas / ei_tot) * m_max_tot
    sigma_viga_max = m_viga_tot * (0.5 * H_VIGA) / iy_v

    # Modal fundamental y Rayleigh (Code_Aster: C = alpha*K + beta*M)
    f1_eb = (math.pi / (2.0 * (L_VANO ** 2))) * math.sqrt(ei_tot / m_tot)
    phi_s = ((math.pi / L_VANO) ** 2) * ei_tot / ga_tot
    f1_timo = f1_eb / math.sqrt(1.0 + phi_s)
    omega1 = 2.0 * math.pi * f1_timo
    k1_star = m1_star * (omega1 ** 2)
    c1_star = 2.0 * XI_ESTRUCT * m1_star * omega1
    amor_alpha = XI_ESTRUCT / omega1
    amor_beta = XI_ESTRUCT * omega1

    # Resonancia sin TMD
    a_res_sin_tmd = F0_PEATON / (2.0 * XI_ESTRUCT * m1_star)
    u_res_sin_tmd = a_res_sin_tmd / (omega1 ** 2)

    # TMD optimo segun Den Hartog
    m_tmd = MU_TMD * m1_star
    f_tmd = f1_timo / (1.0 + MU_TMD)
    omega_tmd = 2.0 * math.pi * f_tmd
    k_tmd = m_tmd * (omega_tmd ** 2)
    xi_tmd = math.sqrt(3.0 * MU_TMD / (8.0 * (1.0 + MU_TMD)))
    c_tmd = 2.0 * xi_tmd * m_tmd * omega_tmd

    # Frecuencias desdobladas no amortiguadas (sistema 2 GDL)
    r_opt = 1.0 / (1.0 + MU_TMD)
    coef_b = 1.0 + (1.0 + MU_TMD) * (r_opt ** 2)
    disc = math.sqrt((coef_b ** 2) - 4.0 * (r_opt ** 2))
    f_split_1 = f1_timo * math.sqrt(0.5 * (coef_b - disc))
    f_split_2 = f1_timo * math.sqrt(0.5 * (coef_b + disc))

    # Pico exacto 2 GDL amortiguado en [1.0, 3.0] Hz (malla fina df = 0.002 Hz)
    freqs_finas = [1.0 + 0.002 * i for i in range(1001)]
    frf_2 = evaluar_frf_2dof(
        freqs_finas, m1_star, k1_star, c1_star, m_tmd, k_tmd, c_tmd, F0_PEATON
    )
    pico_2 = max(frf_2, key=lambda fila: fila[1])
    a_max_con_tmd = pico_2[1]
    f_pico_con_tmd = pico_2[0]
    u_max_centro_tmd = max(fila[2] for fila in frf_2)
    u_max_masa_tmd = max(fila[3] for fila in frf_2)
    factor_reduccion = a_res_sin_tmd / a_max_con_tmd

    return {
        "A_viga": a_v,
        "IY_viga": iy_v,
        "IZ_viga": iz_v,
        "JX_viga": jx_v,
        "AY_viga": ay_v,
        "AZ_viga": az_v,
        "m_losa": m_losa,
        "m_viga": m_viga,
        "m_tot": m_tot,
        "M_tot": masa_total,
        "M1_star": m1_star,
        "K1_star": k1_star,
        "C1_star": c1_star,
        "EI_losa": ei_losa,
        "EI_vigas": ei_vigas,
        "EI_tot": ei_tot,
        "q_pp": q_pp,
        "q_sc": q_sc,
        "q_tot": q_tot,
        "w_sc_eb": w_sc_eb,
        "w_sc_timo": w_sc_timo,
        "w_pp_eb": w_pp_eb,
        "w_tot_eb": w_tot_eb,
        "w_tot_timo": w_tot_timo,
        "w_lim_500": w_lim_500,
        "R_apoyo_tot": r_apoyo_tot,
        "M_max_tot": m_max_tot,
        "M_viga_tot": m_viga_tot,
        "sigma_viga_max": sigma_viga_max,
        "f1_eb": f1_eb,
        "f1_timo": f1_timo,
        "omega1": omega1,
        "AMOR_ALPHA": amor_alpha,
        "AMOR_BETA": amor_beta,
        "a_res_sin_tmd": a_res_sin_tmd,
        "u_res_sin_tmd": u_res_sin_tmd,
        "mu_tmd": MU_TMD,
        "m_tmd": m_tmd,
        "f_tmd": f_tmd,
        "k_tmd": k_tmd,
        "xi_tmd": xi_tmd,
        "c_tmd": c_tmd,
        "f_split_1": f_split_1,
        "f_split_2": f_split_2,
        "a_max_con_tmd": a_max_con_tmd,
        "f_pico_con_tmd": f_pico_con_tmd,
        "u_max_centro_tmd": u_max_centro_tmd,
        "u_max_masa_tmd": u_max_masa_tmd,
        "factor_reduccion": factor_reduccion,
    }


# ---------------------------------------------------------------------------
# Lectura tolerante de ficheros CSV generados por IMPR_TABLE en Code_Aster
# ---------------------------------------------------------------------------
def _parsear_float(texto: str) -> Optional[float]:
    """Convierte un valor numerico de Code_Aster (acepta D/E y espacios)."""
    limpio = texto.strip().replace("D", "E").replace("d", "e")
    if not limpio or limpio == "-":
        return None
    try:
        return float(limpio)
    except ValueError:
        return None


def leer_bloques_code_aster(ruta: Path) -> List[List[Dict[str, str]]]:
    """Lee uno o varios bloques tabulares de un CSV exportado por IMPR_TABLE.

    Tolera lineas de comentario ``#``, lineas vacias, espacios alrededor de las
    comas y multiples tablas concatenadas en una misma unidad logica.
    """
    bloques = []  # type: List[List[Dict[str, str]]]
    cabecera_actual = None  # type: Optional[List[str]]
    filas_actuales = []  # type: List[Dict[str, str]]

    with ruta.open("r", encoding="utf-8", errors="replace") as fh:
        for linea in fh:
            cruda = linea.strip()
            if not cruda:
                continue
            if cruda.startswith("#"):
                # Una linea de comentario marca inicio de un nuevo bloque tabular
                if cabecera_actual is not None and filas_actuales:
                    bloques.append(filas_actuales)
                    cabecera_actual = None
                    filas_actuales = []
                continue

            campos = [c.strip() for c in next(csv.reader([cruda]))]
            if not any(campos):
                continue

            # Detecta si la linea es una cabecera (contiene nombres de columnas conocidos)
            es_cabecera = (
                cabecera_actual is None
                or "INTITULE" in campos
                or "FREQ" in campos
                or "NUME_ORDRE" in campos
            )
            if es_cabecera and any(
                c in ("INTITULE", "FREQ", "NUME_ORDRE", "NUME_MODE", "RESU", "NOEUD")
                for c in campos
            ):
                if cabecera_actual is not None and filas_actuales:
                    bloques.append(filas_actuales)
                    filas_actuales = []
                cabecera_actual = campos
                continue

            if cabecera_actual is None:
                cabecera_actual = campos
                continue

            # Asegura emparejamiento aunque sobren o falten columnas al final
            fila = {}  # type: Dict[str, str]
            for idx, col in enumerate(cabecera_actual):
                fila[col] = campos[idx] if idx < len(campos) else ""
            filas_actuales.append(fila)

    if cabecera_actual is not None and filas_actuales:
        bloques.append(filas_actuales)
    return bloques


def _valor_columna(fila: Dict[str, str], candidatas: Sequence[str]) -> Optional[float]:
    """Busca el primer valor flotante valido entre columnas candidatas."""
    for col in candidatas:
        if col in fila:
            val = _parsear_float(fila[col])
            if val is not None:
                return val
    return None


def cargar_estatico(ruta: Path) -> Dict[str, float]:
    """Extrae flechas, reacciones y momento en vigas de resultados_pasarela_estatico.csv."""
    bloques = leer_bloques_code_aster(ruta)
    res = {}  # type: Dict[str, float]

    for bloque in bloques:
        for fila in bloque:
            intitule = fila.get("INTITULE", "").strip()
            extrema = fila.get("EXTREMA", "").strip().upper()
            if intitule == "centro_sc":
                val = _valor_columna(fila, ("DZ", "VALE"))
                if val is not None:
                    res["w_sc_centro"] = abs(val)
            elif intitule == "centro_tot":
                val = _valor_columna(fila, ("DZ", "VALE"))
                if val is not None:
                    res["w_tot_centro"] = abs(val)
            elif intitule == "dz_ext_sc":
                val = _valor_columna(fila, ("VALE", "DZ"))
                if val is not None and (extrema == "MIN" or "w_sc_max" not in res):
                    res["w_sc_max"] = max(res.get("w_sc_max", 0.0), abs(val))
            elif intitule == "dz_ext_tot":
                val = _valor_columna(fila, ("VALE", "DZ"))
                if val is not None and (extrema == "MIN" or "w_tot_max" not in res):
                    res["w_tot_max"] = max(res.get("w_tot_max", 0.0), abs(val))
            elif intitule == "mfy_vigas_tot":
                val = _valor_columna(fila, ("VALE", "MFY"))
                if val is not None:
                    res["mfy_viga_max"] = max(res.get("mfy_viga_max", 0.0), abs(val))
            elif intitule == "reac_izq_tot":
                val = _valor_columna(fila, ("DZ", "RESULTANTE_DZ", "VALE"))
                if val is not None:
                    res["reac_izq_tot"] = val
            elif intitule == "reac_der_tot":
                val = _valor_columna(fila, ("DZ", "RESULTANTE_DZ", "VALE"))
                if val is not None:
                    res["reac_der_tot"] = val

    return res


def cargar_modos(ruta: Path) -> List[Dict[str, float]]:
    """Extrae lista de modos [{'modo': ..., 'freq': ..., 'mass_gene': ...}]."""
    bloques = leer_bloques_code_aster(ruta)
    modos = []  # type: List[Dict[str, float]]
    idx = 0
    for bloque in bloques:
        for fila in bloque:
            freq = _valor_columna(fila, ("FREQ",))
            if freq is None:
                continue
            idx += 1
            num = _valor_columna(fila, ("NUME_ORDRE", "NUME_MODE"))
            mg = _valor_columna(fila, ("MASS_GENE",))
            item = {
                "modo": num if num is not None else float(idx),
                "freq": freq,
            }
            if mg is not None:
                item["mass_gene"] = mg
            modos.append(item)
    return modos


def cargar_frf(ruta: Path) -> Dict[str, List[Tuple[float, float]]]:
    """Extrae curvas FRF agrupadas por INTITULE: {nombre: [(freq, valor), ...]}."""
    bloques = leer_bloques_code_aster(ruta)
    curvas = {}  # type: Dict[str, List[Tuple[float, float]]]

    for bloque in bloques:
        for fila in bloque:
            freq = _valor_columna(fila, ("FREQ",))
            val = _valor_columna(fila, ("DZ", "DZ_M", "MODULE", "VALE"))
            if freq is None or val is None:
                continue
            intitule = fila.get("INTITULE", "").strip()
            if not intitule:
                nom_cham = fila.get("NOM_CHAM", "").strip().upper()
                intitule = "frf_acce_centro" if "ACCE" in nom_cham else "frf_depl_centro"
            curvas.setdefault(intitule, []).append((freq, abs(val)))

    for clave in curvas:
        curvas[clave].sort(key=lambda par: par[0])
    return curvas


def resumir_frf(curvas: Dict[str, List[Tuple[float, float]]]) -> Dict[str, float]:
    """Obtiene maximos y frecuencias de pico a partir de las curvas FRF."""
    res = {}  # type: Dict[str, float]
    acce = curvas.get("frf_acce_centro", [])
    if acce:
        f_pk, a_pk = max(acce, key=lambda par: par[1])
        res["a_max"] = a_pk
        res["f_pico"] = f_pk
        res["n_puntos"] = float(len(acce))
    depl = curvas.get("frf_depl_centro", [])
    if depl:
        _, u_pk = max(depl, key=lambda par: par[1])
        res["u_centro_max"] = u_pk
    depl_tmd = curvas.get("frf_depl_tmd", [])
    if depl_tmd:
        _, u_tmd_pk = max(depl_tmd, key=lambda par: par[1])
        res["u_tmd_max"] = u_tmd_pk
    return res


# ---------------------------------------------------------------------------
# Modo demostracion (sintetico exacto para pruebas sin Code_Aster)
# ---------------------------------------------------------------------------
def generar_resultados_demo(ana: Dict[str, float]) -> Dict[str, object]:
    """Construye resultados sinteticos equivalentes a las 3 corridas Code_Aster."""
    freqs = [1.0 + 0.01 * i for i in range(201)]
    frf_1 = evaluar_frf_1dof(
        freqs, ana["M1_star"], ana["K1_star"], ana["C1_star"], F0_PEATON
    )
    frf_2 = evaluar_frf_2dof(
        freqs,
        ana["M1_star"],
        ana["K1_star"],
        ana["C1_star"],
        ana["m_tmd"],
        ana["k_tmd"],
        ana["c_tmd"],
        F0_PEATON,
    )

    estatico = {
        "w_sc_centro": ana["w_sc_timo"],
        "w_tot_centro": ana["w_tot_timo"],
        "w_sc_max": ana["w_sc_timo"],
        "w_tot_max": ana["w_tot_timo"],
        "mfy_viga_max": ana["M_viga_tot"],
        "reac_izq_tot": ana["R_apoyo_tot"],
        "reac_der_tot": ana["R_apoyo_tot"],
    }
    modos_sin = [
        {"modo": 1.0, "freq": ana["f1_timo"], "mass_gene": ana["M1_star"]},
        {"modo": 2.0, "freq": 3.45, "mass_gene": 12500.0},
        {"modo": 3.0, "freq": 4.0 * ana["f1_timo"], "mass_gene": ana["M1_star"]},
    ]
    modos_con = [
        {"modo": 1.0, "freq": ana["f_split_1"], "mass_gene": 27200.0},
        {"modo": 2.0, "freq": ana["f_split_2"], "mass_gene": 21800.0},
        {"modo": 3.0, "freq": 3.45, "mass_gene": 12500.0},
    ]
    frf_sin = {
        "frf_acce_centro": [(f, a) for f, a, _ in frf_1],
        "frf_depl_centro": [(f, u) for f, _, u in frf_1],
    }
    frf_con = {
        "frf_acce_centro": [(f, a) for f, a, _, _ in frf_2],
        "frf_depl_centro": [(f, u1) for f, _, u1, _ in frf_2],
        "frf_depl_tmd": [(f, u2) for f, _, _, u2 in frf_2],
    }
    return {
        "estatico": estatico,
        "modos_sin": modos_sin,
        "frf_sin": resumir_frf(frf_sin),
        "modos_con": modos_con,
        "frf_con": resumir_frf(frf_con),
    }


def _error_pct(valor: float, ref: float) -> str:
    if abs(ref) < 1.0e-15:
        return "   n/a"
    return "%+6.2f%%" % (100.0 * (valor - ref) / ref)


def imprimir_informe(
    ana: Dict[str, float],
    datos_ca: Dict[str, object],
    etiqueta_origen: str,
) -> None:
    """Imprime el informe comparativo completo de las 4 etapas."""
    print("===========================================================================")
    print("PRACTICA 11: PASARELA PEATONAL MIXTA - INFORME DE VERIFICACION")
    print("Origen de resultados numericos: %s" % etiqueta_origen)
    print("===========================================================================")

    print("\n[1] NUMERO GORDO ANALITICO (L = %.1f m, W = %.1f m, h = %.2f m)" % (
        L_VANO, W_TABLERO, H_LOSA
    ))
    print("  Masa lineal:      m_losa = %.2f kg/m, 2*m_viga = %.2f kg/m -> m_tot = %.2f kg/m" % (
        ana["m_losa"], 2.0 * ana["m_viga"], ana["m_tot"]
    ))
    print("  Masa modal M1*:   %.2f kg (masa total = %.2f kg)" % (
        ana["M1_star"], ana["M_tot"]
    ))
    print("  Rigidez EI_tot:   %.4f GN.m2 (vigas = %.4f, losa = %.4f)" % (
        ana["EI_tot"] * 1.0e-9, ana["EI_vigas"] * 1.0e-9, ana["EI_losa"] * 1.0e-9
    ))
    print("  Frecuencia f1:    EB = %.4f Hz | Timoshenko = %.4f Hz" % (
        ana["f1_eb"], ana["f1_timo"]
    ))
    print("  Rayleigh xi=1%%:   AMOR_ALPHA = %.6e s | AMOR_BETA = %.6e 1/s" % (
        ana["AMOR_ALPHA"], ana["AMOR_BETA"]
    ))
    print("  TMD Den Hartog:   mu = %.2f -> m = %.2f kg, f_TMD = %.4f Hz, k = %.1f N/m" % (
        ana["mu_tmd"], ana["m_tmd"], ana["f_tmd"], ana["k_tmd"]
    ))
    print("                    xi_TMD = %.3f %% -> c_TMD = %.1f N.s/m" % (
        100.0 * ana["xi_tmd"], ana["c_tmd"]
    ))
    print("  Desdoblamiento:   f1a = %.4f Hz | f1b = %.4f Hz (delta_f = %.4f Hz)" % (
        ana["f_split_1"], ana["f_split_2"], ana["f_split_2"] - ana["f_split_1"]
    ))

    # Etapa 2: Estatico
    est = datos_ca.get("estatico")
    print("\n[2] ETAPA 2 - MODELO ESTATICO LINEAL (pasarela_estatico.comm)")
    if isinstance(est, dict) and est:
        w_sc = est.get("w_sc_centro", est.get("w_sc_max"))
        w_tot = est.get("w_tot_centro", est.get("w_tot_max"))
        if w_sc is not None:
            cumple = "CUMPLE" if w_sc < ana["w_lim_500"] else "NO CUMPLE"
            print("  Flecha sobrecarga w_sc:   MEF = %6.2f mm | Ana(Timo) = %6.2f mm (%s) | L/500 = %.1f mm [%s]" % (
                w_sc * 1.0e3,
                ana["w_sc_timo"] * 1.0e3,
                _error_pct(w_sc, ana["w_sc_timo"]),
                ana["w_lim_500"] * 1.0e3,
                cumple,
            ))
        if w_tot is not None:
            print("  Flecha total w_tot:       MEF = %6.2f mm | Ana(Timo) = %6.2f mm (%s)" % (
                w_tot * 1.0e3,
                ana["w_tot_timo"] * 1.0e3,
                _error_pct(w_tot, ana["w_tot_timo"]),
            ))
        r_izq = est.get("reac_izq_tot")
        r_der = est.get("reac_der_tot")
        if r_izq is not None and r_der is not None:
            r_tot = r_izq + r_der
            peso_ana = 2.0 * ana["R_apoyo_tot"]
            print("  Reacciones R_izq + R_der: MEF = %6.2f + %6.2f = %6.2f kN | Ana = %6.2f kN (%s)" % (
                r_izq * 1.0e-3,
                r_der * 1.0e-3,
                r_tot * 1.0e-3,
                peso_ana * 1.0e-3,
                _error_pct(r_tot, peso_ana),
            ))
        mfy = est.get("mfy_viga_max")
        if mfy is not None:
            print("  Momento max por viga MFY: MEF = %7.2f kN.m | Ana = %7.2f kN.m (%s)" % (
                mfy * 1.0e-3,
                ana["M_viga_tot"] * 1.0e-3,
                _error_pct(mfy, ana["M_viga_tot"]),
            ))
    else:
        print("  (Sin fichero resultados_pasarela_estatico.csv en la carpeta indicada.)")

    # Etapa 3: Modal + Armonico sin TMD
    modos_sin = datos_ca.get("modos_sin")
    frf_sin = datos_ca.get("frf_sin")
    print("\n[3] ETAPA 3 - MODAL Y RESONANCIA PEATONAL SIN TMD (pasarela_modal_dinamico.comm)")
    if isinstance(modos_sin, list) and modos_sin:
        m1_ca = modos_sin[0]
        print("  Modo 1 (flexion vert.):   f1 = %.4f Hz | Ana(Timo) = %.4f Hz (%s)" % (
            m1_ca["freq"], ana["f1_timo"], _error_pct(m1_ca["freq"], ana["f1_timo"])
        ))
        if "mass_gene" in m1_ca:
            print("  Masa generalizada M1*:    MEF = %.1f kg | Ana = %.1f kg (%s)" % (
                m1_ca["mass_gene"],
                ana["M1_star"],
                _error_pct(m1_ca["mass_gene"], ana["M1_star"]),
            ))
    else:
        print("  (Sin fichero modos_sin_tmd.csv.)")

    a_sin_val = None  # type: Optional[float]
    if isinstance(frf_sin, dict) and "a_max" in frf_sin:
        a_sin_val = frf_sin["a_max"]
        print("  Pico aceleracion |a_z|:   MEF = %.3f m/s2 (en f = %.2f Hz) | Ana = %.3f m/s2 (%s)" % (
            a_sin_val,
            frf_sin["f_pico"],
            ana["a_res_sin_tmd"],
            _error_pct(a_sin_val, ana["a_res_sin_tmd"]),
        ))
        print("  Confort Setra sin TMD:    %s" % clasificar_confort_setra(a_sin_val))
        if "u_centro_max" in frf_sin:
            print("  Pico desplazamiento |u_z|: %.2f mm (Ana = %.2f mm)" % (
                frf_sin["u_centro_max"] * 1.0e3, ana["u_res_sin_tmd"] * 1.0e3
            ))
    else:
        print("  (Sin fichero frf_sin_tmd.csv.)")

    # Etapa 4: Modal + Armonico con TMD
    modos_con = datos_ca.get("modos_con")
    frf_con = datos_ca.get("frf_con")
    print("\n[4] ETAPA 4 - MODELO AVANZADO CON TMD DEN HARTOG (pasarela_tmd.comm)")
    if isinstance(modos_con, list) and len(modos_con) >= 2:
        f1a_ca = modos_con[0]["freq"]
        f1b_ca = modos_con[1]["freq"]
        print("  Desdoblamiento modal:     f1a = %.4f Hz (Ana = %.4f Hz, %s)" % (
            f1a_ca, ana["f_split_1"], _error_pct(f1a_ca, ana["f_split_1"])
        ))
        print("                            f1b = %.4f Hz (Ana = %.4f Hz, %s)" % (
            f1b_ca, ana["f_split_2"], _error_pct(f1b_ca, ana["f_split_2"])
        ))
    else:
        print("  (Sin fichero modos_con_tmd.csv.)")

    if isinstance(frf_con, dict) and "a_max" in frf_con:
        a_con_val = frf_con["a_max"]
        print("  Pico aceleracion |a_z|:   MEF = %.3f m/s2 (en f = %.2f Hz) | Ana = %.3f m/s2 (%s)" % (
            a_con_val,
            frf_con["f_pico"],
            ana["a_max_con_tmd"],
            _error_pct(a_con_val, ana["a_max_con_tmd"]),
        ))
        print("  Confort Setra con TMD:    %s" % clasificar_confort_setra(a_con_val))
        if "u_tmd_max" in frf_con:
            print("  Amplitud max masa TMD:    |u_TMD| = %.2f mm (Ana = %.2f mm)" % (
                frf_con["u_tmd_max"] * 1.0e3, ana["u_max_masa_tmd"] * 1.0e3
            ))
        if a_sin_val is not None and a_con_val > 0.0:
            factor = a_sin_val / a_con_val
            red_pct = 100.0 * (1.0 - a_con_val / a_sin_val)
            print("  EFICACIA DEL TMD:         Reduccion = %.2fx (-%.1f %%) | Ana = %.2fx" % (
                factor, red_pct, ana["factor_reduccion"]
            ))
    else:
        print("  (Sin fichero frf_con_tmd.csv.)")

    print("===========================================================================")


def cargar_desde_directorio(carpeta: Path) -> Dict[str, object]:
    """Carga los ficheros CSV disponibles dentro de una carpeta de resultados."""
    datos = {}  # type: Dict[str, object]
    mapa = {
        "estatico": ("resultados_pasarela_estatico.csv", cargar_estatico),
        "modos_sin": ("modos_sin_tmd.csv", cargar_modos),
        "frf_sin": ("frf_sin_tmd.csv", lambda p: resumir_frf(cargar_frf(p))),
        "modos_con": ("modos_con_tmd.csv", cargar_modos),
        "frf_con": ("frf_con_tmd.csv", lambda p: resumir_frf(cargar_frf(p))),
    }
    for clave, (fichero, lector) in mapa.items():
        ruta = carpeta / fichero
        if ruta.is_file():
            datos[clave] = lector(ruta)
    return datos


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Postproceso y verificacion analitica de la Practica 11 "
            "(pasarela peatonal mixta, resonancia y TMD)."
        )
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        help="ejecuta comparativa completa con datos sinteticos de referencia analitica",
    )
    parser.add_argument(
        "--dir",
        type=str,
        default=None,
        help="carpeta con los CSV exportados por Code_Aster",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _parser().parse_args(argv)
    ana = calcular_analitico()

    if args.demo or args.dir is None:
        datos_demo = generar_resultados_demo(ana)
        imprimir_informe(ana, datos_demo, "MODO DEMO (sintetico analitico 1-GDL / 2-GDL)")
        return 0

    carpeta = Path(args.dir).resolve()
    if not carpeta.is_dir():
        print("Error: la carpeta no existe -> %s" % carpeta, file=sys.stderr)
        return 1

    datos_reales = cargar_desde_directorio(carpeta)
    imprimir_informe(ana, datos_reales, str(carpeta))
    return 0


if __name__ == "__main__":
    sys.exit(main())
