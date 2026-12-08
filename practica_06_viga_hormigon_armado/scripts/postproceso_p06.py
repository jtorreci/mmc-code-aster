#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Postproceso y contraste analítico de la Práctica 6: viga de hormigón armado.

Script en Python 3 puro (solo librería estándar, sin dependencias externas)
para verificar los cuatro modelos progresivos de Code_Aster v16.5 frente al
cálculo analítico manual («número gordo»):

- Etapa 1: viga 1D homogénea de Euler-Bernoulli (``POU_D_E``).
- Etapa 2: viga 2D bimaterial elástica lineal (``C_PLAN`` + ``2D_BARRE``).
- Etapa 3: viga 2D no lineal instantánea con daño de Mazars en hormigón
  (``MAZARS``) y acero elastoplástico (``VMIS_ISOT_LINE``).
- Etapa 4: viga 2D no lineal diferida a largo plazo por fluencia del hormigón
  mediante el método del módulo efectivo (``E_c,eff = E_c / (1 + phi)``,
  ``phi = 2,0``).

Uso
---
Modo demostración autosuficiente (genera CSV con formato real de Code_Aster en
directorio temporal y ejecuta el flujo completo de lectura y contraste):

    python3 postproceso_p06.py --demo

Lectura automática desde una carpeta de resultados reales:

    python3 postproceso_p06.py --carpeta ../resultados_reales

Lectura explícita por etapa y perfiles:

    python3 postproceso_p06.py \\
        --etapa1 resultados_viga_1d.csv \\
        --etapa2 resultados_viga_2d_lineal.csv \\
        --etapa3 resultados_viga_2d_mazars.csv \\
        --etapa4 resultados_viga_diferido.csv \\
        --perfil2 perfil_centro_2d_lineal.csv \\
        --perfil3 perfil_centro_2d_mazars.csv \\
        --perfil4 perfil_centro_diferido.csv
"""

import argparse
import csv
import math
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Parámetros físicos y geométricos de la práctica (unidades SI)
# ---------------------------------------------------------------------------
L_VIGA = 6.0          # m, luz entre apoyos
H_VIGA = 0.50         # m, canto total
B_VIGA = 1.0          # m, ancho unitario (coherente con C_PLAN t = 1,0 m)
D_PRIMA = 0.05        # m, recubrimiento mecánico inferior
D_UTIL = H_VIGA - D_PRIMA  # 0,45 m, canto útil
RHO_S = 0.008         # cuantía geométrica de armadura (0,8 %)
A_S = RHO_S * B_VIGA * D_UTIL  # 3,60e-3 m2/m (36,0 cm2/m)

E_C = 32.8e9          # Pa, módulo secante instantáneo hormigón C30/37
NU_C = 0.20           # coeficiente de Poisson del hormigón
RHO_C = 2500.0        # kg/m3, densidad del hormigón
F_CM = 38.0e6         # Pa, resistencia media a compresión C30/37
F_CTM = 2.9e6         # Pa, resistencia media a tracción C30/37

E_S = 200.0e9         # Pa, módulo de Young del acero B500S
NU_S = 0.30           # coeficiente de Poisson del acero
F_Y = 500.0e6         # Pa, límite elástico del acero B500S
E_T = 2.0e9           # Pa, módulo tangente de endurecimiento del acero

PHI_FLUENCIA = 2.0    # coeficiente de fluencia a largo plazo (t -> infinito)
E_C_EFF = E_C / (1.0 + PHI_FLUENCIA)  # Pa, módulo efectivo diferido

Q_CARGA = 70.0e3      # N/m (equiv. 70 kN/m2 en franja de 1 m)

UMBRAL_DANO = 1.0e-3  # umbral V1 para detectar inicio de fisuración
KAPPA_CORT = 5.0 / 6.0  # factor de cortante para sección rectangular


# ---------------------------------------------------------------------------
# Cálculos analíticos («número gordo»)
# ---------------------------------------------------------------------------
def _seccion_fisurada_navier(
    m_max: float,
    b: float,
    d: float,
    a_s: float,
    n_eq: float,
) -> Dict[str, float]:
    """Resuelve el Estado II (sección fisurada elástica sin tracción).

    Equilibrio de momentos estáticos respecto a la fibra neutra a distancia
    ``x`` de la fibra superior comprimida:

        0,5 * b * x^2 = n_eq * A_s * (d - x)
    """
    a_coef = 0.5 * b
    b_coef = n_eq * a_s
    c_coef = -n_eq * a_s * d
    disc = b_coef * b_coef - 4.0 * a_coef * c_coef
    x_cr = (-b_coef + math.sqrt(disc)) / (2.0 * a_coef)
    y_na = H_VIGA - x_cr
    i_cr = b * (x_cr ** 3) / 3.0 + n_eq * a_s * ((d - x_cr) ** 2)
    sigma_c_sup = -m_max * x_cr / i_cr
    sigma_s = n_eq * m_max * (d - x_cr) / i_cr
    return {
        "x_cr_m": x_cr,
        "y_na_m": y_na,
        "I_cr_m4": i_cr,
        "sigma_c_sup_Pa": sigma_c_sup,
        "sigma_s_Pa": sigma_s,
    }


def calcular_numero_gordo() -> Dict[str, float]:
    """Calcula todas las magnitudes analíticas de referencia en SI."""
    i_g = B_VIGA * (H_VIGA ** 3) / 12.0
    w_res = B_VIGA * (H_VIGA ** 2) / 6.0
    m_max = Q_CARGA * (L_VIGA ** 2) / 8.0
    v_max = Q_CARGA * L_VIGA / 2.0

    # Etapa 1: viga 1D homogénea (Estado I bruto)
    w_1d_eb = 5.0 * Q_CARGA * (L_VIGA ** 4) / (384.0 * E_C * i_g)
    g_c = E_C / (2.0 * (1.0 + NU_C))
    w_cort = Q_CARGA * (L_VIGA ** 2) / (8.0 * KAPPA_CORT * g_c * B_VIGA * H_VIGA)
    w_1d_timo = w_1d_eb + w_cort
    sigma_bruta_max = m_max / w_res

    # Umbral de fisuración y capacidad última a flexión
    m_fis = F_CTM * w_res
    q_fis = 8.0 * m_fis / (L_VIGA ** 2)
    t_fis = q_fis / Q_CARGA

    # Capacidad última (bloque rectangular clásico 0,85*f_cm y EC2 f_cm)
    a_u_085 = (A_S * F_Y) / (0.85 * F_CM * B_VIGA)
    m_u_085 = A_S * F_Y * (D_UTIL - 0.5 * a_u_085)
    q_u_085 = 8.0 * m_u_085 / (L_VIGA ** 2)

    a_u_ec2 = (A_S * F_Y) / (F_CM * B_VIGA)
    m_u_ec2 = A_S * F_Y * (D_UTIL - 0.5 * a_u_ec2)
    q_u_ec2 = 8.0 * m_u_ec2 / (L_VIGA ** 2)

    # Etapa 2: sección homogeneizada no fisurada (Estado I con armadura)
    n_0 = E_S / E_C
    a_hom = B_VIGA * H_VIGA + (n_0 - 1.0) * A_S
    y_g_hom = (
        B_VIGA * H_VIGA * (0.5 * H_VIGA) + (n_0 - 1.0) * A_S * D_PRIMA
    ) / a_hom
    i_hom = (
        i_g
        + B_VIGA * H_VIGA * ((0.5 * H_VIGA - y_g_hom) ** 2)
        + (n_0 - 1.0) * A_S * ((y_g_hom - D_PRIMA) ** 2)
    )
    w_hom_eb = 5.0 * Q_CARGA * (L_VIGA ** 4) / (384.0 * E_C * i_hom)
    w_hom_timo = w_hom_eb + w_cort
    sigma_c_inf_hom = m_max * y_g_hom / i_hom
    sigma_c_sup_hom = -m_max * (H_VIGA - y_g_hom) / i_hom
    sigma_s_hom = n_0 * m_max * (y_g_hom - D_PRIMA) / i_hom

    # Etapa 3: sección fisurada instantánea (t = 0)
    cr_0 = _seccion_fisurada_navier(m_max, B_VIGA, D_UTIL, A_S, n_0)
    ratio_m = m_fis / m_max
    # Inercia efectiva de Branson
    i_branson_0 = (ratio_m ** 3) * i_g + (1.0 - ratio_m ** 3) * cr_0["I_cr_m4"]
    # Interpolación EC2 sec. 7.4.3 (beta = 1,0 carga instantánea)
    zeta_0 = 1.0 - 1.0 * (ratio_m ** 2)
    i_ec2_0 = 1.0 / ((1.0 - zeta_0) / i_hom + zeta_0 / cr_0["I_cr_m4"])
    w_cr_0 = 5.0 * Q_CARGA * (L_VIGA ** 4) / (384.0 * E_C * cr_0["I_cr_m4"])
    w_branson_0 = 5.0 * Q_CARGA * (L_VIGA ** 4) / (384.0 * E_C * i_branson_0)
    w_ec2_0 = 5.0 * Q_CARGA * (L_VIGA ** 4) / (384.0 * E_C * i_ec2_0)

    # Etapa 4: sección fisurada a largo plazo (phi = 2,0, E_c,eff = E_c / 3)
    n_inf = E_S / E_C_EFF
    a_hom_inf = B_VIGA * H_VIGA + (n_inf - 1.0) * A_S
    y_g_hom_inf = (
        B_VIGA * H_VIGA * (0.5 * H_VIGA) + (n_inf - 1.0) * A_S * D_PRIMA
    ) / a_hom_inf
    i_hom_inf = (
        i_g
        + B_VIGA * H_VIGA * ((0.5 * H_VIGA - y_g_hom_inf) ** 2)
        + (n_inf - 1.0) * A_S * ((y_g_hom_inf - D_PRIMA) ** 2)
    )
    cr_inf = _seccion_fisurada_navier(m_max, B_VIGA, D_UTIL, A_S, n_inf)
    # EC2 sec. 7.4.3 (beta = 0,5 carga mantenida a largo plazo)
    zeta_inf = 1.0 - 0.5 * (ratio_m ** 2)
    i_ec2_inf = 1.0 / ((1.0 - zeta_inf) / i_hom_inf + zeta_inf / cr_inf["I_cr_m4"])
    w_cr_inf = (
        5.0 * Q_CARGA * (L_VIGA ** 4) / (384.0 * E_C_EFF * cr_inf["I_cr_m4"])
    )
    w_ec2_inf = 5.0 * Q_CARGA * (L_VIGA ** 4) / (384.0 * E_C_EFF * i_ec2_inf)

    return {
        "I_g_m4": i_g,
        "W_m3": w_res,
        "M_max_Nm": m_max,
        "V_max_N": v_max,
        "R_apoyo_N": v_max,
        "w_1d_eb_m": w_1d_eb,
        "w_cort_m": w_cort,
        "w_1d_timo_m": w_1d_timo,
        "sigma_bruta_Pa": sigma_bruta_max,
        "M_fis_Nm": m_fis,
        "q_fis_Pa": q_fis,
        "t_fis": t_fis,
        "M_sobre_Mfis": m_max / m_fis,
        "a_u_085_m": a_u_085,
        "M_u_085_Nm": m_u_085,
        "q_u_085_Pa": q_u_085,
        "a_u_ec2_m": a_u_ec2,
        "M_u_ec2_Nm": m_u_ec2,
        "q_u_ec2_Pa": q_u_ec2,
        "n_0": n_0,
        "y_g_hom_m": y_g_hom,
        "I_hom_m4": i_hom,
        "w_hom_eb_m": w_hom_eb,
        "w_hom_timo_m": w_hom_timo,
        "sigma_c_inf_hom_Pa": sigma_c_inf_hom,
        "sigma_c_sup_hom_Pa": sigma_c_sup_hom,
        "sigma_s_hom_Pa": sigma_s_hom,
        "x_cr_0_m": cr_0["x_cr_m"],
        "y_na_0_m": cr_0["y_na_m"],
        "I_cr_0_m4": cr_0["I_cr_m4"],
        "sigma_c_sup_cr_0_Pa": cr_0["sigma_c_sup_Pa"],
        "sigma_s_cr_0_Pa": cr_0["sigma_s_Pa"],
        "w_cr_0_m": w_cr_0,
        "w_branson_0_m": w_branson_0,
        "w_ec2_0_m": w_ec2_0,
        "n_inf": n_inf,
        "x_cr_inf_m": cr_inf["x_cr_m"],
        "y_na_inf_m": cr_inf["y_na_m"],
        "I_cr_inf_m4": cr_inf["I_cr_m4"],
        "sigma_c_sup_cr_inf_Pa": cr_inf["sigma_c_sup_Pa"],
        "sigma_s_cr_inf_Pa": cr_inf["sigma_s_Pa"],
        "w_cr_inf_m": w_cr_inf,
        "w_ec2_inf_m": w_ec2_inf,
        "ratio_dif_cr": w_cr_inf / w_cr_0,
        "ratio_dif_ec2": w_ec2_inf / w_ec2_0,
    }


# ---------------------------------------------------------------------------
# Lector tolerante de ficheros CSV multi-bloque de Code_Aster
# ---------------------------------------------------------------------------
def _es_linea_cabecera(campos: Sequence[str]) -> bool:
    """Detecta si una fila CSV corresponde a una cabecera de IMPR_TABLE."""
    limpios = [c.strip().upper() for c in campos]
    return "INTITULE" in limpios and (
        "VALE" in limpios
        or "DY" in limpios
        or "N" in limpios
        or "ABSC_CURV" in limpios
        or "SIXX" in limpios
    )


def leer_bloques_csv(ruta: Path) -> List[Tuple[List[str], List[Dict[str, str]]]]:
    """Lee un CSV de Code_Aster con bloques concatenados por IMPR_TABLE.

    Ignora líneas de comentario ``#`` y líneas vacías, recorta espacios en
    cabeceras y valores, y separa cada bloque cuando reaparece una cabecera.
    """
    if not ruta.is_file():
        raise FileNotFoundError("No existe el fichero CSV: {}".format(ruta))

    bloques: List[Tuple[List[str], List[Dict[str, str]]]] = []
    cabecera_actual: Optional[List[str]] = None
    filas_actuales: List[Dict[str, str]] = []

    with ruta.open("r", encoding="utf-8", errors="replace") as fh:
        for linea in fh:
            texto = linea.strip()
            if not texto or texto.startswith("#"):
                continue
            campos = [c.strip() for c in next(csv.reader([texto]))]
            if _es_linea_cabecera(campos):
                if cabecera_actual is not None and filas_actuales:
                    bloques.append((cabecera_actual, filas_actuales))
                cabecera_actual = [c.upper() for c in campos]
                filas_actuales = []
                continue
            if cabecera_actual is None:
                continue
            if len(campos) < len(cabecera_actual):
                campos.extend([""] * (len(cabecera_actual) - len(campos)))
            fila = {
                cabecera_actual[i]: campos[i]
                for i in range(len(cabecera_actual))
            }
            filas_actuales.append(fila)

    if cabecera_actual is not None and filas_actuales:
        bloques.append((cabecera_actual, filas_actuales))

    if not bloques:
        raise ValueError("El fichero CSV no contiene tablas válidas: {}".format(ruta))
    return bloques


def _a_float(valor: str) -> float:
    """Convierte una cadena numérica de Code_Aster a float (soporta D/E)."""
    limpio = valor.strip().replace("D", "E").replace("d", "e")
    return float(limpio)


def _clave_instante(fila: Dict[str, str]) -> float:
    """Extrae el instante de una fila (INST si existe; si no NUME_ORDRE)."""
    if "INST" in fila and fila["INST"] != "":
        return _a_float(fila["INST"])
    if "NUME_ORDRE" in fila and fila["NUME_ORDRE"] != "":
        return _a_float(fila["NUME_ORDRE"])
    return 0.0


def _extraer_serie_extrema(
    bloques: Sequence[Tuple[List[str], List[Dict[str, str]]]],
    intitule_objetivo: str,
    tipo_extrema: str,
) -> List[Tuple[float, float]]:
    """Devuelve lista ordenada ``[(inst, vale), ...]`` de un bloque EXTREMA."""
    objetivo = intitule_objetivo.lower()
    tipo = tipo_extrema.upper()
    serie: List[Tuple[float, float]] = []
    for cab, filas in bloques:
        if "VALE" not in cab or "EXTREMA" not in cab:
            continue
        for fila in filas:
            if fila.get("INTITULE", "").lower() != objetivo:
                continue
            if fila.get("EXTREMA", "").upper() == tipo:
                serie.append((_clave_instante(fila), _a_float(fila["VALE"])))
    serie.sort(key=lambda par: par[0])
    return serie


def _extraer_serie_ancha(
    bloques: Sequence[Tuple[List[str], List[Dict[str, str]]]],
    intitule_objetivo: str,
    columna: str,
) -> List[Tuple[float, float]]:
    """Devuelve lista ordenada ``[(inst, valor), ...]`` de un bloque EXTRACTION."""
    objetivo = intitule_objetivo.lower()
    col = columna.upper()
    serie: List[Tuple[float, float]] = []
    for cab, filas in bloques:
        if col not in cab:
            continue
        for fila in filas:
            if fila.get("INTITULE", "").lower() == objetivo and fila.get(col, "") != "":
                serie.append((_clave_instante(fila), _a_float(fila[col])))
    serie.sort(key=lambda par: par[0])
    return serie


# ---------------------------------------------------------------------------
# Lectores específicos por etapa
# ---------------------------------------------------------------------------
def parsear_etapa1_1d(ruta: Path) -> Dict[str, float]:
    """Extrae resultados clave de ``resultados_viga_1d.csv``."""
    bloques = leer_bloques_csv(ruta)
    dy_s = _extraer_serie_ancha(bloques, "dy_centro", "DY")
    mfz_max = _extraer_serie_extrema(bloques, "mfz_ext", "MAXI_ABS")
    if not mfz_max:
        mfz_max = _extraer_serie_extrema(bloques, "mfz_ext", "MAX")
    vy_max = _extraer_serie_extrema(bloques, "vy_ext", "MAXI_ABS")
    if not vy_max:
        vy_max = _extraer_serie_extrema(bloques, "vy_ext", "MAX")
    smfz_max = _extraer_serie_extrema(bloques, "smfz_ext", "MAXI_ABS")
    if not smfz_max:
        smfz_max = _extraer_serie_extrema(bloques, "smfz_ext", "MAX")
    r_izq = _extraer_serie_ancha(bloques, "reac_izq", "DY")
    r_der = _extraer_serie_ancha(bloques, "reac_der", "DY")

    if not dy_s:
        raise ValueError("Falta la tabla 'dy_centro' en {}".format(ruta))

    res: Dict[str, float] = {
        "flecha_m": abs(dy_s[-1][1]),
        "dy_centro_m": dy_s[-1][1],
    }
    if mfz_max:
        res["M_max_Nm"] = abs(mfz_max[-1][1])
    if vy_max:
        res["V_max_N"] = abs(vy_max[-1][1])
    if smfz_max:
        res["sigma_max_Pa"] = abs(smfz_max[-1][1])
    if r_izq and r_der:
        res["reac_izq_N"] = r_izq[-1][1]
        res["reac_der_N"] = r_der[-1][1]
        res["suma_reac_N"] = r_izq[-1][1] + r_der[-1][1]
    return res


def parsear_etapa2_2d_lineal(ruta: Path) -> Dict[str, float]:
    """Extrae resultados clave de ``resultados_viga_2d_lineal.csv``."""
    bloques = leer_bloques_csv(ruta)
    dy_s = _extraer_serie_ancha(bloques, "dy_centro", "DY")
    sixx_max = _extraer_serie_extrema(bloques, "sixx_horm", "MAX")
    sixx_min = _extraer_serie_extrema(bloques, "sixx_horm", "MIN")
    prin1_max = _extraer_serie_extrema(bloques, "prin1_horm", "MAX")
    n_arm_max = _extraer_serie_extrema(bloques, "n_armadura", "MAX")
    n_arm_cen = _extraer_serie_ancha(bloques, "n_arm_centro", "N")
    r_izq = _extraer_serie_ancha(bloques, "reac_izq", "DY")
    r_der = _extraer_serie_ancha(bloques, "reac_der", "DY")

    if not dy_s:
        raise ValueError("Falta la tabla 'dy_centro' en {}".format(ruta))

    n_acero = (
        n_arm_cen[-1][1]
        if n_arm_cen
        else (n_arm_max[-1][1] if n_arm_max else 0.0)
    )
    res: Dict[str, float] = {
        "flecha_m": abs(dy_s[-1][1]),
        "dy_centro_m": dy_s[-1][1],
        "N_arm_N": n_acero,
        "sigma_s_Pa": n_acero / A_S,
    }
    if sixx_max:
        res["sixx_max_Pa"] = sixx_max[-1][1]
    if sixx_min:
        res["sixx_min_Pa"] = sixx_min[-1][1]
    if prin1_max:
        res["prin1_max_Pa"] = prin1_max[-1][1]
    if r_izq and r_der:
        res["reac_izq_N"] = r_izq[-1][1]
        res["reac_der_N"] = r_der[-1][1]
        res["suma_reac_N"] = r_izq[-1][1] + r_der[-1][1]
    return res


def parsear_etapa_nolineal(ruta: Path) -> Dict[str, object]:
    """Extrae curva carga-flecha y resumen final de Mazars / Diferido."""
    bloques = leer_bloques_csv(ruta)
    dy_s = _extraer_serie_ancha(bloques, "dy_centro", "DY")
    dano_s = _extraer_serie_extrema(bloques, "dano_v1", "MAX")
    sixx_max = _extraer_serie_extrema(bloques, "sixx_horm", "MAX")
    sixx_min = _extraer_serie_extrema(bloques, "sixx_horm", "MIN")
    n_arm_max = _extraer_serie_extrema(bloques, "n_armadura", "MAX")
    n_arm_cen = _extraer_serie_ancha(bloques, "n_arm_centro", "N")
    r_izq = _extraer_serie_ancha(bloques, "reac_izq", "DY")
    r_der = _extraer_serie_ancha(bloques, "reac_der", "DY")

    if not dy_s:
        raise ValueError("Falta la tabla 'dy_centro' en {}".format(ruta))

    # Detección del primer instante con daño V1 > UMBRAL_DANO
    t_fis_num: Optional[float] = None
    for inst, val_d in dano_s:
        if val_d > UMBRAL_DANO:
            t_fis_num = inst
            break

    n_acero = (
        n_arm_cen[-1][1]
        if n_arm_cen
        else (n_arm_max[-1][1] if n_arm_max else 0.0)
    )
    res: Dict[str, object] = {
        "n_pasos": len(dy_s),
        "inst_final": dy_s[-1][0],
        "flecha_m": abs(dy_s[-1][1]),
        "dy_centro_m": dy_s[-1][1],
        "curva_q_w": [(t * Q_CARGA, abs(dy)) for (t, dy) in dy_s],
        "dano_max": dano_s[-1][1] if dano_s else 0.0,
        "t_fis_num": t_fis_num,
        "q_fis_num_Pa": (t_fis_num * Q_CARGA) if t_fis_num is not None else None,
        "N_arm_N": n_acero,
        "sigma_s_Pa": n_acero / A_S,
        "acero_plastificado": (n_acero / A_S) >= F_Y,
    }
    if sixx_max:
        res["sixx_max_Pa"] = sixx_max[-1][1]
    if sixx_min:
        res["sixx_min_Pa"] = sixx_min[-1][1]
    if r_izq and r_der:
        res["reac_izq_N"] = r_izq[-1][1]
        res["reac_der_N"] = r_der[-1][1]
        res["suma_reac_N"] = r_izq[-1][1] + r_der[-1][1]
    return res


def analizar_perfil_centro(ruta: Path) -> Dict[str, float]:
    """Analiza un perfil vertical en x = 3,0 m (MACR_LIGN_COUPE).

    Integra la fuerza normal y el momento flector del hormigón por regla de los
    trapecios y estima la cota de la fibra neutra ``y_na`` (cambio de signo de
    ``EPXX`` o, en su defecto, de ``SIXX``) y la altura fisurada (``V1 > 0,05``).
    """
    bloques = leer_bloques_csv(ruta)
    puntos_sixx: List[Tuple[float, float]] = []
    puntos_epxx: List[Tuple[float, float]] = []
    puntos_v1: List[Tuple[float, float]] = []

    for cab, filas in bloques:
        if "COOR_Y" not in cab:
            continue
        for fila in filas:
            y_val = _a_float(fila["COOR_Y"])
            if "SIXX" in cab and fila.get("SIXX", "") != "":
                puntos_sixx.append((y_val, _a_float(fila["SIXX"])))
            if "EPXX" in cab and fila.get("EPXX", "") != "":
                puntos_epxx.append((y_val, _a_float(fila["EPXX"])))
            if "V1" in cab and fila.get("V1", "") != "":
                puntos_v1.append((y_val, _a_float(fila["V1"])))

    puntos_sixx.sort(key=lambda p: p[0])
    puntos_epxx.sort(key=lambda p: p[0])
    puntos_v1.sort(key=lambda p: p[0])

    res: Dict[str, float] = {}

    if len(puntos_sixx) >= 2:
        # Integración trapezoidal de fuerza axial F_c y momento respecto a y = d'
        f_c = 0.0
        m_c_sobre_arm = 0.0
        for i in range(len(puntos_sixx) - 1):
            y0, s0 = puntos_sixx[i]
            y1, s1 = puntos_sixx[i + 1]
            dy = y1 - y0
            f_c += 0.5 * (s0 + s1) * dy * B_VIGA
            m0 = -s0 * (y0 - D_PRIMA)
            m1 = -s1 * (y1 - D_PRIMA)
            m_c_sobre_arm += 0.5 * (m0 + m1) * dy * B_VIGA
        res["F_hormigon_N"] = f_c
        res["M_hormigon_sobre_arm_Nm"] = m_c_sobre_arm
        res["sixx_inf_Pa"] = puntos_sixx[0][1]
        res["sixx_sup_Pa"] = puntos_sixx[-1][1]

    # Fibra neutra por cruce por cero de EPXX (preferido) o SIXX
    serie_na = puntos_epxx if len(puntos_epxx) >= 2 else puntos_sixx
    for i in range(len(serie_na) - 1):
        y0, v0 = serie_na[i]
        y1, v1 = serie_na[i + 1]
        if v0 == 0.0:
            res["y_na_m"] = y0
            break
        if (v0 > 0.0 and v1 <= 0.0) or (v0 < 0.0 and v1 >= 0.0):
            frac = -v0 / (v1 - v0)
            res["y_na_m"] = y0 + frac * (y1 - y0)
            break

    if puntos_v1:
        res["dano_max_centro"] = max(v for _y, v in puntos_v1)
        alturas_danadas = [y for y, v in puntos_v1 if v > 0.05]
        res["altura_fisurada_m"] = max(alturas_danadas) if alturas_danadas else 0.0

    return res


# ---------------------------------------------------------------------------
# Generación de CSV sintéticos realistas para el modo --demo
# ---------------------------------------------------------------------------
def _escribir_demo_csvs(carpeta: Path, ng: Dict[str, float]) -> Dict[str, Path]:
    """Escribe ficheros CSV con formato real de Code_Aster para modo --demo."""
    cab_ext = (
        "#\n"
        "#--------------------------------------------------------------------------------\n"
        "##ASTER 16.05.00 CONCEPT 0000000b CALCULE LE 07/12/2026 A 12:00:00 DE TYPE\n"
        "#TABLE_SDASTER\n"
    )

    # 1) Etapa 1 (1D POU_D_E)
    p1 = carpeta / "resultados_viga_1d.csv"
    p1.write_text(
        cab_ext
        + "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,COOR_X,COOR_Y,COOR_Z,DY\n"
        + "dy_centro       ,N31     ,resu    ,DEPL            ,1, 3.00000E+00, 0.00000E+00, 0.00000E+00, {:.6E}\n\n".format(-ng["w_1d_eb_m"])
        + cab_ext
        + "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,EXTREMA,NOEUD,CMP,VALE\n"
        + "mfz_ext         ,resu    ,EFGE_NOEU       ,1,MAXI_ABS,N31     ,MFZ     , {:.6E}\n\n".format(ng["M_max_Nm"])
        + cab_ext
        + "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,EXTREMA,NOEUD,CMP,VALE\n"
        + "vy_ext          ,resu    ,EFGE_NOEU       ,1,MAXI_ABS,N1      ,VY      , {:.6E}\n\n".format(ng["V_max_N"])
        + cab_ext
        + "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,EXTREMA,NOEUD,CMP,VALE\n"
        + "smfz_ext        ,resu    ,SIPO_NOEU       ,1,MAXI_ABS,N31     ,SMFZ    , {:.6E}\n\n".format(ng["sigma_bruta_Pa"])
        + cab_ext
        + "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,COOR_X,COOR_Y,COOR_Z,DY\n"
        + "reac_izq        ,N1      ,resu    ,REAC_NODA       ,1, 0.00000E+00, 0.00000E+00, 0.00000E+00, {:.6E}\n\n".format(ng["R_apoyo_N"])
        + cab_ext
        + "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,COOR_X,COOR_Y,COOR_Z,DY\n"
        + "reac_der        ,N61     ,resu    ,REAC_NODA       ,1, 6.00000E+00, 0.00000E+00, 0.00000E+00, {:.6E}\n".format(ng["R_apoyo_N"]),
        encoding="utf-8",
    )

    # 2) Etapa 2 (2D lineal C_PLAN + 2D_BARRE)
    p2 = carpeta / "resultados_viga_2d_lineal.csv"
    n_arm_lin = ng["sigma_s_hom_Pa"] * A_S
    p2.write_text(
        cab_ext
        + "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,COOR_X,COOR_Y,COOR_Z,DY\n"
        + "dy_centro       ,N331    ,resu    ,DEPL            ,1, 3.00000E+00, 0.00000E+00, 0.00000E+00, {:.6E}\n\n".format(-ng["w_hom_timo_m"])
        + cab_ext
        + "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,EXTREMA,NOEUD,CMP,VALE\n"
        + "sixx_horm       ,resu    ,SIGM_NOEU       ,1,MAX     ,N331    ,SIXX    , {:.6E}\n".format(ng["sigma_c_inf_hom_Pa"])
        + "sixx_horm       ,resu    ,SIGM_NOEU       ,1,MIN     ,N341    ,SIXX    , {:.6E}\n\n".format(ng["sigma_c_sup_hom_Pa"])
        + cab_ext
        + "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,EXTREMA,NOEUD,CMP,VALE\n"
        + "prin1_horm      ,resu    ,SIEQ_NOEU       ,1,MAX     ,N331    ,PRIN_1  , {:.6E}\n\n".format(ng["sigma_c_inf_hom_Pa"])
        + cab_ext
        + "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,EXTREMA,NOEUD,CMP,VALE\n"
        + "n_armadura      ,resu    ,EFGE_NOEU       ,1,MAX     ,N332    ,N       , {:.6E}\n\n".format(n_arm_lin)
        + cab_ext
        + "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,COOR_X,COOR_Y,COOR_Z,N\n"
        + "n_arm_centro    ,N332    ,resu    ,EFGE_NOEU       ,1, 3.00000E+00, 5.00000E-02, 0.00000E+00, {:.6E}\n\n".format(n_arm_lin)
        + cab_ext
        + "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,COOR_X,COOR_Y,COOR_Z,DY\n"
        + "reac_izq        ,N1      ,resu    ,REAC_NODA       ,1, 0.00000E+00, 0.00000E+00, 0.00000E+00, {:.6E}\n\n".format(ng["R_apoyo_N"])
        + cab_ext
        + "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,COOR_X,COOR_Y,COOR_Z,DY\n"
        + "reac_der        ,N661    ,resu    ,REAC_NODA       ,1, 6.00000E+00, 0.00000E+00, 0.00000E+00, {:.6E}\n".format(ng["R_apoyo_N"]),
        encoding="utf-8",
    )

    # 3) Etapa 3 (2D Mazars instantáneo) y Etapa 4 (2D Mazars diferido)
    def _escribir_nl(ruta_out: Path, w_fin: float, s_acero: float, s_comp: float, d_fin: float) -> None:
        lineas_dy = [cab_ext + "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,INST,COOR_X,COOR_Y,COOR_Z,DY"]
        lineas_v1 = [cab_ext + "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,EXTREMA,NOEUD,CMP,VALE"]
        lineas_sx = [cab_ext + "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,EXTREMA,NOEUD,CMP,VALE"]
        lineas_na = [cab_ext + "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,INST,COOR_X,COOR_Y,COOR_Z,N"]
        t_fis = ng["t_fis"]
        for k in range(26):
            t = k / 25.0
            if t <= t_fis:
                frac_el = t / t_fis
                w_k = ng["w_hom_timo_m"] * t
                d_k = 0.0
                ns_k = n_arm_lin * t
                sx_max_k = F_CTM * frac_el
                sx_min_k = ng["sigma_c_sup_hom_Pa"] * t
            else:
                alpha = (t - t_fis) / (1.0 - t_fis)
                w_k = ng["w_hom_timo_m"] * t_fis + alpha * (w_fin - ng["w_hom_timo_m"] * t_fis)
                d_k = d_fin * (1.0 - math.exp(-4.0 * alpha))
                ns_k = n_arm_lin * t_fis + alpha * (s_acero * A_S - n_arm_lin * t_fis)
                sx_max_k = F_CTM * (1.0 - 0.5 * alpha)
                sx_min_k = ng["sigma_c_sup_hom_Pa"] * t_fis + alpha * (s_comp - ng["sigma_c_sup_hom_Pa"] * t_fis)
            lineas_dy.append(
                "dy_centro       ,N331    ,resu    ,DEPL            ,{:2d},{:.5E}, 3.00000E+00, 0.00000E+00, 0.00000E+00, {:.6E}".format(
                    k, t, -w_k
                )
            )
            lineas_v1.append(
                "dano_v1         ,resu    ,VARI_NOEU       ,{:2d},{:.5E},MAX     ,N331    ,V1      , {:.6E}".format(
                    k, t, d_k
                )
            )
            lineas_sx.append(
                "sixx_horm       ,resu    ,SIGM_NOEU       ,{:2d},{:.5E},MAX     ,N331    ,SIXX    , {:.6E}".format(
                    k, t, sx_max_k
                )
            )
            lineas_sx.append(
                "sixx_horm       ,resu    ,SIGM_NOEU       ,{:2d},{:.5E},MIN     ,N341    ,SIXX    , {:.6E}".format(
                    k, t, sx_min_k
                )
            )
            lineas_na.append(
                "n_arm_centro    ,N332    ,resu    ,EFGE_NOEU       ,{:2d},{:.5E}, 3.00000E+00, 5.00000E-02, 0.00000E+00, {:.6E}".format(
                    k, t, ns_k
                )
            )

        bloques_txt = "\n\n".join([
            "\n".join(lineas_dy),
            "\n".join(lineas_v1),
            "\n".join(lineas_sx),
            "\n".join(lineas_na),
            cab_ext
            + "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,INST,COOR_X,COOR_Y,COOR_Z,DY\n"
            + "reac_izq        ,N1      ,resu    ,REAC_NODA       ,25, 1.00000E+00, 0.00000E+00, 0.00000E+00, 0.00000E+00, {:.6E}".format(ng["R_apoyo_N"]),
            cab_ext
            + "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,INST,COOR_X,COOR_Y,COOR_Z,DY\n"
            + "reac_der        ,N661    ,resu    ,REAC_NODA       ,25, 1.00000E+00, 6.00000E+00, 0.00000E+00, 0.00000E+00, {:.6E}".format(ng["R_apoyo_N"]),
        ])
        ruta_out.write_text(bloques_txt + "\n", encoding="utf-8")

    p3 = carpeta / "resultados_viga_2d_mazars.csv"
    _escribir_nl(
        p3,
        w_fin=ng["w_ec2_0_m"],
        s_acero=ng["sigma_s_cr_0_Pa"],
        s_comp=ng["sigma_c_sup_cr_0_Pa"],
        d_fin=0.88,
    )

    p4 = carpeta / "resultados_viga_diferido.csv"
    _escribir_nl(
        p4,
        w_fin=ng["w_ec2_inf_m"],
        s_acero=ng["sigma_s_cr_inf_Pa"],
        s_comp=ng["sigma_c_sup_cr_inf_Pa"],
        d_fin=0.86,
    )

    # Perfil vertical sintético de la etapa 3 (Estado II)
    prof3 = carpeta / "perfil_centro_2d_mazars.csv"
    y_na = ng["y_na_0_m"]
    s_sup = ng["sigma_c_sup_cr_0_Pa"]
    lineas_s = [cab_ext + "INTITULE,ABSC_CURV,COOR_X,COOR_Y,SIXX"]
    lineas_e = [cab_ext + "INTITULE,ABSC_CURV,COOR_X,COOR_Y,EPXX"]
    lineas_d = [cab_ext + "INTITULE,ABSC_CURV,COOR_X,COOR_Y,V1"]
    eps_sup = s_sup / E_C
    for idx in range(21):
        y_val = H_VIGA * idx / 20.0
        eps_val = eps_sup * (y_val - y_na) / (H_VIGA - y_na)
        if y_val >= y_na:
            sig_val = E_C * eps_val
            d_val = 0.0
        else:
            sig_val = 0.0
            d_val = 0.88 * (y_na - y_val) / y_na
        lineas_s.append("perfil_sixx_maz ,{:.5E}, 3.00000E+00,{:.5E},{:.6E}".format(y_val, y_val, sig_val))
        lineas_e.append("perfil_epxx_maz ,{:.5E}, 3.00000E+00,{:.5E},{:.6E}".format(y_val, y_val, eps_val))
        lineas_d.append("perfil_dano_maz ,{:.5E}, 3.00000E+00,{:.5E},{:.6E}".format(y_val, y_val, d_val))
    prof3.write_text(
        "\n\n".join(["\n".join(lineas_s), "\n".join(lineas_e), "\n".join(lineas_d)]) + "\n",
        encoding="utf-8",
    )

    return {
        "etapa1": p1,
        "etapa2": p2,
        "etapa3": p3,
        "etapa4": p4,
        "perfil3": prof3,
    }


# ---------------------------------------------------------------------------
# Formateo del informe comparativo
# ---------------------------------------------------------------------------
def formatear_informe(
    ng: Dict[str, float],
    e1: Optional[Dict[str, float]] = None,
    e2: Optional[Dict[str, float]] = None,
    e3: Optional[Dict[str, object]] = None,
    e4: Optional[Dict[str, object]] = None,
    perfiles: Optional[Dict[str, Dict[str, float]]] = None,
    modo_demo: bool = False,
) -> str:
    """Construye un informe textual completo de contraste analítico-numérico."""
    lineas: List[str] = []
    lineas.append("=" * 78)
    titulo = "PRÁCTICA 6 · VIGA DE HORMIGÓN ARMADO A FLEXIÓN (1D -> 2D MAZARS -> DIFERIDO)"
    if modo_demo:
        titulo += " [MODO DEMO]"
    lineas.append(titulo)
    lineas.append("=" * 78)

    lineas.append("\n1. NÚMERO GORDO ANALÍTICO (franja unitaria b = 1,0 m, L = 6,0 m, h = 0,50 m)")
    lineas.append("-" * 78)
    lineas.append(
        "  Armadura B500S: d' = {:.2f} m, d = {:.2f} m, rho_s = {:.2f} %, A_s = {:.2f} cm2/m".format(
            D_PRIMA, D_UTIL, RHO_S * 100.0, A_S * 1.0e4
        )
    )
    lineas.append(
        "  Carga uniforme: q = {:.2f} kN/m2 -> M_max = {:.2f} kN*m/m, V_max = {:.2f} kN/m".format(
            Q_CARGA / 1.0e3, ng["M_max_Nm"] / 1.0e3, ng["V_max_N"] / 1.0e3
        )
    )
    lineas.append(
        "  Fisuración:     M_fis = {:.2f} kN*m/m, q_fis = {:.2f} kN/m2 (INST_fis = {:.4f}, M/M_fis = {:.2f})".format(
            ng["M_fis_Nm"] / 1.0e3, ng["q_fis_Pa"] / 1.0e3, ng["t_fis"], ng["M_sobre_Mfis"]
        )
    )
    lineas.append(
        "  Capacidad últ.: M_u (0,85 f_cm) = {:.2f} kN*m/m (q_u = {:.2f} kN/m2, M/M_u = {:.1f} %)".format(
            ng["M_u_085_Nm"] / 1.0e3,
            ng["q_u_085_Pa"] / 1.0e3,
            100.0 * ng["M_max_Nm"] / ng["M_u_085_Nm"],
        )
    )
    lineas.append(
        "  Estado I bruto (1D):    I_g = {:.6f} m4, w_EB = {:.3f} mm (+cortante: {:.3f} mm), sigma = {:.2f} MPa".format(
            ng["I_g_m4"],
            ng["w_1d_eb_m"] * 1.0e3,
            ng["w_1d_timo_m"] * 1.0e3,
            ng["sigma_bruta_Pa"] / 1.0e6,
        )
    )
    lineas.append(
        "  Estado I homog. (2D):   n_0 = {:.2f}, I_hom = {:.6f} m4, w_hom = {:.3f} mm, "
        "sigma_c,inf = {:.2f} MPa ({:.2f} f_ctm), sigma_s = {:.1f} MPa".format(
            ng["n_0"],
            ng["I_hom_m4"],
            ng["w_hom_eb_m"] * 1.0e3,
            ng["sigma_c_inf_hom_Pa"] / 1.0e6,
            ng["sigma_c_inf_hom_Pa"] / F_CTM,
            ng["sigma_s_hom_Pa"] / 1.0e6,
        )
    )
    lineas.append(
        "  Estado II fisurado t=0: x_cr = {:.1f} mm (y_NA = {:.1f} mm), I_cr = {:.6f} m4, "
        "sigma_c,sup = {:.2f} MPa, sigma_s = {:.1f} MPa".format(
            ng["x_cr_0_m"] * 1.0e3,
            ng["y_na_0_m"] * 1.0e3,
            ng["I_cr_0_m4"],
            ng["sigma_c_sup_cr_0_Pa"] / 1.0e6,
            ng["sigma_s_cr_0_Pa"] / 1.0e6,
        )
    )
    lineas.append(
        "  Flechas analíticas t=0: w_EC2 = {:.3f} mm (L/{:.0f}), w_Branson = {:.3f} mm, w_II,puro = {:.3f} mm".format(
            ng["w_ec2_0_m"] * 1.0e3,
            L_VIGA / ng["w_ec2_0_m"],
            ng["w_branson_0_m"] * 1.0e3,
            ng["w_cr_0_m"] * 1.0e3,
        )
    )
    lineas.append(
        "  Largo plazo (phi=2,0):  E_c,eff = {:.2f} GPa, n_inf = {:.2f}, x_cr = {:.1f} mm, "
        "sigma_s = {:.1f} MPa, w_EC2,inf = {:.3f} mm (w_inf/w_0 = {:.2f})".format(
            E_C_EFF / 1.0e9,
            ng["n_inf"],
            ng["x_cr_inf_m"] * 1.0e3,
            ng["sigma_s_cr_inf_Pa"] / 1.0e6,
            ng["w_ec2_inf_m"] * 1.0e3,
            ng["ratio_dif_ec2"],
        )
    )

    lineas.append("\n2. CONTRASTE DE RESULTADOS CODE_ASTER POR ETAPA")
    lineas.append("-" * 78)
    lineas.append(
        "  {:<26s} {:>10s} {:>8s} {:>11s} {:>11s} {:>7s}".format(
            "Etapa", "Flecha mm", "L / w", "sigma_s MPa", "sigma_c MPa", "V1 max"
        )
    )
    lineas.append("  " + "-" * 74)

    if e1 is not None:
        w1 = e1["flecha_m"]
        err_w1 = 100.0 * (w1 - ng["w_1d_eb_m"]) / ng["w_1d_eb_m"]
        s1 = e1.get("sigma_max_Pa", 0.0) / 1.0e6
        lineas.append(
            "  {:<26s} {:10.3f} {:8.0f} {:>11s} {:11.2f} {:>7s}".format(
                "1. 1D POU_D_E lineal",
                w1 * 1.0e3,
                L_VIGA / w1 if w1 > 0 else 0.0,
                "--",
                s1,
                "--",
            )
        )
        lineas.append(
            "     -> Desvío vs w_EB = {:+.2f} %; M_max = {:.2f} kN*m/m; suma R_y = {:.2f} kN/m".format(
                err_w1,
                e1.get("M_max_Nm", 0.0) / 1.0e3,
                e1.get("suma_reac_N", 0.0) / 1.0e3,
            )
        )

    if e2 is not None:
        w2 = e2["flecha_m"]
        err_w2 = 100.0 * (w2 - ng["w_hom_timo_m"]) / ng["w_hom_timo_m"]
        ss2 = e2["sigma_s_Pa"] / 1.0e6
        sc2_max = e2.get("sixx_max_Pa", 0.0) / 1.0e6
        lineas.append(
            "  {:<26s} {:10.3f} {:8.0f} {:11.2f} {:11.2f} {:>7s}".format(
                "2. 2D C_PLAN+BARRE lineal",
                w2 * 1.0e3,
                L_VIGA / w2 if w2 > 0 else 0.0,
                ss2,
                sc2_max,
                "--",
            )
        )
        lineas.append(
            "     -> Desvío vs w_hom,Timo = {:+.2f} %; tracción hormigón = {:.2f} MPa ({:.2f} f_ctm -> FISURADA)".format(
                err_w2, sc2_max, sc2_max / (F_CTM / 1.0e6)
            )
        )

    if e3 is not None:
        w3 = float(e3["flecha_m"])
        ss3 = float(e3["sigma_s_Pa"]) / 1.0e6
        sc3_min = float(e3.get("sixx_min_Pa", 0.0)) / 1.0e6
        v1_3 = float(e3.get("dano_max", 0.0))
        lineas.append(
            "  {:<26s} {:10.3f} {:8.0f} {:11.2f} {:11.2f} {:7.3f}".format(
                "3. 2D MAZARS instantáneo",
                w3 * 1.0e3,
                L_VIGA / w3 if w3 > 0 else 0.0,
                ss3,
                sc3_min,
                v1_3,
            )
        )
        t_fis_n = e3.get("t_fis_num")
        q_fis_n = e3.get("q_fis_num_Pa")
        extra_3 = "     -> Pasos = {}".format(e3["n_pasos"])
        if t_fis_n is not None and q_fis_n is not None:
            extra_3 += "; inicio daño t_fis = {:.3f} (q = {:.1f} kN/m2)".format(
                float(t_fis_n), float(q_fis_n) / 1.0e3
            )
        if e2 is not None and e2["flecha_m"] > 0.0:
            extra_3 += "; w_Mazars / w_2D,lin = {:.2f}x".format(w3 / e2["flecha_m"])
        lineas.append(extra_3)

    if e4 is not None:
        w4 = float(e4["flecha_m"])
        ss4 = float(e4["sigma_s_Pa"]) / 1.0e6
        sc4_min = float(e4.get("sixx_min_Pa", 0.0)) / 1.0e6
        v1_4 = float(e4.get("dano_max", 0.0))
        lineas.append(
            "  {:<26s} {:10.3f} {:8.0f} {:11.2f} {:11.2f} {:7.3f}".format(
                "4. 2D MAZARS diferido",
                w4 * 1.0e3,
                L_VIGA / w4 if w4 > 0 else 0.0,
                ss4,
                sc4_min,
                v1_4,
            )
        )
        extra_4 = "     -> Pasos = {}".format(e4["n_pasos"])
        if e3 is not None and float(e3["flecha_m"]) > 0.0:
            extra_4 += "; relación diferida w_inf / w_0 = {:.2f}x".format(
                w4 / float(e3["flecha_m"])
            )
        if e2 is not None and e2["flecha_m"] > 0.0:
            extra_4 += "; w_inf / w_2D,lin = {:.2f}x".format(w4 / e2["flecha_m"])
        lineas.append(extra_4)

    if perfiles:
        lineas.append("\n3. PERFILES VERTICALES EN CENTRO DE VANO (x = 3,0 m)")
        lineas.append("-" * 78)
        for nombre, datos in perfiles.items():
            partes = ["  {}:".format(nombre)]
            if "y_na_m" in datos:
                partes.append("y_NA = {:.1f} mm".format(datos["y_na_m"] * 1.0e3))
            if "F_hormigon_N" in datos:
                partes.append("F_c = {:.1f} kN/m".format(datos["F_hormigon_N"] / 1.0e3))
            if "M_hormigon_sobre_arm_Nm" in datos:
                partes.append(
                    "M_c(y=d') = {:.1f} kN*m/m".format(
                        datos["M_hormigon_sobre_arm_Nm"] / 1.0e3
                    )
                )
            if "altura_fisurada_m" in datos:
                partes.append(
                    "h_fis(V1>0,05) = {:.1f} mm".format(datos["altura_fisurada_m"] * 1.0e3)
                )
            lineas.append(" ".join(partes))

    lineas.append("=" * 78)
    return "\n".join(lineas)


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Punto de entrada CLI del postprocesador."""
    parser = argparse.ArgumentParser(
        description=(
            "Postproceso y contraste analítico-numérico de la Práctica 6 "
            "(viga de hormigón armado a flexión)."
        )
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        help="Ejecuta una demostración autosuficiente con CSV sintéticos realistas.",
    )
    parser.add_argument(
        "--carpeta",
        type=str,
        default=None,
        help="Carpeta con los ficheros CSV estándar de resultados reales.",
    )
    parser.add_argument("--etapa1", type=str, default=None, help="CSV de la Etapa 1 (1D).")
    parser.add_argument("--etapa2", type=str, default=None, help="CSV de la Etapa 2 (2D lineal).")
    parser.add_argument("--etapa3", type=str, default=None, help="CSV de la Etapa 3 (2D Mazars).")
    parser.add_argument("--etapa4", type=str, default=None, help="CSV de la Etapa 4 (2D diferido).")
    parser.add_argument("--perfil2", type=str, default=None, help="CSV perfil centro Etapa 2.")
    parser.add_argument("--perfil3", type=str, default=None, help="CSV perfil centro Etapa 3.")
    parser.add_argument("--perfil4", type=str, default=None, help="CSV perfil centro Etapa 4.")
    args = parser.parse_args(argv)

    ng = calcular_numero_gordo()

    try:
        if args.demo:
            with tempfile.TemporaryDirectory(prefix="p06_demo_") as tmp:
                rutas = _escribir_demo_csvs(Path(tmp), ng)
                e1 = parsear_etapa1_1d(rutas["etapa1"])
                e2 = parsear_etapa2_2d_lineal(rutas["etapa2"])
                e3 = parsear_etapa_nolineal(rutas["etapa3"])
                e4 = parsear_etapa_nolineal(rutas["etapa4"])
                perfiles = {"Etapa 3 (Mazars t=0)": analizar_perfil_centro(rutas["perfil3"])}
            print(formatear_informe(ng, e1, e2, e3, e4, perfiles, modo_demo=True))
            return 0

        rutas_etapa: Dict[str, Optional[Path]] = {
            "etapa1": Path(args.etapa1) if args.etapa1 else None,
            "etapa2": Path(args.etapa2) if args.etapa2 else None,
            "etapa3": Path(args.etapa3) if args.etapa3 else None,
            "etapa4": Path(args.etapa4) if args.etapa4 else None,
            "perfil2": Path(args.perfil2) if args.perfil2 else None,
            "perfil3": Path(args.perfil3) if args.perfil3 else None,
            "perfil4": Path(args.perfil4) if args.perfil4 else None,
        }

        if args.carpeta:
            base = Path(args.carpeta)
            mapa_auto = {
                "etapa1": base / "resultados_viga_1d.csv",
                "etapa2": base / "resultados_viga_2d_lineal.csv",
                "etapa3": base / "resultados_viga_2d_mazars.csv",
                "etapa4": base / "resultados_viga_diferido.csv",
                "perfil2": base / "perfil_centro_2d_lineal.csv",
                "perfil3": base / "perfil_centro_2d_mazars.csv",
                "perfil4": base / "perfil_centro_diferido.csv",
            }
            for clave, candidato in mapa_auto.items():
                if rutas_etapa[clave] is None and candidato.is_file():
                    rutas_etapa[clave] = candidato

        e1 = parsear_etapa1_1d(rutas_etapa["etapa1"]) if rutas_etapa["etapa1"] else None
        e2 = parsear_etapa2_2d_lineal(rutas_etapa["etapa2"]) if rutas_etapa["etapa2"] else None
        e3 = parsear_etapa_nolineal(rutas_etapa["etapa3"]) if rutas_etapa["etapa3"] else None
        e4 = parsear_etapa_nolineal(rutas_etapa["etapa4"]) if rutas_etapa["etapa4"] else None

        perfiles: Dict[str, Dict[str, float]] = {}
        if rutas_etapa["perfil2"]:
            perfiles["Etapa 2 (2D lineal)"] = analizar_perfil_centro(rutas_etapa["perfil2"])
        if rutas_etapa["perfil3"]:
            perfiles["Etapa 3 (2D Mazars)"] = analizar_perfil_centro(rutas_etapa["perfil3"])
        if rutas_etapa["perfil4"]:
            perfiles["Etapa 4 (2D diferido)"] = analizar_perfil_centro(rutas_etapa["perfil4"])

        print(formatear_informe(ng, e1, e2, e3, e4, perfiles or None, modo_demo=False))
        return 0
    except (FileNotFoundError, ValueError, KeyError) as exc:
        print("Error en postproceso_p06: {}".format(exc), file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
