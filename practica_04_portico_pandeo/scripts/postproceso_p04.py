#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Postprocesador y verificador analitico de la Practica 4 (Portico metalico).

Compara las cuatro etapas metodologicas de la practica:
  1. Numero gordo analitico (estatica lineal, pandeo de Euler/Timoshenko en
     portico biempotrado, amplificacion P-Delta e imperfeccion global EC3).
  2. Modelo lineal 1D (``portico_lineal.comm``, ``POU_D_T``).
  3. Pandeo lineal (``portico_pandeo.comm``, ``MODE_FLAMB``).
  4. No linealidad geometrica (``portico_nolineal.comm``, ``POU_D_T_GD``).

Sin dependencias externas (solo biblioteca estandar de Python 3).

Uso:
    python3 postproceso_p04.py --demo
    python3 postproceso_p04.py --dir /ruta/resultados_reales
    python3 postproceso_p04.py --lineal r_lin.csv --pandeo r_pan.csv --nolineal r_nl.csv
"""

import argparse
import csv
import io
import math
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Parametros fisicos canonicos de la Practica 4 (unidades SI)
# ---------------------------------------------------------------------------
LUZ_L = 8.0                 # luz entre pilares [m]
ALTURA_H = 6.0              # altura de pilares [m]

E_ACERO = 210.0e9           # modulo de Young S275 [Pa]
NU_ACERO = 0.30             # coeficiente de Poisson [-]
G_ACERO = E_ACERO / (2.0 * (1.0 + NU_ACERO))  # modulo de cortante [Pa]
RHO_ACERO = 7850.0          # densidad [kg/m^3]
FY_ACERO = 275.0e6          # limite elastico S275 [Pa]

# Pilares: HEB 140 (flexion por eje fuerte en plano XY -> IZ)
A_PILAR = 42.96e-4          # area [m^2]
IZ_PILAR = 1509.0e-8        # inercia eje fuerte [m^4]
IY_PILAR = 549.7e-8         # inercia eje debil [m^4]
JX_PILAR = 20.06e-8         # constante de torsion [m^4]
AY_PILAR = 3.2844           # factor de cortante A/Avz [-]
RY_PILAR = 0.070            # semialtura h/2 [m]
WEL_PILAR = IZ_PILAR / RY_PILAR  # modulo resistente elastico [m^3]

# Dintel: IPE 240 (flexion por eje fuerte en plano XY -> IZ)
A_DINTEL = 39.12e-4         # area [m^2]
IZ_DINTEL = 3892.0e-8       # inercia eje fuerte [m^4]
IY_DINTEL = 283.6e-8        # inercia eje debil [m^4]
JX_DINTEL = 12.88e-8        # constante de torsion [m^4]
AY_DINTEL = 2.0439          # factor de cortante A/Avz [-]
RY_DINTEL = 0.120           # semialtura h/2 [m]
WEL_DINTEL = IZ_DINTEL / RY_DINTEL

# Cargas canonicas
F_H_VIENTO = 15.0e3         # viento horizontal en nudo_izq (+X) [N]
P_SERV = 450.0e3            # carga vertical de servicio por pilar [N]
P_REF_PANDEO = 100.0e3      # carga vertical de referencia en pandeo [N]
P_MAX_NL = 600.0e3          # carga vertical maxima por pilar en Etapa 4 [N]
PHI_0_EC3 = 1.0 / 300.0     # desplome inicial global EC3 (e_0 = H/300 = 20 mm)
E_0_IMP = ALTURA_H * PHI_0_EC3
T_FIN_VIENTO = 0.10         # instante fin Fase 1 (viento puro) en Etapa 4
T_SERV_NL = T_FIN_VIENTO + (1.0 - T_FIN_VIENTO) * (P_SERV / P_MAX_NL)  # 0,775

TOL_COORD = 1.0e-3          # tolerancia identificacion nodal por coordenadas [m]


# ---------------------------------------------------------------------------
# 1. Calculos analiticos exactos ("numero gordo")
# ---------------------------------------------------------------------------
def relacion_rigidez_rho() -> float:
    """Relacion adimensional de rigidez dintel/pilar: rho = (Ib/L)/(Ic/H)."""
    return (IZ_DINTEL / LUZ_L) / (IZ_PILAR / ALTURA_H)


def resolver_biseccion(func, a: float, b: float, n_iter: int = 100) -> float:
    """Resuelve func(x) = 0 en [a, b] por biseccion con cambio de signo."""
    fa = func(a)
    fb = func(b)
    if fa * fb > 0.0:
        raise ValueError(
            "La funcion no cambia de signo en [{}, {}]: fa={}, fb={}.".format(
                a, b, fa, fb
            )
        )
    lo, hi = a, b
    for _ in range(n_iter):
        mid = 0.5 * (lo + hi)
        fm = func(mid)
        if fa * fm <= 0.0:
            hi = mid
            fb = fm
        else:
            lo = mid
            fa = fm
    return 0.5 * (lo + hi)


def calcular_analitico_lineal(
    f_h: float = F_H_VIENTO, p_serv: float = P_SERV
) -> Dict[str, float]:
    """Solucion elastica lineal de 1.er orden (Euler-Bernoulli, inextensible)."""
    rho = relacion_rigidez_rho()
    k_lat = (
        (24.0 * E_ACERO * IZ_PILAR / (ALTURA_H ** 3))
        * (1.0 + 6.0 * rho)
        / (4.0 + 6.0 * rho)
    )
    delta_0 = f_h / k_lat
    theta_0 = (6.0 / (ALTURA_H * (4.0 + 6.0 * rho))) * delta_0
    m_base = (f_h * ALTURA_H / 4.0) * (2.0 + 6.0 * rho) / (1.0 + 6.0 * rho)
    m_nudo = (f_h * ALTURA_H / 4.0) * (6.0 * rho) / (1.0 + 6.0 * rho)
    dy_axial = -p_serv * ALTURA_H / (E_ACERO * A_PILAR)
    sigma_axil = p_serv / A_PILAR
    sigma_flex = m_base / WEL_PILAR
    sigma_max = sigma_axil + sigma_flex
    n_pl = A_PILAR * FY_ACERO
    m_el = WEL_PILAR * FY_ACERO

    return {
        "rho": rho,
        "k_lat": k_lat,
        "delta_0": delta_0,
        "theta_0": theta_0,
        "m_base": m_base,
        "m_nudo": m_nudo,
        "dy_axial": dy_axial,
        "sigma_axil": sigma_axil,
        "sigma_flex": sigma_flex,
        "sigma_max": sigma_max,
        "ratio_plast": sigma_max / FY_ACERO,
        "n_pl": n_pl,
        "m_el": m_el,
    }


def calcular_analitico_pandeo(p_serv: float = P_SERV) -> Dict[str, float]:
    """Cargas criticas exactas de pandeo en plano XY (modos 1 y 2).

    - Modo 1 (traslacional / antisimetrico):
        mu_1 * cos(mu_1) + 6 * rho * sin(mu_1) = 0,  mu_1 in (pi/2, pi)
    - Modo 2 (intraslacional / simetrico, resorte rotacional K_b = 2*E*Ib/L):
        det = (cos(mu)-1)*(-sin(mu) + r*(cos(mu)-1))
              - (sin(mu)-mu)*(-cos(mu) - r*sin(mu)) = 0, r = 2*rho/mu
    Incluye la correccion por cortante de Timoshenko-Engesser:
        P_cr_Tim = P_cr_EB / (1 + P_cr_EB * AY / (G * A))
    """
    rho = relacion_rigidez_rho()

    # Modo 1: pandeo traslacional (sway)
    def f_modo1(mu: float) -> float:
        return mu * math.cos(mu) + 6.0 * rho * math.sin(mu)

    mu_1 = resolver_biseccion(f_modo1, 0.5 * math.pi + 1.0e-6, math.pi - 1.0e-6)
    beta_1 = math.pi / mu_1
    lk_1 = beta_1 * ALTURA_H
    p_cr1_eb = (mu_1 ** 2) * E_ACERO * IZ_PILAR / (ALTURA_H ** 2)
    p_cr1_tim = p_cr1_eb / (1.0 + p_cr1_eb * AY_PILAR / (G_ACERO * A_PILAR))

    # Modo 2: pandeo simetrico intraslacional (non-sway)
    def f_modo2(mu: float) -> float:
        c = math.cos(mu)
        s = math.sin(mu)
        r = 2.0 * rho / mu
        return (c - 1.0) * (-s + r * (c - 1.0)) - (s - mu) * (-c - r * s)

    mu_2 = resolver_biseccion(f_modo2, 4.50, 2.0 * math.pi - 1.0e-4)
    beta_2 = math.pi / mu_2
    lk_2 = beta_2 * ALTURA_H
    p_cr2_eb = (mu_2 ** 2) * E_ACERO * IZ_PILAR / (ALTURA_H ** 2)
    p_cr2_tim = p_cr2_eb / (1.0 + p_cr2_eb * AY_PILAR / (G_ACERO * A_PILAR))

    n_pl = A_PILAR * FY_ACERO
    lambda_bar = math.sqrt(n_pl / p_cr1_eb)
    alpha_cr_serv = p_cr1_eb / p_serv

    return {
        "rho": rho,
        "mu_1": mu_1,
        "beta_1": beta_1,
        "lk_1": lk_1,
        "p_cr1_eb": p_cr1_eb,
        "p_cr1_tim": p_cr1_tim,
        "mu_2": mu_2,
        "beta_2": beta_2,
        "lk_2": lk_2,
        "p_cr2_eb": p_cr2_eb,
        "p_cr2_tim": p_cr2_tim,
        "n_pl": n_pl,
        "ratio_pcr_npl": p_cr1_eb / n_pl,
        "lambda_bar": lambda_bar,
        "alpha_cr_serv": alpha_cr_serv,
    }


def instante_a_cargas(inst: float) -> Tuple[float, float, float]:
    """Devuelve (P_pilar, F_H_viento, H_imp_total) para un instante INST in [0, 1]."""
    if inst <= T_FIN_VIENTO:
        frac_v = max(0.0, inst / T_FIN_VIENTO)
        return 0.0, frac_v * F_H_VIENTO, 0.0
    frac_p = min(1.0, (inst - T_FIN_VIENTO) / (1.0 - T_FIN_VIENTO))
    p_pilar = frac_p * P_MAX_NL
    h_imp_total = 2.0 * PHI_0_EC3 * p_pilar
    return p_pilar, F_H_VIENTO, h_imp_total


def solucion_segundo_orden(p_pilar: float, f_h_eq: float) -> Dict[str, float]:
    """Solucion analitica exacta de 2.o orden (ecuacion diferencial P-Delta) en EB.

    Devuelve desplazamiento lateral delta, giro en dintel theta, momentos en
    base y nudo por pilar, factor de amplificacion respecto a 1.er orden y
    tension maxima en fibra extrema de la base del pilar.
    """
    lin = calcular_analitico_lineal(f_h=f_h_eq, p_serv=p_pilar)
    pandeo = calcular_analitico_pandeo(p_serv=max(p_pilar, 1.0))
    p_cr1 = pandeo["p_cr1_eb"]
    if p_pilar >= p_cr1:
        raise ValueError("La carga vertical P debe ser estrictamente menor que P_cr1.")

    if p_pilar <= 1.0e-6:
        delta = lin["delta_0"]
        theta = lin["theta_0"]
        m_base = lin["m_base"]
        m_nudo = lin["m_nudo"]
    else:
        v_col = 0.5 * f_h_eq
        k_b = 6.0 * E_ACERO * IZ_DINTEL / LUZ_L
        k = math.sqrt(p_pilar / (E_ACERO * IZ_PILAR))
        mu = k * ALTURA_H
        denom = p_pilar * math.cos(mu) + k_b * k * math.sin(mu)
        rhs = (v_col * ALTURA_H / mu) * math.sin(mu) - k_b * (v_col / p_pilar) * (
            math.cos(mu) - 1.0
        )
        c0 = rhs / denom
        theta = c0 * k * math.sin(mu) + (v_col / p_pilar) * (math.cos(mu) - 1.0)
        delta = c0 * (1.0 - math.cos(mu)) + (v_col * ALTURA_H / (p_pilar * mu)) * (
            math.sin(mu) - mu
        )
        m_base = p_pilar * c0
        m_nudo = k_b * theta

    k_amp_ec3 = 1.0 / (1.0 - p_pilar / p_cr1)
    delta_amp_ec3 = lin["delta_0"] * k_amp_ec3
    sigma_max = p_pilar / A_PILAR + m_base / WEL_PILAR

    return {
        "p_pilar": p_pilar,
        "f_h_eq": f_h_eq,
        "delta_exact": delta,
        "delta_ec3": delta_amp_ec3,
        "k_amp_ec3": k_amp_ec3,
        "theta": theta,
        "m_base": m_base,
        "m_nudo": m_nudo,
        "sigma_max": sigma_max,
    }


# ---------------------------------------------------------------------------
# 2. Lector tolerante de CSV generados por Code_Aster (IMPR_TABLE)
# ---------------------------------------------------------------------------
def _es_numero(texto: str) -> bool:
    try:
        float(texto)
        return True
    except ValueError:
        return False


def leer_tablas_aster(ruta_csv: Path) -> List[Dict[str, object]]:
    """Lee un fichero CSV de Code_Aster (FORMAT='TABLEAU', SEPARATEUR=',').

    Soporta multiples tablas concatenadas en la misma unidad logica, lineas de
    comentario '#', espacios alrededor de comas y saltos de linea CRLF/LF.
    Devuelve una lista de diccionarios ``{'headers': [...], 'rows': [{...}]}``.
    """
    contenido = Path(ruta_csv).read_text(encoding="utf-8", errors="replace")
    return parsear_tablas_aster_texto(contenido)


def parsear_tablas_aster_texto(contenido: str) -> List[Dict[str, object]]:
    """Parsea el texto completo de un CSV de Code_Aster en bloques de tablas."""
    tablas = []  # type: List[Dict[str, object]]
    headers_actuales = None  # type: Optional[List[str]]
    filas_actuales = []  # type: List[Dict[str, str]]

    def cerrar_bloque() -> None:
        nonlocal headers_actuales, filas_actuales
        if headers_actuales is not None and filas_actuales:
            tablas.append({"headers": headers_actuales, "rows": filas_actuales})
        headers_actuales = None
        filas_actuales = []

    for linea_raw in contenido.splitlines():
        linea = linea_raw.strip()
        if not linea or linea.startswith("#"):
            cerrar_bloque()
            continue

        campos = [c.strip() for c in next(csv.reader(io.StringIO(linea)))]
        if not campos or all(c == "" for c in campos):
            continue

        # Una cabecera no tiene campos numericos y suele empezar por una clave
        # alfabetica como INTITULE, NUME_ORDRE, NUME_MODE, CHAR_CRIT, etc.
        es_cabecera = headers_actuales is None or (
            all(not _es_numero(c) for c in campos if c != "")
            and any(
                c in ("INTITULE", "NUME_ORDRE", "NUME_MODE", "CHAR_CRIT", "INST")
                for c in campos
            )
        )
        if es_cabecera:
            cerrar_bloque()
            headers_actuales = campos
            filas_actuales = []
            continue

        fila = {}  # type: Dict[str, str]
        for idx, col in enumerate(headers_actuales):
            fila[col] = campos[idx] if idx < len(campos) else ""
        filas_actuales.append(fila)

    cerrar_bloque()
    return tablas


def _identificar_nodo(fila: Dict[str, str]) -> Optional[str]:
    """Identifica el grupo nodal canonico a partir de (COOR_X, COOR_Y)."""
    if "COOR_X" not in fila or "COOR_Y" not in fila:
        return None
    if not fila["COOR_X"] or not fila["COOR_Y"]:
        return None
    x = float(fila["COOR_X"])
    y = float(fila["COOR_Y"])
    objetivos = {
        "base_izq": (0.0, 0.0),
        "base_der": (LUZ_L, 0.0),
        "nudo_izq": (0.0, ALTURA_H),
        "nudo_der": (LUZ_L, ALTURA_H),
        "centro_dintel": (0.5 * LUZ_L, ALTURA_H),
    }
    for nombre, (tx, ty) in objetivos.items():
        if abs(x - tx) <= TOL_COORD and abs(y - ty) <= TOL_COORD:
            return nombre
    return None


def _agrupar_por_intitule(
    tablas: Sequence[Dict[str, object]]
) -> Dict[str, List[Dict[str, str]]]:
    """Agrupa las filas de tablas POST_RELEVE_T por su campo INTITULE."""
    por_titulo = {}  # type: Dict[str, List[Dict[str, str]]]
    for bloque in tablas:
        for fila in bloque["rows"]:  # type: ignore[index]
            titulo = fila.get("INTITULE", "").strip()
            if titulo:
                por_titulo.setdefault(titulo, []).append(fila)
    return por_titulo


def extraer_resultados_lineal_texto(texto: str) -> Dict[str, float]:
    """Extrae desplazamientos, momentos y tensiones de un CSV lineal Code_Aster."""
    tablas = parsear_tablas_aster_texto(texto)
    grupos = _agrupar_por_intitule(tablas)

    res = {}  # type: Dict[str, float]
    for fila in grupos.get("depl_nudos", []):
        nodo = _identificar_nodo(fila)
        if nodo == "nudo_izq":
            res["dx_nudo_izq"] = float(fila["DX"])
            res["dy_nudo_izq"] = float(fila["DY"])
            res["drz_nudo_izq"] = float(fila["DRZ"])
        elif nodo == "nudo_der":
            res["dx_nudo_der"] = float(fila["DX"])
            res["dy_nudo_der"] = float(fila["DY"])
        elif nodo == "centro_dintel":
            res["dx_centro"] = float(fila["DX"])
            res["dy_centro"] = float(fila["DY"])

    for fila in grupos.get("reac_bases", []):
        nodo = _identificar_nodo(fila)
        if nodo == "base_izq":
            res["rx_base_izq"] = float(fila["DX"])
            res["ry_base_izq"] = float(fila["DY"])
            res["m_base_izq_reac"] = abs(float(fila["DRZ"]))
        elif nodo == "base_der":
            res["rx_base_der"] = float(fila["DX"])
            res["ry_base_der"] = float(fila["DY"])
            res["m_base_der_reac"] = abs(float(fila["DRZ"]))

    for fila in grupos.get("efge_bases", []):
        nodo = _identificar_nodo(fila)
        if nodo == "base_izq":
            res["n_base_izq"] = float(fila["N"])
            res["vy_base_izq"] = float(fila["VY"])
            res["m_base_izq"] = abs(float(fila["MFZ"]))
        elif nodo == "base_der":
            res["n_base_der"] = float(fila["N"])
            res["m_base_der"] = abs(float(fila["MFZ"]))

    for fila in grupos.get("efge_nudos", []):
        nodo = _identificar_nodo(fila)
        if nodo == "nudo_izq":
            res["m_nudo_izq"] = abs(float(fila["MFZ"]))
        elif nodo == "nudo_der":
            res["m_nudo_der"] = abs(float(fila["MFZ"]))

    for fila in grupos.get("sipo_bases", []):
        nodo = _identificar_nodo(fila)
        if nodo == "base_izq":
            sn = abs(float(fila["SN"]))
            smfz = abs(float(fila["SMFZ"]))
            res["sn_base_izq"] = sn
            res["smfz_base_izq"] = smfz
            res["sigma_max_base_izq"] = sn + smfz

    if "m_base_izq" not in res and "m_base_izq_reac" in res:
        res["m_base_izq"] = res["m_base_izq_reac"]
    if "sigma_max_base_izq" not in res and "m_base_izq" in res:
        n_abs = abs(res.get("n_base_izq", res.get("ry_base_izq", P_SERV)))
        res["sigma_max_base_izq"] = n_abs / A_PILAR + res["m_base_izq"] / WEL_PILAR

    return res


def extraer_resultados_lineal(ruta_csv: Path) -> Dict[str, float]:
    """Extrae desplazamientos, momentos y tensiones de resultados_portico_lineal.csv."""
    texto = Path(ruta_csv).read_text(encoding="utf-8", errors="replace")
    return extraer_resultados_lineal_texto(texto)


def extraer_resultados_pandeo_texto(
    texto: str, p_ref: float = P_REF_PANDEO
) -> List[Dict[str, object]]:
    """Extrae los modos de pandeo y sus cargas criticas de un CSV Code_Aster.

    Acepta CHAR_CRIT con signo negativo o positivo (convencion Code_Aster:
    compresion -> CHAR_CRIT < 0) y clasifica cada modo como traslacional
    (sway) o intraslacional (non-sway) si la tabla ``modos_nudos`` esta presente.
    """
    tablas = parsear_tablas_aster_texto(texto)
    modos = []  # type: List[Dict[str, object]]
    despl_por_orden = {}  # type: Dict[int, Dict[str, float]]

    for bloque in tablas:
        headers = bloque["headers"]  # type: ignore[index]
        rows = bloque["rows"]  # type: ignore[index]
        if "INTITULE" in headers:
            for fila in rows:
                if fila.get("INTITULE", "").strip() != "modos_nudos":
                    continue
                nodo = _identificar_nodo(fila)
                if nodo is None:
                    continue
                orden = int(float(fila.get("NUME_ORDRE", "1")))
                despl_por_orden.setdefault(orden, {})[nodo] = float(fila["DX"])
        elif "CHAR_CRIT" in headers:
            for idx, fila in enumerate(rows, start=1):
                if not fila.get("CHAR_CRIT"):
                    continue
                char_crit = float(fila["CHAR_CRIT"])
                orden = int(float(fila.get("NUME_ORDRE", fila.get("NUME_MODE", idx))))
                modos.append(
                    {
                        "orden": orden,
                        "char_crit_raw": char_crit,
                        "factor_crit": abs(char_crit),
                        "p_cr": abs(char_crit) * p_ref,
                        "tipo": "desconocido",
                    }
                )

    # Clasificar cada modo por desplazamiento lateral de cabeza de pilares
    for modo in modos:
        orden = int(modo["orden"])  # type: ignore[arg-type]
        d_nudos = despl_por_orden.get(orden, {})
        if "nudo_izq" in d_nudos and "nudo_der" in d_nudos:
            dx_i = d_nudos["nudo_izq"]
            dx_d = d_nudos["nudo_der"]
            if max(abs(dx_i), abs(dx_d)) > 0.1 and dx_i * dx_d > 0.0:
                modo["tipo"] = "traslacional (sway)"
            else:
                modo["tipo"] = "intraslacional (no-sway)"

    modos.sort(key=lambda m: float(m["p_cr"]))  # type: ignore[arg-type]
    return modos


def extraer_resultados_pandeo(
    ruta_csv: Path, p_ref: float = P_REF_PANDEO
) -> List[Dict[str, object]]:
    """Extrae los modos de pandeo y sus cargas criticas de resultados_portico_pandeo.csv."""
    texto = Path(ruta_csv).read_text(encoding="utf-8", errors="replace")
    return extraer_resultados_pandeo_texto(texto, p_ref=p_ref)


def extraer_resultados_nolineal_texto(texto: str) -> List[Dict[str, float]]:
    """Extrae la curva carga-desplazamiento y momento en base de un CSV Etapa 4."""
    tablas = parsear_tablas_aster_texto(texto)
    grupos = _agrupar_por_intitule(tablas)

    por_inst = {}  # type: Dict[float, Dict[str, float]]

    def obtener_registro(inst: float) -> Dict[str, float]:
        clave = round(inst, 6)
        if clave not in por_inst:
            p_pilar, f_h, h_imp = instante_a_cargas(inst)
            por_inst[clave] = {
                "inst": inst,
                "p_pilar": p_pilar,
                "f_h": f_h,
                "h_imp": h_imp,
                "f_h_eq": f_h + h_imp,
            }
        return por_inst[clave]

    for fila in grupos.get("nl_dx_nudo_izq", []):
        reg = obtener_registro(float(fila["INST"]))
        reg["dx_nudo_izq"] = float(fila["DX"])
        reg["dy_nudo_izq"] = float(fila["DY"])
        reg["drz_nudo_izq"] = float(fila["DRZ"])

    for fila in grupos.get("nl_dx_nudo_der", []):
        reg = obtener_registro(float(fila["INST"]))
        reg["dx_nudo_der"] = float(fila["DX"])

    for fila in grupos.get("nl_reac_izq", []):
        reg = obtener_registro(float(fila["INST"]))
        reg["rx_base_izq"] = float(fila["DX"])
        reg["ry_base_izq"] = float(fila["DY"])
        reg["m_base_izq_reac"] = abs(float(fila["DRZ"]))

    for fila in grupos.get("nl_reac_der", []):
        reg = obtener_registro(float(fila["INST"]))
        reg["rx_base_der"] = float(fila["DX"])
        reg["ry_base_der"] = float(fila["DY"])
        reg["m_base_der_reac"] = abs(float(fila["DRZ"]))

    for fila in grupos.get("nl_sief_base_izq", []):
        reg = obtener_registro(float(fila["INST"]))
        reg["n_base_izq"] = float(fila["N"])
        reg["vy_base_izq"] = float(fila["VY"])
        reg["m_base_izq_sief"] = abs(float(fila["MFZ"]))

    curva = [por_inst[k] for k in sorted(por_inst.keys())]
    for reg in curva:
        m_base = reg.get("m_base_izq_reac", reg.get("m_base_izq_sief", 0.0))
        reg["m_base_izq"] = m_base
        n_abs = abs(reg.get("n_base_izq", reg.get("ry_base_izq", reg["p_pilar"])))
        reg["sigma_max_base_izq"] = n_abs / A_PILAR + m_base / WEL_PILAR
    return curva


def extraer_resultados_nolineal(ruta_csv: Path) -> List[Dict[str, float]]:
    """Extrae la curva carga-desplazamiento y momento en base de resultados_portico_nolineal.csv."""
    texto = Path(ruta_csv).read_text(encoding="utf-8", errors="replace")
    return extraer_resultados_nolineal_texto(texto)


# ---------------------------------------------------------------------------
# 3. Generacion de datos sinteticos realistas para modo --demo
# ---------------------------------------------------------------------------
def generar_csv_demo() -> Tuple[str, str, str]:
    """Genera tres CSV compatibles con Code_Aster v16.5 para modo --demo."""
    lin = calcular_analitico_lineal()
    pan = calcular_analitico_pandeo()

    # Pequeno factor de cortante Timoshenko (~1,011 en flecha lineal)
    f_tim = 1.0110
    dx_lin = lin["delta_0"] * f_tim
    m_base_lin = lin["m_base"] * 1.001
    m_nudo_lin = lin["m_nudo"] * 0.999
    sn_lin = P_SERV / A_PILAR
    smfz_lin = m_base_lin / WEL_PILAR

    csv_lin = "\n".join(
        [
            "#",
            "#--------------------------------------------------------------------------------",
            "##ASTER 16.05.00 DEMO LINEAL",
            "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,NOEUD,COOR_X,COOR_Y,COOR_Z,DX,DY,DRZ",
            "depl_nudos ,resu_lin,DEPL ,1,0.0,N25,{:.3f},{:.3f},0.0,{:.6E},{:.6E},{:.6E}".format(
                0.0, ALTURA_H, dx_lin, lin["dy_axial"], -lin["theta_0"]
            ),
            "depl_nudos ,resu_lin,DEPL ,1,0.0,N57,{:.3f},{:.3f},0.0,{:.6E},{:.6E},{:.6E}".format(
                LUZ_L, ALTURA_H, dx_lin * 0.9986, lin["dy_axial"], -lin["theta_0"]
            ),
            "depl_nudos ,resu_lin,DEPL ,1,0.0,N41,{:.3f},{:.3f},0.0,{:.6E},{:.6E},{:.6E}".format(
                0.5 * LUZ_L, ALTURA_H, dx_lin * 0.9993, lin["dy_axial"], 0.0
            ),
            "",
            "#",
            "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,NOEUD,COOR_X,COOR_Y,COOR_Z,DX,DY,DRZ",
            "reac_bases ,resu_lin,REAC_NODA,1,0.0,N1 ,0.0,0.0,0.0,{:.6E},{:.6E},{:.6E}".format(
                -0.5 * F_H_VIENTO, P_SERV, m_base_lin
            ),
            "reac_bases ,resu_lin,REAC_NODA,1,0.0,N81,{:.3f},0.0,0.0,{:.6E},{:.6E},{:.6E}".format(
                LUZ_L, -0.5 * F_H_VIENTO, P_SERV, m_base_lin
            ),
            "",
            "#",
            "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,NOEUD,COOR_X,COOR_Y,COOR_Z,N,VY,MFZ",
            "efge_bases ,resu_lin,EFGE_NOEU,1,0.0,N1 ,0.0,0.0,0.0,{:.6E},{:.6E},{:.6E}".format(
                -P_SERV, -0.5 * F_H_VIENTO, m_base_lin
            ),
            "efge_bases ,resu_lin,EFGE_NOEU,1,0.0,N81,{:.3f},0.0,0.0,{:.6E},{:.6E},{:.6E}".format(
                LUZ_L, -P_SERV, -0.5 * F_H_VIENTO, m_base_lin
            ),
            "",
            "#",
            "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,NOEUD,COOR_X,COOR_Y,COOR_Z,MFZ",
            "efge_nudos ,resu_lin,EFGE_NOEU,1,0.0,N25,0.0,{:.3f},0.0,{:.6E}".format(
                ALTURA_H, -m_nudo_lin
            ),
            "efge_nudos ,resu_lin,EFGE_NOEU,1,0.0,N57,{:.3f},{:.3f},0.0,{:.6E}".format(
                LUZ_L, ALTURA_H, -m_nudo_lin
            ),
            "",
            "#",
            "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,NOEUD,COOR_X,COOR_Y,COOR_Z,SN,SMFZ",
            "sipo_bases ,resu_lin,SIPO_NOEU,1,0.0,N1 ,0.0,0.0,0.0,{:.6E},{:.6E}".format(
                -sn_lin, smfz_lin
            ),
            "sipo_bases ,resu_lin,SIPO_NOEU,1,0.0,N81,{:.3f},0.0,0.0,{:.6E},{:.6E}".format(
                LUZ_L, -sn_lin, smfz_lin
            ),
        ]
    )

    # Pandeo: Code_Aster devuelve CHAR_CRIT negativo en compresion
    lam1 = -pan["p_cr1_tim"] / P_REF_PANDEO
    lam2 = -pan["p_cr2_tim"] / P_REF_PANDEO
    lam3 = -2893.55e3 / P_REF_PANDEO
    lam4 = -5406.67e3 / P_REF_PANDEO

    csv_pan = "\n".join(
        [
            "#",
            "##ASTER 16.05.00 DEMO PANDEO",
            "NUME_ORDRE,NUME_MODE,CHAR_CRIT",
            "1,1,{:.6E}".format(lam1),
            "2,2,{:.6E}".format(lam2),
            "3,3,{:.6E}".format(lam3),
            "4,4,{:.6E}".format(lam4),
            "",
            "#",
            "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,CHAR_CRIT,NOEUD,COOR_X,COOR_Y,COOR_Z,DX,DY,DRZ",
            "modos_nudos,mod_flamb,DEPL,1,{:.6E},N25,0.0,{:.3f},0.0,1.00000E+00,0.0,0.0".format(
                lam1, ALTURA_H
            ),
            "modos_nudos,mod_flamb,DEPL,1,{:.6E},N57,{:.3f},{:.3f},0.0,1.00000E+00,0.0,0.0".format(
                lam1, LUZ_L, ALTURA_H
            ),
            "modos_nudos,mod_flamb,DEPL,2,{:.6E},N25,0.0,{:.3f},0.0,0.00000E+00,0.0,1.0".format(
                lam2, ALTURA_H
            ),
            "modos_nudos,mod_flamb,DEPL,2,{:.6E},N57,{:.3f},{:.3f},0.0,0.00000E+00,0.0,-1.0".format(
                lam2, LUZ_L, ALTURA_H
            ),
        ]
    )

    # Curva no lineal P-Delta en los instantes canonicos
    instantes = [0.0, 0.05, 0.10] + [
        0.10 + 0.90 * k / 24.0 for k in range(1, 25)
    ]
    lineas_dx = [
        "#",
        "##ASTER 16.05.00 DEMO NOLINEAL",
        "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,NOEUD,COOR_X,COOR_Y,COOR_Z,DX,DY,DRZ",
    ]
    lineas_reac = [
        "",
        "#",
        "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,NOEUD,COOR_X,COOR_Y,COOR_Z,DX,DY,DRZ",
    ]
    lineas_sief = [
        "",
        "#",
        "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,NOEUD,COOR_X,COOR_Y,COOR_Z,N,VY,MFZ",
    ]

    for idx, t in enumerate(instantes):
        p_col, f_h, h_imp = instante_a_cargas(t)
        sol = solucion_segundo_orden(p_col, f_h + h_imp)
        # Ligero ajuste Timoshenko (~1,1%) respecto a EB
        dx_val = sol["delta_exact"] * f_tim
        m_val = sol["m_base"] * 1.005
        dy_val = -p_col * ALTURA_H / (E_ACERO * A_PILAR)
        lineas_dx.append(
            "nl_dx_nudo_izq,resu_nl,DEPL,{},{:.6E},N25,0.0,{:.3f},0.0,{:.6E},{:.6E},{:.6E}".format(
                idx, t, ALTURA_H, dx_val, dy_val, -sol["theta"]
            )
        )
        lineas_reac.append(
            "nl_reac_izq,resu_nl,REAC_NODA,{},{:.6E},N1,0.0,0.0,0.0,{:.6E},{:.6E},{:.6E}".format(
                idx, t, -0.5 * (f_h + h_imp), p_col, m_val
            )
        )
        lineas_sief.append(
            "nl_sief_base_izq,resu_nl,SIEF_NOEU,{},{:.6E},N1,0.0,0.0,0.0,{:.6E},{:.6E},{:.6E}".format(
                idx, t, -p_col, -0.5 * (f_h + h_imp), m_val
            )
        )

    csv_nl = "\n".join(lineas_dx + lineas_reac + lineas_sief)
    return csv_lin, csv_pan, csv_nl


# ---------------------------------------------------------------------------
# 4. Informe comparativo en consola
# ---------------------------------------------------------------------------
def _err_rel_pct(val_fem: float, val_ref: float) -> float:
    if abs(val_ref) <= 1.0e-12:
        return 0.0
    return 100.0 * (val_fem - val_ref) / val_ref


def construir_informe(
    res_lin: Optional[Dict[str, float]],
    res_pan: Optional[List[Dict[str, object]]],
    res_nl: Optional[List[Dict[str, float]]],
    es_demo: bool = False,
) -> str:
    """Construye el informe comparativo completo de las 4 etapas."""
    an_lin = calcular_analitico_lineal()
    an_pan = calcular_analitico_pandeo()
    sol_serv_nl = solucion_segundo_orden(
        P_SERV, F_H_VIENTO + 2.0 * PHI_0_EC3 * P_SERV
    )
    sol_max_nl = solucion_segundo_orden(
        P_MAX_NL, F_H_VIENTO + 2.0 * PHI_0_EC3 * P_MAX_NL
    )

    out = []  # type: List[str]
    enc = "=== PRACTICA 4: PORTICO METALICO ESBELTO (PANDEO Y P-DELTA) ==="
    if es_demo:
        enc += " [MODO DEMO]"
    out.append(enc)
    out.append(
        "Geometria: L = {:.1f} m, H = {:.1f} m | Acero S275 (E = {:.0f} GPa, fy = {:.0f} MPa)".format(
            LUZ_L, ALTURA_H, E_ACERO / 1.0e9, FY_ACERO / 1.0e6
        )
    )
    out.append(
        "Secciones: Pilares HEB 140 (Iz = {:.0f} cm4), Dintel IPE 240 (Iz = {:.0f} cm4) -> rho = {:.4f}".format(
            IZ_PILAR * 1.0e8, IZ_DINTEL * 1.0e8, an_lin["rho"]
        )
    )
    out.append(
        "Capacidad seccional pilar: N_pl = {:.1f} kN, M_el = {:.2f} kN*m".format(
            an_lin["n_pl"] / 1.0e3, an_lin["m_el"] / 1.0e3
        )
    )
    out.append("")

    # --- ETAPA 1 & 2: LINEAL ---
    out.append("--- ETAPAS 1-2: ANALISIS ESTATICO LINEAL (P_serv = 450 kN/pilar, F_H = 15 kN) ---")
    out.append(
        "  Analitico (EB): delta_0 = {:.2f} mm | M_base = {:.2f} kN*m | M_nudo = {:.2f} kN*m | sigma_max = {:.1f} MPa ({:.1f}% fy)".format(
            an_lin["delta_0"] * 1.0e3,
            an_lin["m_base"] / 1.0e3,
            an_lin["m_nudo"] / 1.0e3,
            an_lin["sigma_max"] / 1.0e6,
            100.0 * an_lin["ratio_plast"],
        )
    )
    if res_lin:
        dx_f = res_lin["dx_nudo_izq"]
        mb_f = res_lin["m_base_izq"]
        mn_f = res_lin.get("m_nudo_izq", 0.0)
        sig_f = res_lin["sigma_max_base_izq"]
        out.append(
            "  Code_Aster 1D : delta_0 = {:.2f} mm ({:+.2f}%) | M_base = {:.2f} kN*m ({:+.2f}%) | M_nudo = {:.2f} kN*m | sigma_max = {:.1f} MPa ({:.1f}% fy)".format(
                dx_f * 1.0e3,
                _err_rel_pct(dx_f, an_lin["delta_0"]),
                mb_f / 1.0e3,
                _err_rel_pct(mb_f, an_lin["m_base"]),
                mn_f / 1.0e3,
                sig_f / 1.0e6,
                100.0 * sig_f / FY_ACERO,
            )
        )
        out.append(
            "  Diagnostico lineal: aparente seguridad (sigma_max < fy), pero ignora esbeltez y efecto P-Delta."
        )
    out.append("")

    # --- ETAPA 3: PANDEO LINEAL ---
    out.append("--- ETAPA 3: PANDEO LINEAL (MODE_FLAMB, P_ref = 100 kN/pilar) ---")
    out.append(
        "  Modo 1 analitico (traslacional): mu_1 = {:.5f}, beta = L_k/H = {:.4f}, L_k = {:.3f} m".format(
            an_pan["mu_1"], an_pan["beta_1"], an_pan["lk_1"]
        )
    )
    out.append(
        "    P_cr1 (EB) = {:.2f} kN | P_cr1 (Timoshenko-Engesser) = {:.2f} kN | lambda_bar = {:.3f} | alpha_cr(450 kN) = {:.2f} << 10".format(
            an_pan["p_cr1_eb"] / 1.0e3,
            an_pan["p_cr1_tim"] / 1.0e3,
            an_pan["lambda_bar"],
            an_pan["alpha_cr_serv"],
        )
    )
    out.append(
        "  Modo 2 analitico (intraslacional): mu_2 = {:.5f}, beta_2 = {:.4f} | P_cr2 (EB) = {:.2f} kN | P_cr2 (Tim) = {:.2f} kN".format(
            an_pan["mu_2"],
            an_pan["beta_2"],
            an_pan["p_cr2_eb"] / 1.0e3,
            an_pan["p_cr2_tim"] / 1.0e3,
        )
    )
    if res_pan:
        out.append("  Modos extraidos de Code_Aster:")
        for idx, modo in enumerate(res_pan, start=1):
            p_cr_i = float(modo["p_cr"])  # type: ignore[arg-type]
            fc_i = float(modo["factor_crit"])  # type: ignore[arg-type]
            tipo = str(modo["tipo"])
            extra = ""
            if idx == 1:
                extra = " | err vs Tim: {:+.2f}%".format(
                    _err_rel_pct(p_cr_i, an_pan["p_cr1_tim"])
                )
            elif idx == 2:
                extra = " | err vs Tim: {:+.2f}%".format(
                    _err_rel_pct(p_cr_i, an_pan["p_cr2_tim"])
                )
            out.append(
                "    Modo {}: |CHAR_CRIT| = {:.4f} -> P_cr = {:8.2f} kN/pilar  [{}]{}".format(
                    idx, fc_i, p_cr_i / 1.0e3, tipo, extra
                )
            )
    out.append("")

    # --- ETAPA 4: NO LINEAL P-DELTA + IMPERFECCION EC3 ---
    out.append(
        "--- ETAPA 4: NO LINEALIDAD GEOMETRICA P-DELTA + IMPERFECCION EC3 (e_0 = H/300 = 20 mm) ---"
    )
    out.append(
        "  Analitico 2.o orden (P = 450 kN): delta = {:.2f} mm (k_amp = {:.2f}x) | M_base = {:.2f} kN*m | sigma_max = {:.1f} MPa ({:.2f} fy)".format(
            sol_serv_nl["delta_exact"] * 1.0e3,
            sol_serv_nl["delta_exact"] / an_lin["delta_0"],
            sol_serv_nl["m_base"] / 1.0e3,
            sol_serv_nl["sigma_max"] / 1.0e6,
            sol_serv_nl["sigma_max"] / FY_ACERO,
        )
    )
    out.append(
        "  Analitico 2.o orden (P = 600 kN): delta = {:.2f} mm (k_amp = {:.2f}x) | M_base = {:.2f} kN*m | sigma_max = {:.1f} MPa ({:.2f} fy)".format(
            sol_max_nl["delta_exact"] * 1.0e3,
            sol_max_nl["delta_exact"] / an_lin["delta_0"],
            sol_max_nl["m_base"] / 1.0e3,
            sol_max_nl["sigma_max"] / 1.0e6,
            sol_max_nl["sigma_max"] / FY_ACERO,
        )
    )
    if res_nl:
        # Buscar punto base de viento (t = 0,10), servicio (t = 0,775) y maximo (t = 1,00)
        p_cr_ref = (
            float(res_pan[0]["p_cr"]) if res_pan else an_pan["p_cr1_tim"]  # type: ignore[arg-type]
        )
        reg_viento = min(res_nl, key=lambda r: abs(r["inst"] - T_FIN_VIENTO))
        delta_0_nl = reg_viento.get("dx_nudo_izq", an_lin["delta_0"])

        out.append("")
        out.append(
            "  INST   | P [kN] | P/P_cr | DX_FEM [mm] | DX_an [mm] | Amp_FEM | 1/(1-P/Pcr) | M_base [kNm] | sigma_max [MPa]"
        )
        out.append(
            "  -------+--------+--------+-------------+------------+---------+-------------+--------------+----------------"
        )
        instantes_muestra = (0.10, 0.325, 0.550, T_SERV_NL, 0.925, 1.000)
        for t_obj in instantes_muestra:
            reg = min(res_nl, key=lambda r: abs(r["inst"] - t_obj))
            if abs(reg["inst"] - t_obj) > 0.03:
                continue
            p_k = reg["p_pilar"]
            sol_an = solucion_segundo_orden(p_k, reg["f_h_eq"])
            dx_fem = reg.get("dx_nudo_izq", 0.0)
            amp_fem = dx_fem / delta_0_nl if abs(delta_0_nl) > 1.0e-12 else 1.0
            amp_ec3 = (
                (reg["f_h_eq"] / F_H_VIENTO) / (1.0 - p_k / p_cr_ref)
                if p_k < p_cr_ref
                else float("inf")
            )
            out.append(
                "  {:6.3f} | {:6.1f} | {:6.3f} | {:11.2f} | {:10.2f} | {:6.2f}x | {:10.2f}x | {:12.2f} | {:14.1f}".format(
                    reg["inst"],
                    p_k / 1.0e3,
                    p_k / p_cr_ref,
                    dx_fem * 1.0e3,
                    sol_an["delta_exact"] * 1.0e3,
                    amp_fem,
                    amp_ec3,
                    reg["m_base_izq"] / 1.0e3,
                    reg["sigma_max_base_izq"] / 1.0e6,
                )
            )

        reg_serv = min(res_nl, key=lambda r: abs(r["inst"] - T_SERV_NL))
        if abs(reg_serv["inst"] - T_SERV_NL) < 0.01:
            out.append("")
            out.append(
                "  Conclusion critica en servicio (P = 450 kN): el calculo lineal daba sigma = {:.1f} MPa < 275 MPa,".format(
                    (res_lin["sigma_max_base_izq"] if res_lin else an_lin["sigma_max"])
                    / 1.0e6
                )
            )
            out.append(
                "  mientras el calculo P-Delta + EC3 dispara la flecha a {:.1f} mm ({:.2f}x) y la tension a {:.1f} MPa ({:.2f} fy)!".format(
                    reg_serv["dx_nudo_izq"] * 1.0e3,
                    reg_serv["dx_nudo_izq"] / delta_0_nl,
                    reg_serv["sigma_max_base_izq"] / 1.0e6,
                    reg_serv["sigma_max_base_izq"] / FY_ACERO,
                )
            )

    return "\n".join(out)


def _construir_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Postprocesador analitico y de resultados Code_Aster para la "
            "Practica 4 (portico metalico esbelto: lineal, pandeo y P-Delta)."
        )
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        help="ejecuta una demostracion completa con tablas sinteticas estilo Code_Aster",
    )
    parser.add_argument(
        "--dir",
        type=str,
        default=None,
        help="carpeta con resultados_portico_{lineal,pandeo,nolineal}.csv",
    )
    parser.add_argument("--lineal", type=str, default=None, help="CSV de la Etapa 2")
    parser.add_argument("--pandeo", type=str, default=None, help="CSV de la Etapa 3")
    parser.add_argument("--nolineal", type=str, default=None, help="CSV de la Etapa 4")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _construir_parser().parse_args(argv)

    if args.demo:
        txt_lin, txt_pan, txt_nl = generar_csv_demo()
        res_lin = extraer_resultados_lineal_texto(txt_lin)
        res_pan = extraer_resultados_pandeo_texto(txt_pan)
        res_nl = extraer_resultados_nolineal_texto(txt_nl)
        print(construir_informe(res_lin, res_pan, res_nl, es_demo=True))
        return 0

    ruta_lin = Path(args.lineal) if args.lineal else None
    ruta_pan = Path(args.pandeo) if args.pandeo else None
    ruta_nl = Path(args.nolineal) if args.nolineal else None

    if args.dir:
        carpeta = Path(args.dir)
        if ruta_lin is None and (carpeta / "resultados_portico_lineal.csv").exists():
            ruta_lin = carpeta / "resultados_portico_lineal.csv"
        if ruta_pan is None and (carpeta / "resultados_portico_pandeo.csv").exists():
            ruta_pan = carpeta / "resultados_portico_pandeo.csv"
        if ruta_nl is None and (carpeta / "resultados_portico_nolineal.csv").exists():
            ruta_nl = carpeta / "resultados_portico_nolineal.csv"

    res_lin = extraer_resultados_lineal(ruta_lin) if ruta_lin else None
    res_pan = extraer_resultados_pandeo(ruta_pan) if ruta_pan else None
    res_nl = extraer_resultados_nolineal(ruta_nl) if ruta_nl else None

    print(construir_informe(res_lin, res_pan, res_nl, es_demo=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
