#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Postproceso y contraste analítico ("número gordo") de la Práctica 8.

Presa de gravedad de hormigón sobre cimiento rocoso (subpresión, tracciones
en el pie de aguas arriba y contacto unilateral con fricción).

Dependencias: únicamente biblioteca estándar de Python 3 (sin numpy/pandas).

Modos de uso:
- Modo demostración (sin CSV reales de Code_Aster):
  ``python3 postproceso_p08.py --demo``
- Lectura de resultados reales exportados por Code_Aster v16.5:
  ``python3 postproceso_p08.py --resultados-dir ./resultados_reales``
"""

import argparse
import csv
import io
import math
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Parámetros físicos y geométricos canónicos (SI)
# ---------------------------------------------------------------------------
H_DAM = 40.0            # altura de la presa [m]
B_CREST = 4.0           # ancho de coronación [m]
B_BASE = 28.0           # ancho de base [m]
H_WATER = 39.0          # cota de lámina de agua [m]

E_CONCRETE = 25.0e9     # módulo de Young del hormigón [Pa]
NU_CONCRETE = 0.20      # coeficiente de Poisson del hormigón
RHO_CONCRETE = 2400.0   # densidad del hormigón [kg/m3]

E_ROCK = 10.0e9         # módulo de Young del macizo rocoso [Pa]
NU_ROCK = 0.25          # coeficiente de Poisson de la roca
RHO_ROCK = 2600.0       # densidad de la roca [kg/m3]

RHO_WATER = 1000.0      # densidad del agua [kg/m3]
G_ACCEL = 9.81          # aceleración de la gravedad [m/s2]

MU_CARACT = 0.95        # fricción característica hormigón-roca rugosa
MU_DISENO = 0.75        # fricción minorada de diseño


# ---------------------------------------------------------------------------
# 1. Cálculo analítico exacto ("número gordo")
# ---------------------------------------------------------------------------
def subpresion_triangular(x, h_water=H_WATER, b_base=B_BASE):
    # type: (float, float, float) -> float
    """Presión intersticial triangular plena u(x) = gamma_w * H_w * (1 - x/B) [Pa]."""
    u0 = RHO_WATER * G_ACCEL * h_water
    frac = max(0.0, min(1.0, 1.0 - x / b_base))
    return u0 * frac


def _evaluar_escenario_navier(
    nombre,
    peso_w,
    x_w,
    empuje_fw,
    y_w,
    subp_u,
    x_u,
    b_base=B_BASE,
    mu_caract=MU_CARACT,
    mu_diseno=MU_DISENO,
):
    # type: (str, float, float, float, float, float, float, float, float, float) -> Dict[str, float]
    """Evalúa equilibrio global, ley del trapecio de Navier y factores de seguridad.

    Convención de signos de mecánica de medios continuos (idéntica a Code_Aster):
    compresión negativa (< 0), tracción positiva (> 0).
    """
    n_eff = peso_w - subp_u
    # Momento respecto al punto medio de la base x = B/2 (positivo = vuelco hacia +X)
    m_centro = (
        -peso_w * (0.5 * b_base - x_w)
        + empuje_fw * y_w
        + subp_u * (0.5 * b_base - x_u)
    )
    excentricidad = m_centro / n_eff
    tercio_central = b_base / 6.0

    sig_pie_aa = -n_eff / b_base + 6.0 * m_centro / (b_base * b_base)
    sig_pie_ab = -n_eff / b_base - 6.0 * m_centro / (b_base * b_base)

    # Longitud agrietada rígida sin tracción (con subpresión fija del escenario)
    d_desde_pie_ab = 0.5 * b_base - excentricidad
    if excentricidad > tercio_central and d_desde_pie_ab > 0.0:
        b_comprimida = 3.0 * d_desde_pie_ab
        l_grieta = max(0.0, b_base - b_comprimida)
        sig_pie_ab_agrietada = -2.0 * n_eff / b_comprimida
    else:
        b_comprimida = b_base
        l_grieta = 0.0
        sig_pie_ab_agrietada = sig_pie_ab

    # Seguridad frente a vuelco respecto al pie de aguas abajo (x = B)
    m_estab = peso_w * (b_base - x_w)
    m_vuelco = empuje_fw * y_w + subp_u * (b_base - x_u)
    fs_vuelco = m_estab / m_vuelco

    # Seguridad frente a deslizamiento puro por fricción
    fs_desl_caract = mu_caract * n_eff / empuje_fw
    fs_desl_diseno = mu_diseno * n_eff / empuje_fw

    return {
        "U_N_m": subp_u,
        "x_U_m": x_u,
        "N_eff_N_m": n_eff,
        "M_centro_Nm_m": m_centro,
        "excentricidad_m": excentricidad,
        "limite_tercio_m": tercio_central,
        "en_tercio_central": 1.0 if abs(excentricidad) <= tercio_central else 0.0,
        "sigma_pie_aa_Pa": sig_pie_aa,
        "sigma_pie_ab_Pa": sig_pie_ab,
        "l_grieta_m": l_grieta,
        "b_comprimida_m": b_comprimida,
        "sigma_pie_ab_agrietada_Pa": sig_pie_ab_agrietada,
        "FS_vuelco": fs_vuelco,
        "FS_desl_caract": fs_desl_caract,
        "FS_desl_diseno": fs_desl_diseno,
    }


def calcular_numero_gordo(
    h_dam=H_DAM,
    b_crest=B_CREST,
    b_base=B_BASE,
    h_water=H_WATER,
    rho_c=RHO_CONCRETE,
    rho_w=RHO_WATER,
    g=G_ACCEL,
    mu_caract=MU_CARACT,
    mu_diseno=MU_DISENO,
):
    # type: (float, float, float, float, float, float, float, float, float) -> Dict[str, object]
    """Calcula todas las magnitudes analíticas de referencia de la Práctica 8."""
    gamma_c = rho_c * g
    gamma_w = rho_w * g

    a_rect = b_crest * h_dam
    x_rect = 0.5 * b_crest
    a_tri = 0.5 * (b_base - b_crest) * h_dam
    x_tri = b_crest + (b_base - b_crest) / 3.0
    area = a_rect + a_tri
    x_w = (a_rect * x_rect + a_tri * x_tri) / area
    peso_w = gamma_c * area

    empuje_fw = 0.5 * gamma_w * h_water * h_water
    y_w = h_water / 3.0
    u_0 = gamma_w * h_water

    # Escenario A: sin subpresión (U = 0)
    esc_sin = _evaluar_escenario_navier(
        "sin_subpresion", peso_w, x_w, empuje_fw, y_w, 0.0, 0.0,
        b_base=b_base, mu_caract=mu_caract, mu_diseno=mu_diseno,
    )

    # Escenario B: galería de drenaje en x_d = B/3 con carga residual u_d = u_0/3
    x_d = b_base / 3.0
    u_d = u_0 / 3.0
    u1_rect = u_d * x_d
    x1_rect = 0.5 * x_d
    u1_tri = 0.5 * (u_0 - u_d) * x_d
    x1_tri = x_d / 3.0
    u2_tri = 0.5 * u_d * (b_base - x_d)
    x2_tri = x_d + (b_base - x_d) / 3.0
    u_dren = u1_rect + u1_tri + u2_tri
    x_u_dren = (u1_rect * x1_rect + u1_tri * x1_tri + u2_tri * x2_tri) / u_dren
    esc_dren = _evaluar_escenario_navier(
        "drenada_tercio", peso_w, x_w, empuje_fw, y_w, u_dren, x_u_dren,
        b_base=b_base, mu_caract=mu_caract, mu_diseno=mu_diseno,
    )

    # Escenario C: subpresión triangular plena (drenes obstruidos)
    u_plena = 0.5 * u_0 * b_base
    x_u_plena = b_base / 3.0
    esc_plena = _evaluar_escenario_navier(
        "subpresion_plena", peso_w, x_w, empuje_fw, y_w, u_plena, x_u_plena,
        b_base=b_base, mu_caract=mu_caract, mu_diseno=mu_diseno,
    )

    # Comprobación iterativa USBR / Instrucción de Presas: presión plena u_0
    # penetrando a lo largo de la grieta abierta [0, L_c] y lineal hasta 0 en B.
    l_c = 0.0
    u_usbr = u_plena
    x_u_usbr = x_u_plena
    n_usbr = peso_w - u_usbr
    for _ in range(100):
        u_crack = u_0 * l_c
        x_crack = 0.5 * l_c
        u_rem = 0.5 * u_0 * (b_base - l_c)
        x_rem = l_c + (b_base - l_c) / 3.0
        u_usbr = u_crack + u_rem
        x_u_usbr = (u_crack * x_crack + u_rem * x_rem) / u_usbr
        n_usbr = peso_w - u_usbr
        m_pie_ab = peso_w * (b_base - x_w) - empuje_fw * y_w - u_usbr * (b_base - x_u_usbr)
        d_pie_ab = m_pie_ab / n_usbr
        l_c_nueva = max(0.0, b_base - 3.0 * d_pie_ab)
        if abs(l_c_nueva - l_c) < 1.0e-7:
            l_c = l_c_nueva
            break
        l_c = l_c_nueva

    b_eff_usbr = b_base - l_c
    sig_pie_ab_usbr = -2.0 * n_usbr / b_eff_usbr

    return {
        "geometria": {
            "H_d_m": h_dam,
            "b_c_m": b_crest,
            "B_m": b_base,
            "H_w_m": h_water,
            "talud_ab": (b_base - b_crest) / h_dam,
            "area_m2": area,
            "x_W_m": x_w,
        },
        "acciones": {
            "gamma_c_N_m3": gamma_c,
            "gamma_w_N_m3": gamma_w,
            "W_N_m": peso_w,
            "F_w_N_m": empuje_fw,
            "y_w_m": y_w,
            "u0_Pa": u_0,
        },
        "escenarios": {
            "sin_subpresion": esc_sin,
            "drenada_tercio": esc_dren,
            "subpresion_plena": esc_plena,
        },
        "grieta_usbr": {
            "L_grieta_m": l_c,
            "B_comprimida_m": b_eff_usbr,
            "U_N_m": u_usbr,
            "N_eff_N_m": n_usbr,
            "sigma_pie_ab_Pa": sig_pie_ab_usbr,
            "FS_desl_caract": mu_caract * n_usbr / empuje_fw,
            "FS_desl_diseno": mu_diseno * n_usbr / empuje_fw,
        },
    }


# ---------------------------------------------------------------------------
# 2. Lectura tolerante de CSV generados por IMPR_TABLE de Code_Aster v16.5
# ---------------------------------------------------------------------------
def _intentar_float(texto):
    # type: (str) -> Optional[float]
    limpio = texto.strip()
    if not limpio:
        return None
    try:
        return float(limpio)
    except ValueError:
        return None


def leer_tablas_code_aster(ruta_o_texto, es_texto=False):
    # type: (object, bool) -> List[List[Dict[str, str]]]
    """Lee un fichero CSV de IMPR_TABLE (FORMAT='TABLEAU', SEPARATEUR=',').

    Tolera líneas de comentario ``#``, líneas en blanco, espacios alrededor de
    las comas y múltiples tablas apiladas en un mismo fichero (cada una con su
    propia fila de cabecera). Devuelve una lista de tablas; cada tabla es una
    lista de diccionarios ``{columna: valor_sin_espacios}``.
    """
    if es_texto:
        lineas = str(ruta_o_texto).splitlines()
    else:
        ruta = Path(str(ruta_o_texto))
        lineas = ruta.read_text(encoding="utf-8", errors="replace").splitlines()

    bloques = []  # type: List[List[str]]
    bloque_actual = []  # type: List[str]
    for linea in lineas:
        limpia = linea.strip()
        if not limpia or limpia.startswith("#"):
            if bloque_actual:
                bloques.append(bloque_actual)
                bloque_actual = []
            continue
        bloque_actual.append(limpia)
    if bloque_actual:
        bloques.append(bloque_actual)

    tablas = []  # type: List[List[Dict[str, str]]]
    for bloque in bloques:
        lector = csv.reader(io.StringIO("\n".join(bloque)))
        filas_crudas = [[celda.strip() for celda in fila] for fila in lector if fila]
        if len(filas_crudas) < 2:
            continue
        cabecera = filas_crudas[0]
        registros = []  # type: List[Dict[str, str]]
        for fila in filas_crudas[1:]:
            if len(fila) < len(cabecera):
                continue
            registros.append({cabecera[i]: fila[i] for i in range(len(cabecera))})
        if registros:
            tablas.append(registros)
    return tablas


def extraer_extremos_y_coronacion(tablas):
    # type: (Sequence[Sequence[Dict[str, str]]]) -> Dict[str, object]
    """Extrae extremos (EXTREMA) e historia de coronación (EXTRACTION) de UNITE=26."""
    extremos = {}  # type: Dict[str, Dict[str, float]]
    historia_coronacion = []  # type: List[Dict[str, float]]

    for tabla in tablas:
        if not tabla:
            continue
        claves = set(tabla[0].keys())
        if "EXTREMA" in claves and "VALE" in claves:
            for fila in tabla:
                intitule = fila.get("INTITULE", "").strip()
                tipo = fila.get("EXTREMA", "").strip()
                val = _intentar_float(fila.get("VALE", ""))
                if intitule and tipo in ("MAX", "MIN", "MAXI_ABS", "MINI_ABS") and val is not None:
                    extremos.setdefault(intitule, {})[tipo] = val
        elif "DX" in claves and "DY" in claves:
            for fila in tabla:
                inst = _intentar_float(fila.get("INST", "0.0"))
                dx = _intentar_float(fila.get("DX", ""))
                dy = _intentar_float(fila.get("DY", ""))
                if dx is not None and dy is not None:
                    historia_coronacion.append({
                        "INST": 0.0 if inst is None else inst,
                        "DX": dx,
                        "DY": dy,
                    })

    historia_coronacion.sort(key=lambda r: r["INST"])
    return {
        "extremos": extremos,
        "coronacion": historia_coronacion,
    }


def _integrar_trapecios(xs, ys):
    # type: (Sequence[float], Sequence[float]) -> float
    total = 0.0
    for i in range(len(xs) - 1):
        total += 0.5 * (ys[i] + ys[i + 1]) * (xs[i + 1] - xs[i])
    return total


def analizar_perfil_base(tablas):
    # type: (Sequence[Sequence[Dict[str, str]]]) -> Dict[str, object]
    """Analiza un perfil MACR_LIGN_COUPE en y = 0.20 m (UNITE=27)."""
    puntos = []  # type: List[Dict[str, float]]
    for tabla in tablas:
        if not tabla:
            continue
        claves = set(tabla[0].keys())
        if "COOR_X" in claves and "SIYY" in claves:
            for fila in tabla:
                x = _intentar_float(fila.get("COOR_X", ""))
                siyy = _intentar_float(fila.get("SIYY", ""))
                sixy = _intentar_float(fila.get("SIXY", "0.0"))
                sixx = _intentar_float(fila.get("SIXX", "0.0"))
                if x is not None and siyy is not None:
                    u_x = subpresion_triangular(x)
                    puntos.append({
                        "x": x,
                        "SIXX": 0.0 if sixx is None else sixx,
                        "SIYY": siyy,
                        "SIXY": 0.0 if sixy is None else sixy,
                        "u_tri": u_x,
                        "SIYY_eff": siyy + u_x,
                    })
    if not puntos:
        raise ValueError("No se encontraron filas válidas con COOR_X y SIYY en el perfil.")

    puntos.sort(key=lambda p: p["x"])
    xs = [p["x"] for p in puntos]
    neg_siyy = [-p["SIYY"] for p in puntos]
    sixys = [p["SIXY"] for p in puntos]
    neg_eff = [-p["SIYY_eff"] for p in puntos]

    n_total_int = _integrar_trapecios(xs, neg_siyy)
    v_cortante_int = _integrar_trapecios(xs, sixys)
    n_eff_int = _integrar_trapecios(xs, neg_eff)

    # Fracción de la base donde sigma'_yy = SIYY + u(x) > 0 (tracción efectiva)
    l_traccion_eff = 0.0
    for i in range(len(puntos) - 1):
        s1 = puntos[i]["SIYY_eff"]
        s2 = puntos[i + 1]["SIYY_eff"]
        dx = puntos[i + 1]["x"] - puntos[i]["x"]
        if s1 > 0.0 and s2 > 0.0:
            l_traccion_eff += dx
        elif s1 > 0.0 and s2 <= 0.0 and (s1 - s2) > 0.0:
            l_traccion_eff += dx * (s1 / (s1 - s2))
        elif s1 <= 0.0 and s2 > 0.0 and (s2 - s1) > 0.0:
            l_traccion_eff += dx * (s2 / (s2 - s1))

    return {
        "n_puntos": len(puntos),
        "x_min_m": xs[0],
        "x_max_m": xs[-1],
        "SIYY_pie_aa_Pa": puntos[0]["SIYY"],
        "SIYY_pie_ab_Pa": puntos[-1]["SIYY"],
        "SIYY_eff_pie_aa_Pa": puntos[0]["SIYY_eff"],
        "SIYY_eff_pie_ab_Pa": puntos[-1]["SIYY_eff"],
        "SIYY_max_Pa": max(p["SIYY"] for p in puntos),
        "SIYY_min_Pa": min(p["SIYY"] for p in puntos),
        "N_total_integrada_N_m": n_total_int,
        "V_cortante_integrado_N_m": v_cortante_int,
        "N_eff_integrada_N_m": n_eff_int,
        "L_traccion_efectiva_m": l_traccion_eff,
        "puntos": puntos,
    }


def analizar_contacto_base(tablas, tol_apertura=1.0e-7, tol_presion=1.0e2):
    # type: (Sequence[Sequence[Dict[str, str]]], float, float) -> Dict[str, object]
    """Analiza la tabla de junta esclava UNITE=28 (LAGS_C, DX, DY, CONT, JEU)."""
    por_nodo = {}  # type: Dict[str, Dict[str, float]]
    por_x_clave = {}  # type: Dict[int, Dict[str, float]]

    def _clave_x(x_val):
        # type: (float) -> int
        return int(round(x_val * 1.0e4))

    for tabla in tablas:
        if not tabla:
            continue
        claves = set(tabla[0].keys())
        if "LAGS_C" in claves:
            for fila in tabla:
                x = _intentar_float(fila.get("COOR_X", ""))
                lags_c = _intentar_float(fila.get("LAGS_C", ""))
                dx = _intentar_float(fila.get("DX", "0.0"))
                dy = _intentar_float(fila.get("DY", "0.0"))
                if x is None or lags_c is None:
                    continue
                nodo = fila.get("NOEUD", "").strip()
                registro = {
                    "x": x,
                    "DX": 0.0 if dx is None else dx,
                    "DY": 0.0 if dy is None else dy,
                    "LAGS_C": lags_c,
                }
                if nodo:
                    por_nodo[nodo] = registro
                por_x_clave[_clave_x(x)] = registro
        elif "CONT" in claves and "JEU" in claves:
            for fila in tabla:
                x = _intentar_float(fila.get("COOR_X", ""))
                cont = _intentar_float(fila.get("CONT", ""))
                jeu = _intentar_float(fila.get("JEU", ""))
                if x is None or cont is None or jeu is None:
                    continue
                nodo = fila.get("NOEUD", "").strip()
                destino = por_nodo.get(nodo) if nodo else None
                if destino is None:
                    destino = por_x_clave.get(_clave_x(x))
                if destino is None:
                    destino = {"x": x, "DX": 0.0, "DY": 0.0, "LAGS_C": 0.0}
                    por_x_clave[_clave_x(x)] = destino
                destino["CONT"] = cont
                destino["JEU"] = jeu

    nodos = sorted(por_x_clave.values(), key=lambda r: r["x"])
    if len(nodos) < 2:
        raise ValueError("Tabla de contacto insuficiente (menos de 2 nodos en base_presa).")

    xs = [n["x"] for n in nodos]
    neg_lags = [-n["LAGS_C"] for n in nodos]
    n_eff_contacto = _integrar_trapecios(xs, neg_lags)

    # Detección de zona abierta (grieta en el pie de aguas arriba):
    # un nodo está abierto si CONT == 0 (cuando está disponible) o si
    # JEU > tol_apertura o |LAGS_C| < tol_presion.
    abiertos = []  # type: List[bool]
    n_adheridos = 0
    n_deslizantes = 0
    for n in nodos:
        if "CONT" in n:
            esta_abierto = n["CONT"] < 0.5
            if not esta_abierto:
                if n["CONT"] < 1.5:
                    n_adheridos += 1
                else:
                    n_deslizantes += 1
        else:
            esta_abierto = (n.get("JEU", 0.0) > tol_apertura) or (abs(n["LAGS_C"]) < tol_presion)
        abiertos.append(esta_abierto)

    # Longitud de grieta continua desde el pie de aguas arriba (x = 0):
    # punto medio entre el último nodo abierto y el primer nodo cerrado.
    l_grieta = 0.0
    if abiertos[0]:
        ultimo_abierto = 0
        for idx, ab in enumerate(abiertos):
            if ab:
                ultimo_abierto = idx
            else:
                break
        if ultimo_abierto + 1 < len(nodos):
            l_grieta = 0.5 * (xs[ultimo_abierto] + xs[ultimo_abierto + 1]) - xs[0]
        else:
            l_grieta = xs[-1] - xs[0]

    max_jeu = max(n.get("JEU", 0.0) for n in nodos)
    min_lags_c = min(n["LAGS_C"] for n in nodos)
    max_lags_c = max(n["LAGS_C"] for n in nodos)

    return {
        "n_nodos": len(nodos),
        "n_abiertos": sum(1 for a in abiertos if a),
        "n_adheridos": n_adheridos,
        "n_deslizantes": n_deslizantes,
        "L_grieta_contacto_m": l_grieta,
        "B_comprimida_contacto_m": (xs[-1] - xs[0]) - l_grieta,
        "max_apertura_JEU_m": max_jeu,
        "LAGS_C_min_Pa": min_lags_c,
        "LAGS_C_max_Pa": max_lags_c,
        "N_eff_contacto_N_m": n_eff_contacto,
        "nodos": nodos,
    }


# ---------------------------------------------------------------------------
# 3. Generador sintético coherente para --demo
# ---------------------------------------------------------------------------
def generar_resultados_demo():
    # type: () -> Dict[str, object]
    """Genera resultados sintéticos físicamente coherentes para modo --demo."""
    ref = calcular_numero_gordo()
    esc_sin = ref["escenarios"]["sin_subpresion"]
    esc_plena = ref["escenarios"]["subpresion_plena"]
    fw = ref["acciones"]["F_w_N_m"]

    # Perfil sintético Etapa 1 (base rígida: coincide de cerca con Navier sin subpresión)
    n_pts = 57
    dx_cut = 27.85 / (n_pts - 1)
    s0_sin = esc_sin["sigma_pie_aa_Pa"]
    sB_sin = esc_sin["sigma_pie_ab_Pa"]

    tabla_p1 = []
    tabla_p2 = []
    tabla_p3 = []
    for i in range(n_pts):
        x = i * dx_cut
        xi = x / B_BASE
        siyy_nav = s0_sin + (sB_sin - s0_sin) * xi
        # Cortante parabólico con integral igual a F_w
        sixy = (6.0 * fw / B_BASE) * xi * (1.0 - xi)
        tabla_p1.append({
            "COOR_X": "{:.6f}".format(x),
            "COOR_Y": "0.200000",
            "SIXX": "{:.3f}".format(-subpresion_triangular(x) * (1.0 - xi)),
            "SIYY": "{:.3f}".format(siyy_nav),
            "SIXY": "{:.3f}".format(sixy),
        })
        # Etapa 2 (cimiento deformable E_r = 10 GPa): concentración en extremos
        conc = 1.0 + 0.18 * math.exp(-xi / 0.08) + 0.28 * math.exp(-(1.0 - xi) / 0.08)
        siyy_cim = siyy_nav * conc + 115.0e3 * math.exp(-xi / 0.09)
        tabla_p2.append({
            "COOR_X": "{:.6f}".format(x),
            "COOR_Y": "0.200000",
            "SIXX": "{:.3f}".format(-subpresion_triangular(x) * (1.0 - xi)),
            "SIYY": "{:.3f}".format(siyy_cim),
            "SIXY": "{:.3f}".format(sixy),
        })
        # Etapa 3 (contacto unilateral): zona abierta en [0, L_c] con total = -u(x)
        l_c_demo = 3.25
        if x < l_c_demo:
            siyy_c3 = -subpresion_triangular(x)
        else:
            b_comp = B_BASE - l_c_demo
            xi_c = (x - l_c_demo) / b_comp
            lags_demo = (-2.0 * esc_plena["N_eff_N_m"] / b_comp) * xi_c
            siyy_c3 = lags_demo - subpresion_triangular(x)
        tabla_p3.append({
            "COOR_X": "{:.6f}".format(x),
            "COOR_Y": "0.200000",
            "SIXX": "{:.3f}".format(-subpresion_triangular(x) * (1.0 - xi)),
            "SIYY": "{:.3f}".format(siyy_c3),
            "SIXY": "{:.3f}".format(sixy),
        })

    # Tabla de contacto sintética UNITE=28 (57 nodos en [0, 28] m)
    l_c_demo = 3.25
    b_comp = B_BASE - l_c_demo
    tabla_c_depl = []
    tabla_c_stat = []
    for i in range(57):
        x = i * (B_BASE / 56.0)
        nodo = "N{}".format(i + 1)
        if x < l_c_demo:
            lags = 0.0
            cont = 0.0
            jeu = 0.00042 * ((l_c_demo - x) / l_c_demo) ** 1.4
        else:
            xi_c = (x - l_c_demo) / b_comp
            lags = (-2.0 * esc_plena["N_eff_N_m"] / b_comp) * xi_c
            cont = 1.0 if xi_c > 0.15 else 2.0
            jeu = 0.0
        tabla_c_depl.append({
            "NOEUD": nodo,
            "COOR_X": "{:.6f}".format(x),
            "DX": "{:.6e}".format(0.0021),
            "DY": "{:.6e}".format(jeu - 0.0012 * (x / B_BASE)),
            "LAGS_C": "{:.3f}".format(lags),
        })
        tabla_c_stat.append({
            "NOEUD": nodo,
            "COOR_X": "{:.6f}".format(x),
            "CONT": "{:.1f}".format(cont),
            "JEU": "{:.6e}".format(jeu),
        })

    return {
        "etapa1_res": {
            "extremos": {"siyy_presa": {"MAX": 1.2e4, "MIN": -8.20e5}},
            "coronacion": [{"INST": 0.0, "DX": 0.0046, "DY": -0.0008}],
        },
        "etapa1_perfil": analizar_perfil_base([tabla_p1]),
        "etapa2_res": {
            "extremos": {"siyy_presa": {"MAX": 1.85e5, "MIN": -1.08e6}},
            "coronacion": [{"INST": 0.0, "DX": 0.0114, "DY": -0.0023}],
        },
        "etapa2_perfil": analizar_perfil_base([tabla_p2]),
        "etapa3_res": {
            "extremos": {"siyy_presa": {"MAX": 2.4e4, "MIN": -1.19e6}},
            "coronacion": [
                {"INST": 0.0, "DX": 0.0, "DY": 0.0},
                {"INST": 0.4, "DX": -0.0014, "DY": -0.0019},
                {"INST": 0.7, "DX": 0.0052, "DY": -0.0018},
                {"INST": 1.0, "DX": 0.0148, "DY": -0.0015},
            ],
        },
        "etapa3_perfil": analizar_perfil_base([tabla_p3]),
        "etapa3_contacto": analizar_contacto_base([tabla_c_depl, tabla_c_stat]),
    }


def cargar_resultados_reales(directorio):
    # type: (Path) -> Dict[str, object]
    """Carga los ficheros CSV reales generados por las tres etapas de Code_Aster."""
    datos = {}  # type: Dict[str, object]

    mapa_res = {
        "etapa1_res": "resultados_presa_base_rigida.csv",
        "etapa2_res": "resultados_presa_cimiento_lineal.csv",
        "etapa3_res": "resultados_presa_contacto.csv",
    }
    for clave, nombre in mapa_res.items():
        ruta = directorio / nombre
        if ruta.exists():
            datos[clave] = extraer_extremos_y_coronacion(leer_tablas_code_aster(ruta))

    mapa_perfiles = {
        "etapa1_perfil": "perfil_base_rigida.csv",
        "etapa2_perfil": "perfil_base_cimiento_lineal.csv",
        "etapa3_perfil": "perfil_base_contacto.csv",
    }
    for clave, nombre in mapa_perfiles.items():
        ruta = directorio / nombre
        if ruta.exists():
            datos[clave] = analizar_perfil_base(leer_tablas_code_aster(ruta))

    ruta_cont = directorio / "contacto_base_presa.csv"
    if ruta_cont.exists():
        datos["etapa3_contacto"] = analizar_contacto_base(leer_tablas_code_aster(ruta_cont))

    return datos


# ---------------------------------------------------------------------------
# 4. Informe comparativo en texto
# ---------------------------------------------------------------------------
def formatear_informe(ref, resultados_fem=None, modo_demo=False):
    # type: (Dict[str, object], Optional[Dict[str, object]], bool) -> str
    """Construye un informe claro de las 4 etapas de la Práctica 8."""
    geom = ref["geometria"]
    acc = ref["acciones"]
    escs = ref["escenarios"]
    usbr = ref["grieta_usbr"]

    lineas = []  # type: List[str]
    titulo = "PRACTICA 8 — PRESA DE GRAVEDAD SOBRE CIMIENTO ROCOSO"
    if modo_demo:
        titulo += " [MODO DEMO]"
    lineas.append("=" * 82)
    lineas.append(titulo)
    lineas.append("=" * 82)
    lineas.append(
        "Geometría: H_d = {:.1f} m, b_c = {:.1f} m, B = {:.1f} m (talud AB = {:.2f}), "
        "H_w = {:.1f} m".format(
            geom["H_d_m"], geom["b_c_m"], geom["B_m"], geom["talud_ab"], geom["H_w_m"]
        )
    )
    lineas.append(
        "Acciones:  A = {:.1f} m2, x_W = {:.3f} m | W = {:.1f} kN/m | "
        "F_w = {:.1f} kN/m (y_w = {:.2f} m) | u_0 = {:.2f} kPa".format(
            geom["area_m2"],
            geom["x_W_m"],
            acc["W_N_m"] / 1.0e3,
            acc["F_w_N_m"] / 1.0e3,
            acc["y_w_m"],
            acc["u0_Pa"] / 1.0e3,
        )
    )
    lineas.append("")
    lineas.append("1. NUMERO GORDO ANALITICO (LEY DEL TRAPECIO DE NAVIER, compresión < 0)")
    lineas.append("-" * 82)
    lineas.append(
        "{:<26s} {:>9s} {:>7s} {:>9s} {:>9s} {:>6s} {:>5s} {:>6s} {:>6s}".format(
            "Escenario", "N'[kN/m]", "e [m]", "s'AA[kPa]", "s'AB[kPa]",
            "Lc[m]", "FSv", "FSd95", "FSd75"
        )
    )
    for etiqueta, clave in (
        ("Sin subpresión (U=0)", "sin_subpresion"),
        ("Drenada (x_d=B/3, u_0/3)", "drenada_tercio"),
        ("Subpresión plena (sin dr.)", "subpresion_plena"),
    ):
        e_d = escs[clave]
        lineas.append(
            "{:<26s} {:>9.1f} {:>7.2f} {:>+9.1f} {:>+9.1f} {:>6.2f} {:>5.2f} {:>6.2f} {:>6.2f}".format(
                etiqueta,
                e_d["N_eff_N_m"] / 1.0e3,
                e_d["excentricidad_m"],
                e_d["sigma_pie_aa_Pa"] / 1.0e3,
                e_d["sigma_pie_ab_Pa"] / 1.0e3,
                e_d["l_grieta_m"],
                e_d["FS_vuelco"],
                e_d["FS_desl_caract"],
                e_d["FS_desl_diseno"],
            )
        )
    lineas.append(
        "  Límite del tercio central B/6 = {:.2f} m. Criterio de Lévy: |sigma_yy(0)| "
        "= {:.1f} kPa < u_0 = {:.1f} kPa (viola Lévy sin drenaje).".format(
            geom["B_m"] / 6.0,
            abs(escs["sin_subpresion"]["sigma_pie_aa_Pa"]) / 1.0e3,
            acc["u0_Pa"] / 1.0e3,
        )
    )
    lineas.append(
        "  Base agrietada USBR (u_0 plena en grieta): L_grieta = {:.2f} m, "
        "B_comp = {:.2f} m, s'AB = {:+.1f} kPa, FS_d(0.95) = {:.2f}.".format(
            usbr["L_grieta_m"],
            usbr["B_comprimida_m"],
            usbr["sigma_pie_ab_Pa"] / 1.0e3,
            usbr["FS_desl_caract"],
        )
    )

    if resultados_fem:
        lineas.append("")
        lineas.append("2. CONTRASTE CON MODELOS CODE_ASTER (ETAPAS 1, 2 Y 3)")
        lineas.append("-" * 82)
        for etiqueta, cl_res, cl_perf in (
            ("Etapa 1 · Base rígida", "etapa1_res", "etapa1_perfil"),
            ("Etapa 2 · Cimiento lineal", "etapa2_res", "etapa2_perfil"),
            ("Etapa 3 · Contacto + subp.", "etapa3_res", "etapa3_perfil"),
        ):
            r_res = resultados_fem.get(cl_res)
            r_perf = resultados_fem.get(cl_perf)
            if not r_res and not r_perf:
                continue
            dx_mm = float("nan")
            if r_res and r_res.get("coronacion"):
                dx_mm = r_res["coronacion"][-1]["DX"] * 1.0e3
            if r_perf:
                lineas.append(
                    "  {:<26s} | DX_cor = {:>6.2f} mm | SIYY(0) = {:>+7.1f} kPa "
                    "(eff {:>+7.1f}) | SIYY(B) = {:>+7.1f} kPa | int(-SIYY) = {:>7.1f} kN/m".format(
                        etiqueta,
                        dx_mm,
                        r_perf["SIYY_pie_aa_Pa"] / 1.0e3,
                        r_perf["SIYY_eff_pie_aa_Pa"] / 1.0e3,
                        r_perf["SIYY_pie_ab_Pa"] / 1.0e3,
                        r_perf["N_total_integrada_N_m"] / 1.0e3,
                    )
                )

        cont = resultados_fem.get("etapa3_contacto")
        if cont:
            n_ref = escs["subpresion_plena"]["N_eff_N_m"]
            err_n = 100.0 * (cont["N_eff_contacto_N_m"] - n_ref) / n_ref
            lineas.append("")
            lineas.append("3. DIAGNOSTICO DE CONTACTO UNILATERAL EN JUNTA (UNITE=28, t = 1.0)")
            lineas.append("-" * 82)
            lineas.append(
                "  Nodos base_presa: {} totales ({} abiertos, {} adheridos, {} deslizando)".format(
                    cont["n_nodos"],
                    cont["n_abiertos"],
                    cont["n_adheridos"],
                    cont["n_deslizantes"],
                )
            )
            lineas.append(
                "  Longitud de grieta abierta: L_grieta = {:.2f} m (B_comprimida = {:.2f} m) | "
                "Apertura max JEU = {:.3f} mm".format(
                    cont["L_grieta_contacto_m"],
                    cont["B_comprimida_contacto_m"],
                    cont["max_apertura_JEU_m"] * 1.0e3,
                )
            )
            lineas.append(
                "  Presión efectiva pico pie AB: LAGS_C_min = {:+.1f} kPa | "
                "Resultante int(-LAGS_C) = {:.1f} kN/m (ref W-U = {:.1f} kN/m, dif {:+.2f}%)".format(
                    cont["LAGS_C_min_Pa"] / 1.0e3,
                    cont["N_eff_contacto_N_m"] / 1.0e3,
                    n_ref / 1.0e3,
                    err_n,
                )
            )

    lineas.append("=" * 82)
    return "\n".join(lineas)


def _construir_parser():
    # type: () -> argparse.ArgumentParser
    parser = argparse.ArgumentParser(
        description="Postproceso analítico y FEM de la Práctica 8 (presa de gravedad)."
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        help="ejecuta el informe completo con datos sintéticos coherentes",
    )
    parser.add_argument(
        "--resultados-dir",
        type=str,
        default=None,
        help="directorio con los ficheros CSV exportados por Code_Aster",
    )
    return parser


def main(argv=None):
    # type: (Optional[Sequence[str]]) -> int
    args = _construir_parser().parse_args(argv)
    ref = calcular_numero_gordo()
    if args.demo:
        resultados = generar_resultados_demo()
        print(formatear_informe(ref, resultados_fem=resultados, modo_demo=True))
        return 0
    if args.resultados_dir:
        carpeta = Path(args.resultados_dir).expanduser().resolve()
        if not carpeta.is_dir():
            print("Error: no existe el directorio {}".format(carpeta), file=sys.stderr)
            return 1
        resultados = cargar_resultados_reales(carpeta)
        print(formatear_informe(ref, resultados_fem=resultados, modo_demo=False))
        return 0
    print(formatear_informe(ref, resultados_fem=None, modo_demo=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
