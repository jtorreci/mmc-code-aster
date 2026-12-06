#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verificador aritmético del cálculo manual previo de las Prácticas 1, 2 y 3.

Referencia numérica única del manual de prácticas de Salome-Meca/Code_Aster:
recalcula a partir de los datos de entrada —nunca copia cifras de un
enunciado— todas las magnitudes del cálculo manual previo, las verifica con
``assert`` (tolerancia relativa 1e-9 en las magnitudes exactas y 1e-6 en las
que derivan de ``tan``/``sqrt``/``sin``) y las imprime en una tabla alineada.
Toda cifra numérica citada por los capítulos y el apéndice del manual debe
salir de la salida de este script.

Uso:

    python3 MMC/code_aster/manual_practicas/verificador_manual.py

Códigos de salida: 0 si todos los ``assert`` pasan; 1 (excepción con mensaje
informativo: valor esperado frente a valor obtenido) si alguno falla.
"""

import math
import sys
from dataclasses import dataclass
from typing import Callable, List, Tuple

# ---------------------------------------------------------------------------
# Datos de entrada — Práctica 1: placa con agujero circular central (SI)
# ---------------------------------------------------------------------------
L_P1 = 1.0            # m, longitud de la placa en X
H_P1 = 0.4            # m, ancho de la placa en Y
R_P1 = 0.08           # m, radio del agujero
E_P1 = 210.0e9        # Pa, módulo de Young
NU_P1 = 0.30          # -, coeficiente de Poisson
SIGMA_Y_P1 = 250.0e6  # Pa, límite elástico
ET_P1 = 2.0e9         # Pa, pendiente tangente (D_SIGM_EPSI en ECRO_LINE)
Q_X_P1 = 120.0e6      # N/m, carga lineal de tracción en el borde (120 MPa)
T_P1 = 1.0            # m, espesor del modelo C_PLAN (sigma_0 = q_x/t)

# ---------------------------------------------------------------------------
# Datos de entrada — Práctica 2: muro de contención en ménsula 2D (SI)
# ---------------------------------------------------------------------------
G = 9.81          # m/s2, gravedad
E_H = 30.0e9      # Pa, módulo de Young del hormigón
NU_H = 0.20       # -, coeficiente de Poisson del hormigón
RHO_H = 2500.0    # kg/m3, densidad del hormigón
E_S = 50.0e6      # Pa, módulo de Young del suelo
NU_S = 0.30       # -, coeficiente de Poisson del suelo
RHO_S = 1900.0    # kg/m3, densidad del suelo
COH = 15.0e3      # Pa, cohesión c del suelo (Mohr-Coulomb)
PHI = 30.0        # grados, ángulo de rozamiento
PSI = 10.0        # grados, ángulo de dilatancia (flujo no asociado)
W_DOM = 24.0      # m, anchura del dominio del terreno en el modelo
H_CIM = 6.0       # m, profundidad de la cimentación
H_MURO = 6.0      # m, altura del muro
B_ZAP = 4.2       # m, ancho de la zapata
E_ZAP = 0.8       # m, canto de la zapata
E_FUSTE = 0.6     # m, espesor del fuste
H_FUSTE = 5.2     # m, altura del fuste sobre la zapata en P2 (2D)
B_TALON = 2.4     # m, longitud del talón
Q_SUP = 20.0e3    # Pa, sobrecarga uniforme sobre el relleno

# ---------------------------------------------------------------------------
# Datos de entrada — Práctica 3: muro en ménsula 3D con relleno parabólico
# ---------------------------------------------------------------------------
L_Z_3D = 24.0     # m, longitud total del muro completo
L_SEMI_3D = 12.0  # m, semimodelo simétrico z en [0, 12] m
H_MAX_3D = 6.0    # m, altura del relleno en el centro z = 0
H_MIN_3D = 2.5    # m, altura del relleno en el extremo z = 12 m
X_FUSTE_3D = 1.8  # m, abscisa del trasdós
X_MAX_3D = 16.0   # m, límite derecho del dominio del suelo

TOL_EXACTA = 1.0e-9  # tolerancia relativa de las magnitudes exactas
TOL_TRIG = 1.0e-6    # tolerancia relativa de las derivadas de tan/sqrt/sin

VERDE = "\033[92m" if sys.stdout.isatty() else ""
RESET = "\033[0m" if sys.stdout.isatty() else ""


@dataclass
class Magnitud:
    """Una magnitud del cálculo manual con su valor, referencia y metadatos."""

    nombre: str
    valor: float
    unidad: str
    formula: str
    referencia: float
    tolerancia: float


# ---------------------------------------------------------------------------
# Funciones auxiliares puras compartidas por varios bloques
# ---------------------------------------------------------------------------
def sigma_0_p1() -> float:
    return Q_X_P1 / T_P1


def kt_peterson() -> float:
    d_h = 2.0 * R_P1 / H_P1
    ktn = 3.00 - 3.13 * d_h + 3.66 * d_h ** 2 - 1.53 * d_h ** 3
    return ktn / (1.0 - d_h)


def gamma_s_n() -> float:
    return RHO_S * G


def gamma_s_kn() -> float:
    return gamma_s_n() / 1.0e3


def gamma_h_kn() -> float:
    return RHO_H * G / 1.0e3


def ka_rankine() -> float:
    return math.tan(math.radians(45.0 - PHI / 2.0)) ** 2


def kp_rankine() -> float:
    return math.tan(math.radians(45.0 + PHI / 2.0)) ** 2


def k_elastico() -> float:
    return NU_S / (1.0 - NU_S)


def k0_jaky() -> float:
    return 1.0 - math.sin(math.radians(PHI))


def z0_con_q() -> float:
    return (2.0 * COH / math.sqrt(ka_rankine()) - Q_SUP) / gamma_s_n()


def altura_relleno_3d(z: float) -> float:
    return H_MAX_3D - (H_MAX_3D - H_MIN_3D) * (z / L_SEMI_3D) ** 2


# ---------------------------------------------------------------------------
# Práctica 1 (carga ajustada sigma_0 = 120.0 MPa)
# ---------------------------------------------------------------------------
def p1_maciza() -> List[Magnitud]:
    """Etapa 1A: placa maciza en tracción uniaxial (sigma_0 = 120.0 MPa)."""
    eps_xx = sigma_0_p1() / E_P1
    eps_yy = -NU_P1 * sigma_0_p1() / E_P1
    return [
        Magnitud("sigma_0", sigma_0_p1() / 1.0e6, "MPa",
                 "sigma_0 = qx/t (t = 1 m)", 120.0, TOL_EXACTA),
        Magnitud("sigma_0/sigma_y", sigma_0_p1() / SIGMA_Y_P1 * 100.0, "%",
                 "fracción del límite elástico sin agujero", 48.0, TOL_EXACTA),
        Magnitud("eps_xx", eps_xx, "-", "eps_xx = sigma_0/E (571.4 ue)",
                 120.0e6 / 210.0e9, TOL_EXACTA),
        Magnitud("Delta_L", eps_xx * L_P1 * 1.0e3, "mm",
                 "Delta_L = eps_xx·L", 120.0e6 / 210.0e9 * 1.0e3, TOL_EXACTA),
        Magnitud("eps_yy", eps_yy, "-", "eps_yy = -nu·sigma_0/E",
                 -0.30 * 120.0e6 / 210.0e9, TOL_EXACTA),
        Magnitud("Delta_H", eps_yy * H_P1 * 1.0e3, "mm",
                 "Delta_H = eps_yy·H", -0.30 * 120.0e6 / 210.0e9 * 0.4 * 1.0e3,
                 TOL_EXACTA),
        Magnitud("F_total", Q_X_P1 * H_P1 / 1.0e6, "MN/m", "F = qx·H",
                 48.0, TOL_EXACTA),
        Magnitud("F_semi", Q_X_P1 * H_P1 / 2.0 / 1.0e6, "MN/m",
                 "F_semi = sigma_0·H/2 (semiligamento)", 24.0, TOL_EXACTA),
    ]


def p1_agujero() -> List[Magnitud]:
    """Etapa 1B: concentración de tensiones en la placa con agujero."""
    d_h = 2.0 * R_P1 / H_P1
    kt = kt_peterson()
    sigma_pico = kt * sigma_0_p1()
    return [
        Magnitud("d/H", d_h, "-", "d/H = 2R/H", 0.4, TOL_EXACTA),
        Magnitud("sigma_net", sigma_0_p1() / (1.0 - d_h) / 1.0e6, "MPa",
                 "sigma_net = sigma_0/(1 - d/H)", 200.0, TOL_EXACTA),
        Magnitud("Ktn", 3.00 - 3.13 * d_h + 3.66 * d_h ** 2 - 1.53 * d_h ** 3,
                 "-", "Ktn = 3.00-3.13(d/H)+3.66(d/H)²-1.53(d/H)³ (Peterson)",
                 2.23568, TOL_EXACTA),
        Magnitud("Kt", kt, "-", "Kt = Ktn/(1 - d/H)",
                 2.23568 / 0.6, TOL_EXACTA),
        Magnitud("sigma_pico_el", sigma_pico / 1.0e6, "MPa",
                 "sigma_pico,el = Kt·sigma_0", 2.23568 / 0.6 * 120.0, TOL_EXACTA),
        Magnitud("sigma_pico_el/sigma_y", sigma_pico / SIGMA_Y_P1, "-",
                 "relación pico elástico / límite elástico",
                 (2.23568 / 0.6 * 120.0) / 250.0, TOL_EXACTA),
        Magnitud("sigma_pico (Kt_inf)", 3.00 * sigma_0_p1() / 1.0e6, "MPa",
                 "Kt_inf = 3.00 (Kirsch, placa infinita)", 360.0, TOL_EXACTA),
    ]


def p1_von_mises() -> List[Magnitud]:
    """Etapa 2: inicio de plastificación de Von Mises y carga de colapso neto."""
    d_h = 2.0 * R_P1 / H_P1
    kt = kt_peterson()
    sigma_max = kt * sigma_0_p1()
    h_p = E_P1 * ET_P1 / (E_P1 - ET_P1)
    sigma_col = SIGMA_Y_P1 * (1.0 - d_h)
    return [
        Magnitud("q_crit", SIGMA_Y_P1 / kt / 1.0e6, "MPa",
                 "q_crit = sigma_y/Kt", 250.0 / (2.23568 / 0.6), TOL_EXACTA),
        Magnitud("t_crit", SIGMA_Y_P1 / sigma_max, "-",
                 "t_crit = sigma_y/sigma_pico,el",
                 250.0 / (2.23568 / 0.6 * 120.0), TOL_EXACTA),
        Magnitud("sigma_col", sigma_col / 1.0e6, "MPa",
                 "sigma_col = sigma_y·(H - 2R)/H (colapso neto)",
                 150.0, TOL_EXACTA),
        Magnitud("sigma_0/sigma_col", sigma_0_p1() / sigma_col * 100.0, "%",
                 "fracción de la carga de colapso neto", 80.0, TOL_EXACTA),
        Magnitud("H_p", h_p / 1.0e9, "GPa", "H_p = E·ET/(E - ET)",
                 210.0 * 2.0 / 208.0, TOL_EXACTA),
    ]


# ---------------------------------------------------------------------------
# Práctica 2 (muro ménsula 2D y evaluación de empujes clásicos)
# ---------------------------------------------------------------------------
def p2_geometria_pesos() -> List[Magnitud]:
    """Pesos específicos, relación de rigideces, áreas y pesos por metro."""
    a_muro = B_ZAP * E_ZAP + E_FUSTE * H_FUSTE
    a_talon = B_TALON * H_FUSTE
    return [
        Magnitud("gamma_h", gamma_h_kn(), "kN/m3", "gamma_h = rho_h·g",
                 24.525, TOL_EXACTA),
        Magnitud("gamma_s", gamma_s_kn(), "kN/m3", "gamma_s = rho_s·g",
                 18.639, TOL_EXACTA),
        Magnitud("E_h/E_s", E_H / E_S, "-", "relación de rigideces",
                 600.0, TOL_EXACTA),
        Magnitud("A_muro", a_muro, "m2", "A_muro = B·e_z + e_f·h_f",
                 6.48, TOL_EXACTA),
        Magnitud("W_muro", gamma_h_kn() * a_muro, "kN/m",
                 "W_muro = gamma_h·A_muro", 158.922, TOL_EXACTA),
        Magnitud("A_talon", a_talon, "m2", "A_talon = b_t·h_f",
                 12.48, TOL_EXACTA),
        Magnitud("W_talon", gamma_s_kn() * a_talon, "kN/m",
                 "W_talon = gamma_s·A_talon", 232.61472, TOL_EXACTA),
        Magnitud("Q_talon", Q_SUP * B_TALON / 1.0e3, "kN/m",
                 "Q_talon = q·b_t", 48.0, TOL_EXACTA),
    ]


def p2_geoestatico() -> List[Magnitud]:
    """Tensiones geoestáticas en campo lejano y coeficientes laterales."""
    z_base = H_MURO
    z_fondo = H_MURO + H_CIM
    q_kpa = Q_SUP / 1.0e3
    return [
        Magnitud("sigma_v(z=6 m, t=0.5)", gamma_s_kn() * z_base, "kPa",
                 "sigma_v = gamma_s·z (fase geoestática, t <= 0.5)",
                 111.834, TOL_EXACTA),
        Magnitud("sigma_v(z=6 m, t=1.0)", gamma_s_kn() * z_base + q_kpa, "kPa",
                 "sigma_v = gamma_s·z + q (t = 1.0)", 131.834, TOL_EXACTA),
        Magnitud("sigma_v(z=12 m, t=0.5)", gamma_s_kn() * z_fondo, "kPa",
                 "sigma_v = gamma_s·z", 223.668, TOL_EXACTA),
        Magnitud("sigma_v(z=12 m, t=1.0)", gamma_s_kn() * z_fondo + q_kpa, "kPa",
                 "sigma_v = gamma_s·z + q", 243.668, TOL_EXACTA),
        Magnitud("K_el", k_elastico(), "-",
                 "K_el = nu_s/(1 - nu_s) (elástico confinado)",
                 0.30 / 0.70, TOL_EXACTA),
        Magnitud("K0", k0_jaky(), "-",
                 "K0 = 1 - sin(phi) (reposo Jaky)", 0.5, TOL_TRIG),
    ]


def p2_rankine_y_empujes() -> List[Magnitud]:
    """Empujes clásicos sobre H = 6.0 m: Rankine activo/pasivo, K_el y K0."""
    ka = ka_rankine()
    kp = kp_rankine()
    kel = k_elastico()
    k0 = k0_jaky()
    theta_a = 45.0 + PHI / 2.0
    theta_p = 45.0 - PHI / 2.0
    p_t = COH / math.tan(math.radians(PHI)) / 1.0e3
    z0_sin_q = 2.0 * COH / (gamma_s_n() * math.sqrt(ka))
    z0_q = z0_con_q()
    e_vert = (0.5 * gamma_s_n() * H_MURO ** 2 + Q_SUP * H_MURO) / 1.0e3
    ea_tri = 0.5 * ka * gamma_s_n() * H_MURO ** 2 / 1.0e3
    ea_q = ka * Q_SUP * H_MURO / 1.0e3
    ea_gran = ea_tri + ea_q
    ye_gran = (ea_tri * (H_MURO / 3.0) + ea_q * (H_MURO / 2.0)) / ea_gran
    e_el = kel * e_vert
    e_0 = k0 * e_vert
    sha_base = (ka * (gamma_s_n() * H_MURO + Q_SUP) - 2.0 * COH * math.sqrt(ka)) / 1.0e3
    e_ac_comp = 0.5 * ka * gamma_s_n() * (H_MURO - z0_q) ** 2 / 1.0e3
    ye_coh = (H_MURO - z0_q) / 3.0
    e_ac_net = ea_gran - 2.0 * COH * math.sqrt(ka) * H_MURO / 1.0e3
    return [
        Magnitud("Ka", ka, "-", "Ka = tan²(45° - phi/2)",
                 1.0 / 3.0, TOL_TRIG),
        Magnitud("Kp", kp, "-", "Kp = tan²(45° + phi/2)", 3.0, TOL_TRIG),
        Magnitud("theta_a", theta_a, "°", "theta_a = 45° + phi/2", 60.0, TOL_EXACTA),
        Magnitud("theta_p", theta_p, "°", "theta_p = 45° - phi/2", 30.0, TOL_EXACTA),
        Magnitud("p_t", p_t, "kPa", "p_t = c/tan(phi) (vértice de tracción)",
                 15.0 / math.tan(math.radians(30.0)), TOL_TRIG),
        Magnitud("E_a,gran (triang.)", ea_tri, "kN/m", "0.5·Ka·gamma_s·H²",
                 111.834, TOL_TRIG),
        Magnitud("E_a,gran (sobrec.)", ea_q, "kN/m", "Ka·q·H", 40.0, TOL_TRIG),
        Magnitud("E_a,gran", ea_gran, "kN/m", "Rankine activo granular (c=0)",
                 151.834, TOL_TRIG),
        Magnitud("y_E,gran", ye_gran, "m", "centro de empujes granular (0.377·H)",
                 (111.834 * 2.0 + 40.0 * 3.0) / 151.834, TOL_TRIG),
        Magnitud("E_el", e_el, "kN/m", "elástico confinado K_el·E_v",
                 (0.3 / 0.7) * 455.502, TOL_EXACTA),
        Magnitud("E_0", e_0, "kN/m", "reposo Jaky K0·E_v", 0.5 * 455.502, TOL_TRIG),
        Magnitud("z0_sin_q", z0_sin_q, "m", "z0 = 2c/(gamma_s·√Ka)",
                 2.0 * 15000.0 / (18639.0 / math.sqrt(3.0)), TOL_TRIG),
        Magnitud("z0_con_q", z0_q, "m", "z0 = (2c/√Ka - q)/gamma_s",
                 (2.0 * 15000.0 * math.sqrt(3.0) - 20000.0) / 18639.0, TOL_TRIG),
        Magnitud("sigma_ha(H)", sha_base, "kPa",
                 "Ka·(gamma_s·H + q) - 2c·√Ka",
                 (131.834 / 3.0) - 30.0 / math.sqrt(3.0), TOL_TRIG),
        Magnitud("E_a,coh,comp", e_ac_comp, "kN/m",
                 "0.5·Ka·gamma_s·(H - z0,con q)²",
                 57.045374269881044, TOL_TRIG),
        Magnitud("y_E,coh", ye_coh, "m", "(H - z0,con q)/3",
                 (6.0 - (2.0 * 15000.0 * math.sqrt(3.0) - 20000.0) / 18639.0) / 3.0,
                 TOL_TRIG),
        Magnitud("E_a,coh,net", e_ac_net, "kN/m",
                 "E_a,gran - 2c·√Ka·H (incl. tracción)",
                 151.834 - 2.0 * 15.0 / math.sqrt(3.0) * 6.0, TOL_TRIG),
    ]


def p2_rigidez() -> List[Magnitud]:
    """Rigidez del fuste en ménsula y flecha elástica orientativa."""
    i_f = E_FUSTE ** 3 / 12.0
    ei = E_H * i_f
    l_vano = H_MURO
    p0 = ka_rankine() * gamma_s_n() * H_MURO / 1.0e3
    w = ka_rankine() * Q_SUP / 1.0e3
    delta_tri = p0 * 1.0e3 * l_vano ** 4 / (30.0 * ei) * 1.0e3
    delta_unif = w * 1.0e3 * l_vano ** 4 / (8.0 * ei) * 1.0e3
    return [
        Magnitud("I_f", i_f, "m4", "I_f = e_f³/12", 0.018, TOL_EXACTA),
        Magnitud("E_h·I_f", ei / 1.0e6, "MN·m2", "E_h·I_f", 540.0, TOL_EXACTA),
        Magnitud("p0", p0, "kPa", "p0 = Ka·gamma_s·Hm", 37.278, TOL_TRIG),
        Magnitud("w", w, "kPa", "w = Ka·q", 20.0 / 3.0, TOL_TRIG),
        Magnitud("delta_tri", delta_tri, "mm", "p0·L⁴/(30·E_h·I_f)",
                 2.98224, TOL_TRIG),
        Magnitud("delta_unif", delta_unif, "mm", "w·L⁴/(8·E_h·I_f)",
                 2.0, TOL_TRIG),
        Magnitud("delta_total", delta_tri + delta_unif, "mm",
                 "delta_tri + delta_unif", 4.98224, TOL_TRIG),
    ]


# ---------------------------------------------------------------------------
# Práctica 3: evolución 3D (muro con relleno de altura parabólica)
# ---------------------------------------------------------------------------
def p3_geometria_3d() -> List[Magnitud]:
    """Perfil parabólico h(z) y volúmenes exactos del semimodelo 3D."""
    h_bar = H_MAX_3D - (H_MAX_3D - H_MIN_3D) / 3.0
    area_muro_3d = B_ZAP * E_ZAP + E_FUSTE * H_MURO  # zapata [-0.8, 0] + fuste [0, 6]
    vol_horm = area_muro_3d * L_SEMI_3D
    vol_cim_neta = (W_DOM * H_CIM - B_ZAP * E_ZAP) * L_SEMI_3D
    vol_relleno = (X_MAX_3D - X_FUSTE_3D) * h_bar * L_SEMI_3D
    vol_suelo = vol_cim_neta + vol_relleno
    return [
        Magnitud("h(z=0 m)", altura_relleno_3d(0.0), "m",
                 "h(z) = 6.0 - 3.5·(z/12)²", 6.0, TOL_EXACTA),
        Magnitud("h(z=6 m)", altura_relleno_3d(6.0), "m",
                 "h(6) = 6.0 - 3.5·0.25", 5.125, TOL_EXACTA),
        Magnitud("h(z=11.5 m)", altura_relleno_3d(11.5), "m",
                 "h(11.5) = 6.0 - 3.5·(11.5/12)²",
                 6.0 - 3.5 * (11.5 / 12.0) ** 2, TOL_EXACTA),
        Magnitud("h(z=12 m)", altura_relleno_3d(12.0), "m",
                 "h(12) = H_min", 2.5, TOL_EXACTA),
        Magnitud("h_bar", h_bar, "m", "H_max - (H_max - H_min)/3",
                 29.0 / 6.0, TOL_EXACTA),
        Magnitud("V_hormigon_semi", vol_horm, "m3",
                 "(B·e_z + e_f·H_muro)·(L_z/2)", 83.52, TOL_EXACTA),
        Magnitud("V_relleno_semi", vol_relleno, "m3",
                 "(X_max - x_trasdos)·h_bar·(L_z/2)", 823.60, TOL_EXACTA),
        Magnitud("V_suelo_semi", vol_suelo, "m3",
                 "V_cim_neta + V_relleno_semi", 2511.28, TOL_EXACTA),
    ]


def p3_franjas_y_totales_3d() -> List[Magnitud]:
    """Empujes 2D independientes por franja y totales 3D (12 m y 24 m)."""
    gam = gamma_s_n()
    ka = ka_rankine()
    k0 = k0_jaky()
    z0_q = z0_con_q()
    dh = H_MAX_3D - H_MIN_3D

    def _franja(z: float) -> Tuple[float, float, float]:
        h = altura_relleno_3d(z)
        ev = (0.5 * gam * h ** 2 + Q_SUP * h) / 1.0e3
        hc = max(0.0, h - z0_q)
        return ka * ev, k0 * ev, (0.5 * ka * gam * hc ** 2) / 1.0e3

    eg0, e00, ec0 = _franja(0.0)
    eg6, e06, ec6 = _franja(6.0)
    eg115, e0115, ec115 = _franja(11.5)
    eg12, e012, ec12 = _franja(12.0)

    int_h = L_SEMI_3D * (H_MAX_3D - dh / 3.0)
    int_h2 = L_SEMI_3D * (
        H_MAX_3D ** 2 - (2.0 / 3.0) * H_MAX_3D * dh + (1.0 / 5.0) * dh ** 2
    )
    hc0 = H_MAX_3D - z0_q
    int_hc2 = L_SEMI_3D * (
        hc0 ** 2 - (2.0 / 3.0) * hc0 * dh + (1.0 / 5.0) * dh ** 2
    )
    int_ev = (0.5 * gam * int_h2 + Q_SUP * int_h) / 1.0e3
    semi_gran = ka * int_ev
    semi_e0 = k0 * int_ev
    semi_coh = (0.5 * ka * gam * int_hc2) / 1.0e3

    return [
        Magnitud("Ea,gran(z=0)", eg0, "kN/m", "franja 2D en z = 0 m", 151.834, TOL_TRIG),
        Magnitud("E0(z=0)", e00, "kN/m", "franja 2D en z = 0 m", 227.751, TOL_TRIG),
        Magnitud("Ea,coh(z=0)", ec0, "kN/m", "franja 2D en z = 0 m", 57.045374269881, TOL_TRIG),
        Magnitud("Ea,gran(z=6)", eg6, "kN/m", "franja 2D en z = 6 m", 115.760830729167, TOL_TRIG),
        Magnitud("E0(z=6)", e06, "kN/m", "franja 2D en z = 6 m", 173.641246093750, TOL_TRIG),
        Magnitud("Ea,coh(z=6)", ec6, "kN/m", "franja 2D en z = 6 m", 36.127649565275, TOL_TRIG),
        Magnitud("Ea,gran(z=11.5)", eg115, "kN/m", "franja 2D en z = 11.5 m", 42.675529594139, TOL_TRIG),
        Magnitud("E0(z=11.5)", e0115, "kN/m", "franja 2D en z = 11.5 m", 64.013294391208, TOL_TRIG),
        Magnitud("Ea,coh(z=11.5)", ec115, "kN/m", "franja 2D en z = 11.5 m", 3.562113416342, TOL_TRIG),
        Magnitud("Ea,gran(z=12)", eg12, "kN/m", "franja 2D en z = 12 m", 36.082291666667, TOL_TRIG),
        Magnitud("E0(z=12)", e012, "kN/m", "franja 2D en z = 12 m", 54.123437500000, TOL_TRIG),
        Magnitud("Ea,coh(z=12)", ec12, "kN/m", "franja 2D en z = 12 m", 1.915444201458, TOL_TRIG),
        Magnitud("Semi Ea,gran (12 m)", semi_gran, "kN",
                 "int_0^12 Ea,gran(z) dz", 1298.113766666666, TOL_TRIG),
        Magnitud("Semi E0 (12 m)", semi_e0, "kN",
                 "int_0^12 E0(z) dz", 1947.170650000000, TOL_TRIG),
        Magnitud("Semi Ea,coh (12 m)", semi_coh, "kN",
                 "int_0^12 Ea,coh(z) dz", 403.137370964882, TOL_TRIG),
        Magnitud("Full Ea,gran (24 m)", 2.0 * semi_gran, "kN",
                 "2 · Semi Ea,gran (muro completo)", 2596.227533333333, TOL_TRIG),
        Magnitud("Full E0 (24 m)", 2.0 * semi_e0, "kN",
                 "2 · Semi E0 (muro completo)", 3894.341300000000, TOL_TRIG),
        Magnitud("Full Ea,coh (24 m)", 2.0 * semi_coh, "kN",
                 "2 · Semi Ea,coh (muro completo)", 806.274741929764, TOL_TRIG),
    ]


# ---------------------------------------------------------------------------
# Verificación e impresión
# ---------------------------------------------------------------------------
def comprobar(m: Magnitud) -> None:
    """Verifica una magnitud con ``assert`` y mensaje informativo."""
    correcto = math.isclose(m.valor, m.referencia, rel_tol=m.tolerancia)
    assert correcto, (
        f"FALLO en {m.nombre}: esperado {m.referencia!r}, "
        f"obtenido {m.valor!r} (tolerancia relativa {m.tolerancia:g})"
    )


def fmt(v: float) -> str:
    """Formatea un valor: notación científica bajo 1e-3, 7 cifras el resto."""
    if v != 0.0 and (abs(v) < 1.0e-3 or abs(v) >= 1.0e5):
        return f"{v:.6e}"
    texto = f"{v:.7g}"
    if "." not in texto:
        texto += ".0"
    return texto


def main() -> int:
    """Ejecuta los assert de todos los bloques e imprime la tabla."""
    bloques: List[Tuple[str, Callable[[], List[Magnitud]]]] = [
        ("Práctica 1 · Etapa 1A — placa maciza (sigma_0 = 120 MPa)", p1_maciza),
        ("Práctica 1 · Etapa 1B — placa con agujero (Peterson/Kirsch)", p1_agujero),
        ("Práctica 1 · Etapa 2 — plastificación de Von Mises y colapso neto", p1_von_mises),
        ("Práctica 2 · Geometría y pesos por metro", p2_geometria_pesos),
        ("Práctica 2 · Tensiones geoestáticas y coeficientes K_el / K0", p2_geoestatico),
        ("Práctica 2 · Empujes clásicos (Rankine activo/pasivo, K_el, K0)", p2_rankine_y_empujes),
        ("Práctica 2 · Rigidez y flecha elástica del fuste", p2_rigidez),
        ("Práctica 3 (3D) · Perfil parabólico h(z) y volúmenes exactos", p3_geometria_3d),
        ("Práctica 3 (3D) · Empujes por franja 2D y totales (12 m / 24 m)", p3_franjas_y_totales_3d),
    ]

    tablas = [(titulo, bloque()) for titulo, bloque in bloques]
    for _, magnitudes in tablas:
        for m in magnitudes:
            comprobar(m)

    filas = [m for _, magnitudes in tablas for m in magnitudes]
    w_nom = max(len(m.nombre) for m in filas)
    w_val = max(len(fmt(m.valor)) for m in filas)
    w_uni = max(len(m.unidad) for m in filas)
    w_for = max(len(m.formula) for m in filas)
    w_est = len("estado")
    regla = "-+-".join("-" * w for w in (w_nom, w_val, w_uni, w_for, w_est))

    print("Referencia numérica del cálculo manual — Prácticas 1, 2 y 3 (3D)")
    print("valores recalculados desde los datos de entrada; "
          "estado en verde = assert superado")
    print()
    print(f"{'magnitud':<{w_nom}} | {'valor':>{w_val}} | "
          f"{'unidad':<{w_uni}} | {'fórmula':<{w_for}} | estado")
    print(regla)
    for titulo, magnitudes in tablas:
        print(f"\n{titulo}")
        for m in magnitudes:
            estado = f"{VERDE}OK{RESET}"
            print(f"{m.nombre:<{w_nom}} | {fmt(m.valor):>{w_val}} | "
                  f"{m.unidad:<{w_uni}} | {m.formula:<{w_for}} | {estado}")

    print(f"\nVerificación superada: {len(filas)} magnitudes con assert "
          f"en verde; salida con exit 0.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
