#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Geometría GEOM y mallas SMESH 3D de la Práctica 12: placa de anclaje 3D.

Construye el semimodelo tridimensional simétrico respecto al plano z = 0
(z en [0.0, 0.40] m) de una placa de anclaje metálica con muñón de pilar sobre
pedestal de hormigón y cuatro pernos M24 (dos en el semimodelo):

- Pedestal de hormigón (``pedestal``):
  x en [-0.40, +0.40] m, y en [-0.35, 0.0] m, z en [0.0, 0.40] m
  (representa un pedestal completo de 0.80 x 0.80 x 0.35 m).
- Placa base de acero S275 (``placa``):
  x en [-0.25, +0.25] m, y en [0.0, 0.020] m (espesor t_p = 20 mm),
  z en [0.0, 0.20] m (placa completa de 0.50 x 0.40 m).
- Muñón de pilar de acero S275 (``pilar``):
  x en [-0.10, +0.10] m, y en [0.020, 0.25] m, z en [0.0, 0.10] m
  (sección completa de 0.20 x 0.20 m, cabeza en y = 0.25 m).
- Pernos de anclaje M24 clase 8.8 (``pernos``, elementos 1D SEG2 BARRE):
  dos barras verticales en (x = -0.20, z = 0.14) m (lado traccionado) y
  (x = +0.20, z = 0.14) m (lado comprimido), desde la cara superior de la
  placa (y = 0.020 m, nodo compartido con ``placa``) hasta los nodos de
  anclaje empotrados (y = -0.25 m, grupo ``base_pernos``).

Exporta dos mallas MED 3D tetraédricas (NETGEN_1D2D3D, 1.er orden):
1. ``Mesh1_anclaje_conforme.med``: partición sólida 100 % conforme de
   ``pedestal`` + ``placa`` + ``pilar`` para la Etapa 1 (unión monolítica
   lineal).
2. ``Mesh1_anclaje_contacto.med``: malla compuesta no conforme en y = 0
   formada por el conjunto de acero (``placa`` + ``pilar`` particionados),
   el ``pedestal`` independiente (caras explícitas ``cara_placa`` y
   ``cara_pedestal`` en y = 0) y las dos barras 1D ``SEG2`` de los pernos
   (``pernos``, ``perno_trac``, ``perno_comp``).

Ejecución:
- En Salome-Meca v2023 (Python 3.6.5, modo texto):
  ``salome -t anclaje_geom_smesh.py``
  o con directorio de salida explícito:
  ``SALOME_OUT_DIR=/ruta/med salome -t anclaje_geom_smesh.py``
- Verificación geométrica en Python puro (sin Salome):
  ``python3 anclaje_geom_smesh.py --verificar-geometria``
"""

import argparse
import math
import os
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Parámetros geométricos SI [m]
# ---------------------------------------------------------------------------
X_PED_MIN = -0.40
X_PED_MAX = 0.40
Y_PED_MIN = -0.35
Y_INTERFAZ = 0.0
Z_SIM = 0.0
Z_PED_MAX = 0.40

X_PLACA_MIN = -0.25
X_PLACA_MAX = 0.25
T_PLACA = 0.020
Y_PLACA_SUP = Y_INTERFAZ + T_PLACA
Z_PLACA_MAX = 0.20

X_PILAR_MIN = -0.10
X_PILAR_MAX = 0.10
Y_PILAR_SUP = 0.25
Z_PILAR_MAX = 0.10

# Pernos M24 clase 8.8 (2 pernos en semimodelo = 4 pernos totales)
X_PERNO_TRAC = -0.20
X_PERNO_COMP = 0.20
Z_PERNO = 0.14
Y_PERNO_SUP = Y_PLACA_SUP
Y_PERNO_INF = -0.25
L_PERNO = Y_PERNO_SUP - Y_PERNO_INF   # 0.270 m
AREA_PERNO = 3.53e-4                  # 353 mm^2 (área resistente M24)

# Dimensiones derivadas (modelo completo)
B_PED = X_PED_MAX - X_PED_MIN         # 0.80 m
L_PED = 2.0 * Z_PED_MAX               # 0.80 m
H_PED = Y_INTERFAZ - Y_PED_MIN        # 0.35 m
B_PLACA = X_PLACA_MAX - X_PLACA_MIN   # 0.50 m
L_PLACA = 2.0 * Z_PLACA_MAX           # 0.40 m
B_PILAR = X_PILAR_MAX - X_PILAR_MIN   # 0.20 m
L_PILAR = 2.0 * Z_PILAR_MAX           # 0.20 m
H_PILAR = Y_PILAR_SUP - Y_PLACA_SUP   # 0.230 m

TOL_GEOM = 1.0e-5

# Parámetros físicos y de carga para comprobación analítica rápida
E_HORM = 32.0e9        # Pa (C30/37)
NU_HORM = 0.20
E_ACERO = 210.0e9      # Pa (S275 / pernos 8.8)
NU_ACERO = 0.30
SY_PLACA = 275.0e6     # Pa
SY_PERNO = 640.0e6     # Pa
MU_COULOMB = 0.40
N_COMP_TOTAL = 400.0e3 # N (axil de compresión total, N = -400 kN)
MZ_TOP_TOTAL = 120.0e3 # N*m (momento total en cabeza de pilar)
VX_TOTAL = 60.0e3      # N (cortante horizontal total)

# Parámetros de mallado 3D (objetivo: ~3500-5500 nodos totales, < 45 s en solver)
TAM_PED_MAX = 0.085
TAM_PED_MIN = 0.018
TAM_HUELLA_MAX = 0.032
TAM_PLACA_MAX = 0.022
TAM_PLACA_MIN = 0.010
TAM_PILAR_MAX = 0.038
TAM_PILAR_MIN = 0.014

# Nombres exactos de grupos consumidos por los ficheros .comm
GRUPO_PEDESTAL = "pedestal"
GRUPO_PLACA = "placa"
GRUPO_PILAR = "pilar"
GRUPO_BASE_PEDESTAL = "base_pedestal"
GRUPO_BASE_PEDESTAL_NO = "base_pedestal_no"
GRUPO_CABEZA_PILAR = "cabeza_pilar"
GRUPO_SIMETRIA_Z = "simetria_z"
GRUPO_CARA_PLACA = "cara_placa"
GRUPO_CARA_PEDESTAL = "cara_pedestal"
GRUPO_ARISTA_SIM_PLACA = "arista_sim_placa"
GRUPO_PERNOS = "pernos"
GRUPO_PERNO_TRAC = "perno_trac"
GRUPO_PERNO_COMP = "perno_comp"
GRUPO_BASE_PERNOS = "base_pernos"
GRUPO_PERNO_TRAC_TOP = "perno_trac_top"
GRUPO_PERNO_COMP_TOP = "perno_comp_top"
GRUPO_BORDE_TRAC = "borde_trac"
GRUPO_BORDE_COMP = "borde_comp"
GRUPO_CABEZA_CENTRO = "cabeza_centro"

FICHERO_MED_CONFORME = "Mesh1_anclaje_conforme.med"
FICHERO_MED_CONTACTO = "Mesh1_anclaje_contacto.med"


# ---------------------------------------------------------------------------
# Funciones matemáticas y clasificadores puros (sin Salome-Meca)
# ---------------------------------------------------------------------------
def volumenes_exactos() -> Dict[str, float]:
    """Volúmenes analíticos exactos del semimodelo 3D (z en [0, 0.40] m)."""
    vol_pedestal = (X_PED_MAX - X_PED_MIN) * (Y_INTERFAZ - Y_PED_MIN) * Z_PED_MAX
    vol_placa = (X_PLACA_MAX - X_PLACA_MIN) * T_PLACA * Z_PLACA_MAX
    vol_pilar = (X_PILAR_MAX - X_PILAR_MIN) * H_PILAR * Z_PILAR_MAX
    vol_acero = vol_placa + vol_pilar
    return {
        "vol_pedestal_semi_m3": vol_pedestal,
        "vol_placa_semi_m3": vol_placa,
        "vol_pilar_semi_m3": vol_pilar,
        "vol_acero_semi_m3": vol_acero,
        "vol_total_semi_m3": vol_pedestal + vol_acero,
        "vol_pedestal_completo_m3": 2.0 * vol_pedestal,
        "vol_placa_completo_m3": 2.0 * vol_placa,
        "vol_pilar_completo_m3": 2.0 * vol_pilar,
    }


def tensiones_cabeza_pilar() -> Dict[str, float]:
    """Tracciones equivalentes sobre cabeza_pilar (y = 0.25 m) y momento en y = 0."""
    area_col = B_PILAR * L_PILAR
    iz_col = L_PILAR * (B_PILAR ** 3) / 12.0
    fy_unif = -N_COMP_TOTAL / area_col
    pendiente_fy = -MZ_TOP_TOTAL / iz_col
    fx_cort = VX_TOTAL / area_col
    mz_base = MZ_TOP_TOTAL + VX_TOTAL * Y_PILAR_SUP
    return {
        "area_col_completa_m2": area_col,
        "area_col_semi_m2": 0.5 * area_col,
        "iz_col_completa_m4": iz_col,
        "fy_unif_pa": fy_unif,
        "pendiente_fy_pa_m": pendiente_fy,
        "fy_borde_comp_pa": fy_unif + pendiente_fy * X_PILAR_MAX,
        "fy_borde_trac_pa": fy_unif + pendiente_fy * X_PILAR_MIN,
        "fx_cortante_pa": fx_cort,
        "mz_top_total_nm": MZ_TOP_TOTAL,
        "mz_base_total_nm": mz_base,
    }


def clasificar_solidos(
    cajas_y_cdg: Sequence[Tuple[float, float, float, float, float, float, float, float, float]],
) -> Dict[str, List[int]]:
    """Clasifica sólidos 3D por (xc, yc, zc, x0, x1, y0, y1, z0, z1)."""
    res = {
        GRUPO_PEDESTAL: [],
        GRUPO_PLACA: [],
        GRUPO_PILAR: [],
    }  # type: Dict[str, List[int]]
    for idx, (_xc, yc, _zc, x0, x1, y0, y1, z0, z1) in enumerate(cajas_y_cdg):
        if (
            abs(y0 - Y_PED_MIN) <= TOL_GEOM
            and abs(y1 - Y_INTERFAZ) <= TOL_GEOM
            and abs(x0 - X_PED_MIN) <= TOL_GEOM
            and abs(x1 - X_PED_MAX) <= TOL_GEOM
        ):
            res[GRUPO_PEDESTAL].append(idx)
        elif (
            abs(y0 - Y_INTERFAZ) <= TOL_GEOM
            and abs(y1 - Y_PLACA_SUP) <= TOL_GEOM
            and abs(x0 - X_PLACA_MIN) <= TOL_GEOM
            and abs(x1 - X_PLACA_MAX) <= TOL_GEOM
        ):
            res[GRUPO_PLACA].append(idx)
        elif (
            abs(y0 - Y_PLACA_SUP) <= TOL_GEOM
            and abs(y1 - Y_PILAR_SUP) <= TOL_GEOM
            and abs(x0 - X_PILAR_MIN) <= TOL_GEOM
            and abs(x1 - X_PILAR_MAX) <= TOL_GEOM
        ):
            res[GRUPO_PILAR].append(idx)
        elif yc < Y_INTERFAZ - TOL_GEOM and z0 >= -TOL_GEOM and z1 <= Z_PED_MAX + TOL_GEOM:
            res[GRUPO_PEDESTAL].append(idx)
    return res


def clasificar_caras_conforme(
    cajas_y_cdg: Sequence[Tuple[float, float, float, float, float, float, float, float, float]],
) -> Dict[str, List[int]]:
    """Clasifica caras del dominio conforme (pedestal + placa + pilar)."""
    familias = {
        GRUPO_BASE_PEDESTAL: [],
        GRUPO_CABEZA_PILAR: [],
        GRUPO_SIMETRIA_Z: [],
        "huella_placa": [],
    }  # type: Dict[str, List[int]]
    for idx, (_xc, _yc, _zc, x0, x1, y0, y1, z0, z1) in enumerate(cajas_y_cdg):
        if abs(y0 - Y_PED_MIN) <= TOL_GEOM and abs(y1 - Y_PED_MIN) <= TOL_GEOM:
            familias[GRUPO_BASE_PEDESTAL].append(idx)
        elif abs(y0 - Y_PILAR_SUP) <= TOL_GEOM and abs(y1 - Y_PILAR_SUP) <= TOL_GEOM:
            familias[GRUPO_CABEZA_PILAR].append(idx)
        elif abs(z0 - Z_SIM) <= TOL_GEOM and abs(z1 - Z_SIM) <= TOL_GEOM:
            familias[GRUPO_SIMETRIA_Z].append(idx)
        elif (
            abs(y0 - Y_INTERFAZ) <= TOL_GEOM
            and abs(y1 - Y_INTERFAZ) <= TOL_GEOM
            and x0 >= X_PLACA_MIN - TOL_GEOM
            and x1 <= X_PLACA_MAX + TOL_GEOM
            and z0 >= Z_SIM - TOL_GEOM
            and z1 <= Z_PLACA_MAX + TOL_GEOM
        ):
            familias["huella_placa"].append(idx)
    return familias


def clasificar_caras_acero(
    cajas_y_cdg: Sequence[Tuple[float, float, float, float, float, float, float, float, float]],
) -> Dict[str, List[int]]:
    """Clasifica caras del conjunto de acero (placa + pilar) para contacto."""
    familias = {
        GRUPO_CARA_PLACA: [],
        GRUPO_CABEZA_PILAR: [],
        GRUPO_SIMETRIA_Z: [],
    }  # type: Dict[str, List[int]]
    for idx, (_xc, _yc, _zc, x0, x1, y0, y1, z0, z1) in enumerate(cajas_y_cdg):
        if abs(y0 - Y_INTERFAZ) <= TOL_GEOM and abs(y1 - Y_INTERFAZ) <= TOL_GEOM:
            familias[GRUPO_CARA_PLACA].append(idx)
        elif abs(y0 - Y_PILAR_SUP) <= TOL_GEOM and abs(y1 - Y_PILAR_SUP) <= TOL_GEOM:
            familias[GRUPO_CABEZA_PILAR].append(idx)
        elif abs(z0 - Z_SIM) <= TOL_GEOM and abs(z1 - Z_SIM) <= TOL_GEOM:
            familias[GRUPO_SIMETRIA_Z].append(idx)
    return familias


def clasificar_caras_pedestal(
    cajas_y_cdg: Sequence[Tuple[float, float, float, float, float, float, float, float, float]],
) -> Dict[str, List[int]]:
    """Clasifica caras del pedestal independiente para contacto."""
    familias = {
        GRUPO_BASE_PEDESTAL: [],
        GRUPO_CARA_PEDESTAL: [],
        GRUPO_SIMETRIA_Z: [],
        "huella_placa": [],
    }  # type: Dict[str, List[int]]
    for idx, (_xc, _yc, _zc, x0, x1, y0, y1, z0, z1) in enumerate(cajas_y_cdg):
        if abs(y0 - Y_PED_MIN) <= TOL_GEOM and abs(y1 - Y_PED_MIN) <= TOL_GEOM:
            familias[GRUPO_BASE_PEDESTAL].append(idx)
        elif abs(y0 - Y_INTERFAZ) <= TOL_GEOM and abs(y1 - Y_INTERFAZ) <= TOL_GEOM:
            familias[GRUPO_CARA_PEDESTAL].append(idx)
            if (
                x0 >= X_PLACA_MIN - TOL_GEOM
                and x1 <= X_PLACA_MAX + TOL_GEOM
                and z0 >= Z_SIM - TOL_GEOM
                and z1 <= Z_PLACA_MAX + TOL_GEOM
            ):
                familias["huella_placa"].append(idx)
        elif abs(z0 - Z_SIM) <= TOL_GEOM and abs(z1 - Z_SIM) <= TOL_GEOM:
            familias[GRUPO_SIMETRIA_Z].append(idx)
    return familias


def verificar_geometria() -> Dict[str, object]:
    """Ejecuta comprobaciones geométricas, de pernos y clasificadores sin Salome."""
    assert abs(B_PED - 0.80) <= TOL_GEOM
    assert abs(L_PED - 0.80) <= TOL_GEOM
    assert abs(H_PED - 0.35) <= TOL_GEOM
    assert abs(B_PLACA - 0.50) <= TOL_GEOM
    assert abs(L_PLACA - 0.40) <= TOL_GEOM
    assert abs(T_PLACA - 0.020) <= TOL_GEOM
    assert abs(B_PILAR - 0.20) <= TOL_GEOM
    assert abs(L_PILAR - 0.20) <= TOL_GEOM
    assert abs(Y_PILAR_SUP - 0.25) <= TOL_GEOM
    assert abs(L_PERNO - 0.270) <= TOL_GEOM

    # Pernos estrictamente dentro de la placa y fuera de la huella del pilar
    assert X_PLACA_MIN < X_PERNO_TRAC < X_PILAR_MIN
    assert X_PILAR_MAX < X_PERNO_COMP < X_PLACA_MAX
    assert Z_PILAR_MAX < Z_PERNO < Z_PLACA_MAX
    assert Y_PED_MIN < Y_PERNO_INF < Y_INTERFAZ

    vols = volumenes_exactos()
    assert abs(vols["vol_pedestal_semi_m3"] - 0.112) <= 1.0e-9
    assert abs(vols["vol_placa_semi_m3"] - 0.0020) <= 1.0e-9
    assert abs(vols["vol_pilar_semi_m3"] - 0.0046) <= 1.0e-9
    assert abs(vols["vol_acero_semi_m3"] - 0.0066) <= 1.0e-9

    tracc = tensiones_cabeza_pilar()
    assert abs(tracc["fy_unif_pa"] - (-10.0e6)) <= 1.0e-3
    assert abs(tracc["pendiente_fy_pa_m"] - (-900.0e6)) <= 1.0e-3
    assert abs(tracc["fx_cortante_pa"] - 1.50e6) <= 1.0e-3
    assert abs(tracc["mz_base_total_nm"] - 135.0e3) <= 1.0e-3

    # Prueba sintética de clasificadores
    muestra_sol = [
        (0.0, -0.175, 0.20, -0.40, 0.40, -0.35, 0.0, 0.0, 0.40),
        (0.0, 0.010, 0.10, -0.25, 0.25, 0.0, 0.020, 0.0, 0.20),
        (0.0, 0.135, 0.05, -0.10, 0.10, 0.020, 0.25, 0.0, 0.10),
    ]
    cls_sol = clasificar_solidos(muestra_sol)
    assert cls_sol[GRUPO_PEDESTAL] == [0]
    assert cls_sol[GRUPO_PLACA] == [1]
    assert cls_sol[GRUPO_PILAR] == [2]

    muestra_conf = [
        (0.0, -0.35, 0.20, -0.40, 0.40, -0.35, -0.35, 0.0, 0.40),
        (0.0, 0.25, 0.05, -0.10, 0.10, 0.25, 0.25, 0.0, 0.10),
        (0.0, 0.0, 0.0, -0.40, 0.40, -0.35, 0.0, 0.0, 0.0),
        (0.0, 0.0, 0.10, -0.25, 0.25, 0.0, 0.0, 0.0, 0.20),
    ]
    cls_conf = clasificar_caras_conforme(muestra_conf)
    assert cls_conf[GRUPO_BASE_PEDESTAL] == [0]
    assert cls_conf[GRUPO_CABEZA_PILAR] == [1]
    assert cls_conf[GRUPO_SIMETRIA_Z] == [2]
    assert cls_conf["huella_placa"] == [3]

    muestra_acero = [
        (0.0, 0.0, 0.10, -0.25, 0.25, 0.0, 0.0, 0.0, 0.20),
        (0.0, 0.25, 0.05, -0.10, 0.10, 0.25, 0.25, 0.0, 0.10),
        (0.0, 0.010, 0.0, -0.25, 0.25, 0.0, 0.020, 0.0, 0.0),
    ]
    cls_ac = clasificar_caras_acero(muestra_acero)
    assert cls_ac[GRUPO_CARA_PLACA] == [0]
    assert cls_ac[GRUPO_CABEZA_PILAR] == [1]
    assert cls_ac[GRUPO_SIMETRIA_Z] == [2]

    muestra_ped = [
        (0.0, -0.35, 0.20, -0.40, 0.40, -0.35, -0.35, 0.0, 0.40),
        (0.0, 0.0, 0.10, -0.25, 0.25, 0.0, 0.0, 0.0, 0.20),
        (0.325, 0.0, 0.30, 0.25, 0.40, 0.0, 0.0, 0.0, 0.40),
        (0.0, -0.175, 0.0, -0.40, 0.40, -0.35, 0.0, 0.0, 0.0),
    ]
    cls_ped = clasificar_caras_pedestal(muestra_ped)
    assert cls_ped[GRUPO_BASE_PEDESTAL] == [0]
    assert cls_ped[GRUPO_CARA_PEDESTAL] == [1, 2]
    assert cls_ped["huella_placa"] == [1]
    assert cls_ped[GRUPO_SIMETRIA_Z] == [3]

    return {
        "volumenes": vols,
        "tracciones": tracc,
        "clasificadores_ok": True,
    }


def imprimir_verificacion(datos: Dict[str, object]) -> None:
    """Imprime un resumen legible de la verificación geométrica."""
    vols = datos["volumenes"]      # type: ignore
    tracc = datos["tracciones"]    # type: ignore
    sep = "-" * 78
    print(sep)
    print("  Práctica 12 (3D): verificación geométrica — placa de anclaje sobre pedestal")
    print(sep)
    print(
        "  Pedestal  : x en [{:.2f}, {:.2f}], y en [{:.2f}, {:.2f}], z en [0.00, {:.2f}] m "
        "(completo {:.2f} x {:.2f} x {:.2f} m)".format(
            X_PED_MIN, X_PED_MAX, Y_PED_MIN, Y_INTERFAZ, Z_PED_MAX, B_PED, L_PED, H_PED
        )
    )
    print(
        "  Placa S275: x en [{:.2f}, {:.2f}], y en [0.00, {:.3f}], z en [0.00, {:.2f}] m "
        "(completa {:.2f} x {:.2f} m, t_p = {:.1f} mm)".format(
            X_PLACA_MIN, X_PLACA_MAX, Y_PLACA_SUP, Z_PLACA_MAX, B_PLACA, L_PLACA, T_PLACA * 1.0e3
        )
    )
    print(
        "  Pilar S275: x en [{:.2f}, {:.2f}], y en [{:.3f}, {:.2f}], z en [0.00, {:.2f}] m "
        "(sección completa {:.2f} x {:.2f} m)".format(
            X_PILAR_MIN, X_PILAR_MAX, Y_PLACA_SUP, Y_PILAR_SUP, Z_PILAR_MAX, B_PILAR, L_PILAR
        )
    )
    print(
        "  Pernos M24: 2 en semimodelo (4 totales), x = {:+.2f} / {:+.2f} m, z = {:.2f} m, "
        "y en [{:.2f}, {:.3f}] m (L_b = {:.3f} m, A_b = {:.2f} mm2)".format(
            X_PERNO_TRAC, X_PERNO_COMP, Z_PERNO, Y_PERNO_INF, Y_PERNO_SUP,
            L_PERNO, AREA_PERNO * 1.0e6
        )
    )
    print("")
    print("  Volúmenes exactos del semimodelo (z en [0, 0.40] m):")
    print("    Pedestal hormigón : {:10.6f} m3 (completo: {:.6f} m3)".format(
        vols["vol_pedestal_semi_m3"], vols["vol_pedestal_completo_m3"]
    ))
    print("    Placa metálica    : {:10.6f} m3 (completa: {:.6f} m3)".format(
        vols["vol_placa_semi_m3"], vols["vol_placa_completo_m3"]
    ))
    print("    Muñón de pilar    : {:10.6f} m3 (completo: {:.6f} m3)".format(
        vols["vol_pilar_semi_m3"], vols["vol_pilar_completo_m3"]
    ))
    print("")
    print("  Tracciones sobre cabeza_pilar (y = 0.25 m):")
    print("    fy(x) = {:.2f} MPa + ({:.1f} MPa/m) * x  ->  [{:+.1f}, {:+.1f}] MPa".format(
        tracc["fy_unif_pa"] / 1.0e6,
        tracc["pendiente_fy_pa_m"] / 1.0e6,
        tracc["fy_borde_comp_pa"] / 1.0e6,
        tracc["fy_borde_trac_pa"] / 1.0e6,
    ))
    print("    fx    = {:+.2f} MPa (V_x = {:.1f} kN total; M_base(y=0) = {:.1f} kN*m)".format(
        tracc["fx_cortante_pa"] / 1.0e6,
        VX_TOTAL / 1.0e3,
        tracc["mz_base_total_nm"] / 1.0e3,
    ))
    print("")
    print("  Clasificadores geométricos 3D (conforme, acero y pedestal): verificados.")
    print(sep)


# ---------------------------------------------------------------------------
# Utilidades GEOM / SMESH (ejecutadas dentro de Salome-Meca v2023)
# ---------------------------------------------------------------------------
def _crear_cara_rect_y(geompy, x0: float, x1: float, y_val: float, z0: float, z1: float):
    """Construye una cara rectangular planar en y = y_val."""
    v0 = geompy.MakeVertex(x0, y_val, z0)
    v1 = geompy.MakeVertex(x1, y_val, z0)
    v2 = geompy.MakeVertex(x1, y_val, z1)
    v3 = geompy.MakeVertex(x0, y_val, z1)
    wire = geompy.MakeWire([
        geompy.MakeEdge(v0, v1),
        geompy.MakeEdge(v1, v2),
        geompy.MakeEdge(v2, v3),
        geompy.MakeEdge(v3, v0),
    ])
    return geompy.MakeFace(wire, True)


def _cajas_y_cdg_subshapes(geompy, subshapes) -> List[Tuple[float, float, float, float, float, float, float, float, float]]:
    """Calcula (xc, yc, zc, x0, x1, y0, y1, z0, z1) para una lista de sub-shapes."""
    datos = []
    for shp in subshapes:
        xc, yc, zc = geompy.PointCoordinates(geompy.MakeCDG(shp))
        x0, x1, y0, y1, z0, z1 = geompy.BoundingBox(shp)
        datos.append((xc, yc, zc, x0, x1, y0, y1, z0, z1))
    return datos


def _buscar_vertice(geompy, shape, x_obj: float, y_obj: float, z_obj: float, etiqueta: str):
    """Localiza determinísticamente un vértice por sus coordenadas (x, y, z)."""
    for vtx in geompy.SubShapeAllSortedCentres(shape, geompy.ShapeType["VERTEX"]):
        vx, vy, vz = geompy.PointCoordinates(vtx)
        if (
            abs(vx - x_obj) <= TOL_GEOM
            and abs(vy - y_obj) <= TOL_GEOM
            and abs(vz - z_obj) <= TOL_GEOM
        ):
            return vtx
    raise RuntimeError(
        "No se localizó el vértice '{}' en ({:.4f}, {:.4f}, {:.4f}).".format(
            etiqueta, x_obj, y_obj, z_obj
        )
    )


def _crear_grupo_vertice(geompy, shape, vtx):
    """Crea un grupo GEOM de un único vértice en ``shape``."""
    grp = geompy.CreateGroup(shape, geompy.ShapeType["VERTEX"])
    geompy.AddObject(grp, geompy.GetSubShapeID(shape, vtx))
    return grp


def _crear_grupo_subshapes(geompy, shape, shape_type, lista_subshapes, indices: Sequence[int]):
    """Crea un grupo GEOM reuniendo los sub-shapes seleccionados."""
    grp = geompy.CreateGroup(shape, shape_type)
    geompy.UnionList(grp, [lista_subshapes[i] for i in indices])
    return grp


def _obtener_nodo_de_grupo(mesh, nombre_grupo: str, coord_esperada: Tuple[float, float, float]) -> int:
    """Obtiene el ID de nodo único de un grupo SMESH verificando sus coordenadas."""
    for grp in mesh.GetGroups():
        if grp.GetName() == nombre_grupo:
            ids = grp.GetIDs()
            if len(ids) != 1:
                raise RuntimeError(
                    "El grupo de nodo '{}' contiene {} nodos (se esperaba 1).".format(
                        nombre_grupo, len(ids)
                    )
                )
            nid = ids[0]
            nx, ny, nz = mesh.GetNodeXYZ(nid)
            ex, ey, ez = coord_esperada
            dist = math.sqrt((nx - ex) ** 2 + (ny - ey) ** 2 + (nz - ez) ** 2)
            if dist > 1.0e-4:
                raise RuntimeError(
                    "El nodo de '{}' está en ({:.5f}, {:.5f}, {:.5f}), "
                    "lejos de ({:.5f}, {:.5f}, {:.5f}).".format(
                        nombre_grupo, nx, ny, nz, ex, ey, ez
                    )
                )
            return nid
    raise RuntimeError("No se encontró el grupo SMESH '{}'.".format(nombre_grupo))


def _construir_malla_conforme(geompy, smesh, smeshBuilder, SMESH, carpeta_med: Path) -> Path:
    """Genera Mesh1_anclaje_conforme.med (pedestal + placa + pilar conformes)."""
    ped_box = geompy.MakeBoxTwoPnt(
        geompy.MakeVertex(X_PED_MIN, Y_PED_MIN, Z_SIM),
        geompy.MakeVertex(X_PED_MAX, Y_INTERFAZ, Z_PED_MAX),
    )
    pla_box = geompy.MakeBoxTwoPnt(
        geompy.MakeVertex(X_PLACA_MIN, Y_INTERFAZ, Z_SIM),
        geompy.MakeVertex(X_PLACA_MAX, Y_PLACA_SUP, Z_PLACA_MAX),
    )
    pil_box = geompy.MakeBoxTwoPnt(
        geompy.MakeVertex(X_PILAR_MIN, Y_PLACA_SUP, Z_SIM),
        geompy.MakeVertex(X_PILAR_MAX, Y_PILAR_SUP, Z_PILAR_MAX),
    )
    # Cara auxiliar coplanar en y = 0.25 para garantizar vértice en (0, 0.25, 0)
    f_cab = _crear_cara_rect_y(geompy, 0.0, X_PILAR_MAX, Y_PILAR_SUP, Z_SIM, Z_PILAR_MAX)

    dominio = geompy.MakePartition(
        [ped_box, pla_box, pil_box],
        [pla_box, pil_box, f_cab],
        [],
        [],
        geompy.ShapeType["SOLID"],
    )

    solidos = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["SOLID"])
    if len(solidos) != 3:
        raise RuntimeError(
            "La partición conforme devolvió {} sólidos (se esperaban 3).".format(len(solidos))
        )
    cls_sol = clasificar_solidos(_cajas_y_cdg_subshapes(geompy, solidos))
    for clave in (GRUPO_PEDESTAL, GRUPO_PLACA, GRUPO_PILAR):
        if len(cls_sol[clave]) != 1:
            raise RuntimeError(
                "Identificación ambigua del sólido '{}' en malla conforme.".format(clave)
            )
    sol_ped = solidos[cls_sol[GRUPO_PEDESTAL][0]]
    sol_pla = solidos[cls_sol[GRUPO_PLACA][0]]
    sol_pil = solidos[cls_sol[GRUPO_PILAR][0]]

    caras = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["FACE"])
    cls_caras = clasificar_caras_conforme(_cajas_y_cdg_subshapes(geompy, caras))
    for clave in (GRUPO_BASE_PEDESTAL, GRUPO_CABEZA_PILAR, GRUPO_SIMETRIA_Z, "huella_placa"):
        if not cls_caras[clave]:
            raise RuntimeError(
                "El grupo de caras '{}' resultó vacío en malla conforme.".format(clave)
            )

    grp_base = _crear_grupo_subshapes(
        geompy, dominio, geompy.ShapeType["FACE"], caras, cls_caras[GRUPO_BASE_PEDESTAL]
    )
    grp_cab = _crear_grupo_subshapes(
        geompy, dominio, geompy.ShapeType["FACE"], caras, cls_caras[GRUPO_CABEZA_PILAR]
    )
    grp_sim = _crear_grupo_subshapes(
        geompy, dominio, geompy.ShapeType["FACE"], caras, cls_caras[GRUPO_SIMETRIA_Z]
    )
    grp_huella = _crear_grupo_subshapes(
        geompy, dominio, geompy.ShapeType["FACE"], caras, cls_caras["huella_placa"]
    )

    v_borde_trac = _buscar_vertice(geompy, dominio, X_PLACA_MIN, Y_INTERFAZ, Z_SIM, GRUPO_BORDE_TRAC)
    v_borde_comp = _buscar_vertice(geompy, dominio, X_PLACA_MAX, Y_INTERFAZ, Z_SIM, GRUPO_BORDE_COMP)
    v_cab_centro = _buscar_vertice(geompy, dominio, 0.0, Y_PILAR_SUP, Z_SIM, GRUPO_CABEZA_CENTRO)

    grp_v_trac = _crear_grupo_vertice(geompy, dominio, v_borde_trac)
    grp_v_comp = _crear_grupo_vertice(geompy, dominio, v_borde_comp)
    grp_v_cab = _crear_grupo_vertice(geompy, dominio, v_cab_centro)

    mesh = smesh.Mesh(dominio, "Mesh1_anclaje_conforme")
    algo = mesh.Tetrahedron(algo=smeshBuilder.NETGEN_1D2D3D)
    p_glob = algo.Parameters()
    p_glob.SetMaxSize(TAM_PED_MAX)
    p_glob.SetMinSize(TAM_PED_MIN)
    p_glob.SetSecondOrder(0)
    p_glob.SetOptimize(1)
    p_glob.SetFineness(2)

    sub_pla = mesh.Tetrahedron(algo=smeshBuilder.NETGEN_1D2D3D, geom=sol_pla)
    p_pla = sub_pla.Parameters()
    p_pla.SetMaxSize(TAM_PLACA_MAX)
    p_pla.SetMinSize(TAM_PLACA_MIN)
    p_pla.SetSecondOrder(0)
    p_pla.SetOptimize(1)

    sub_pil = mesh.Tetrahedron(algo=smeshBuilder.NETGEN_1D2D3D, geom=sol_pil)
    p_pil = sub_pil.Parameters()
    p_pil.SetMaxSize(TAM_PILAR_MAX)
    p_pil.SetMinSize(TAM_PILAR_MIN)
    p_pil.SetSecondOrder(0)
    p_pil.SetOptimize(1)

    sub_hue = mesh.Triangle(algo=smeshBuilder.NETGEN_1D2D, geom=grp_huella)
    p_hue = sub_hue.Parameters()
    p_hue.SetMaxSize(TAM_HUELLA_MAX)
    p_hue.SetMinSize(TAM_PLACA_MIN)

    if not mesh.Compute():
        raise RuntimeError("NETGEN_1D2D3D no pudo generar Mesh1_anclaje_conforme.")

    mesh.GroupOnGeom(sol_ped, GRUPO_PEDESTAL, SMESH.VOLUME)
    mesh.GroupOnGeom(sol_pla, GRUPO_PLACA, SMESH.VOLUME)
    mesh.GroupOnGeom(sol_pil, GRUPO_PILAR, SMESH.VOLUME)
    mesh.GroupOnGeom(grp_base, GRUPO_BASE_PEDESTAL, SMESH.FACE)
    mesh.GroupOnGeom(grp_base, GRUPO_BASE_PEDESTAL_NO, SMESH.NODE)
    mesh.GroupOnGeom(grp_cab, GRUPO_CABEZA_PILAR, SMESH.FACE)
    mesh.GroupOnGeom(grp_sim, GRUPO_SIMETRIA_Z, SMESH.FACE)
    mesh.GroupOnGeom(grp_v_trac, GRUPO_BORDE_TRAC, SMESH.NODE)
    mesh.GroupOnGeom(grp_v_comp, GRUPO_BORDE_COMP, SMESH.NODE)
    mesh.GroupOnGeom(grp_v_cab, GRUPO_CABEZA_CENTRO, SMESH.NODE)

    ruta = carpeta_med / FICHERO_MED_CONFORME
    mesh.ExportMED(str(ruta))
    print(
        "Malla conforme: {} nodos, {} tetraedros -> {}".format(
            mesh.NbNodes(), mesh.NbTetras(), ruta
        )
    )
    return ruta


def _construir_malla_contacto(geompy, smesh, smeshBuilder, SMESH, carpeta_med: Path) -> Path:
    """Genera Mesh1_anclaje_contacto.med (acero + pedestal separados + pernos SEG2)."""
    # 1. Conjunto de acero: placa + pilar particionados entre sí, con parches
    #    coplanares en y = 0.020 (vértices exactos de los dos pernos) y en y = 0.25
    pla_box = geompy.MakeBoxTwoPnt(
        geompy.MakeVertex(X_PLACA_MIN, Y_INTERFAZ, Z_SIM),
        geompy.MakeVertex(X_PLACA_MAX, Y_PLACA_SUP, Z_PLACA_MAX),
    )
    pil_box = geompy.MakeBoxTwoPnt(
        geompy.MakeVertex(X_PILAR_MIN, Y_PLACA_SUP, Z_SIM),
        geompy.MakeVertex(X_PILAR_MAX, Y_PILAR_SUP, Z_PILAR_MAX),
    )
    f_perno_trac = _crear_cara_rect_y(
        geompy, X_PLACA_MIN, X_PERNO_TRAC, Y_PLACA_SUP, Z_PERNO, Z_PLACA_MAX
    )
    f_perno_comp = _crear_cara_rect_y(
        geompy, X_PERNO_COMP, X_PLACA_MAX, Y_PLACA_SUP, Z_PERNO, Z_PLACA_MAX
    )
    f_cab = _crear_cara_rect_y(geompy, 0.0, X_PILAR_MAX, Y_PILAR_SUP, Z_SIM, Z_PILAR_MAX)

    acero = geompy.MakePartition(
        [pla_box, pil_box],
        [pil_box, f_perno_trac, f_perno_comp, f_cab],
        [],
        [],
        geompy.ShapeType["SOLID"],
    )
    sol_acero = geompy.SubShapeAllSortedCentres(acero, geompy.ShapeType["SOLID"])
    if len(sol_acero) != 2:
        raise RuntimeError(
            "La partición del conjunto de acero devolvió {} sólidos (se esperaban 2).".format(
                len(sol_acero)
            )
        )
    cls_ac_sol = clasificar_solidos(_cajas_y_cdg_subshapes(geompy, sol_acero))
    sol_pla = sol_acero[cls_ac_sol[GRUPO_PLACA][0]]
    sol_pil = sol_acero[cls_ac_sol[GRUPO_PILAR][0]]

    caras_ac = geompy.SubShapeAllSortedCentres(acero, geompy.ShapeType["FACE"])
    cls_caras_ac = clasificar_caras_acero(_cajas_y_cdg_subshapes(geompy, caras_ac))
    for clave in (GRUPO_CARA_PLACA, GRUPO_CABEZA_PILAR, GRUPO_SIMETRIA_Z):
        if not cls_caras_ac[clave]:
            raise RuntimeError("Grupo '{}' vacío en conjunto de acero.".format(clave))

    grp_cara_pla = _crear_grupo_subshapes(
        geompy, acero, geompy.ShapeType["FACE"], caras_ac, cls_caras_ac[GRUPO_CARA_PLACA]
    )
    grp_cab_pil = _crear_grupo_subshapes(
        geompy, acero, geompy.ShapeType["FACE"], caras_ac, cls_caras_ac[GRUPO_CABEZA_PILAR]
    )
    grp_sim_ac = _crear_grupo_subshapes(
        geompy, acero, geompy.ShapeType["FACE"], caras_ac, cls_caras_ac[GRUPO_SIMETRIA_Z]
    )

    # Arista inferior de placa en el plano de simetría (y = 0, z = 0) para SANS_GROUP_NO_FR
    aristas_ac = geompy.SubShapeAllSortedCentres(acero, geompy.ShapeType["EDGE"])
    idx_arista_sim = []
    for i, (_xc, _yc, _zc, _x0, _x1, y0, y1, z0, z1) in enumerate(
        _cajas_y_cdg_subshapes(geompy, aristas_ac)
    ):
        if (
            abs(y0 - Y_INTERFAZ) <= TOL_GEOM
            and abs(y1 - Y_INTERFAZ) <= TOL_GEOM
            and abs(z0 - Z_SIM) <= TOL_GEOM
            and abs(z1 - Z_SIM) <= TOL_GEOM
        ):
            idx_arista_sim.append(i)
    if not idx_arista_sim:
        raise RuntimeError("No se localizó la arista simétrica inferior de la placa (y=0, z=0).")
    grp_arista_sim = _crear_grupo_subshapes(
        geompy, acero, geompy.ShapeType["EDGE"], aristas_ac, idx_arista_sim
    )

    v_borde_trac = _buscar_vertice(geompy, acero, X_PLACA_MIN, Y_INTERFAZ, Z_SIM, GRUPO_BORDE_TRAC)
    v_borde_comp = _buscar_vertice(geompy, acero, X_PLACA_MAX, Y_INTERFAZ, Z_SIM, GRUPO_BORDE_COMP)
    v_cab_centro = _buscar_vertice(geompy, acero, 0.0, Y_PILAR_SUP, Z_SIM, GRUPO_CABEZA_CENTRO)
    v_perno_trac = _buscar_vertice(
        geompy, acero, X_PERNO_TRAC, Y_PERNO_SUP, Z_PERNO, GRUPO_PERNO_TRAC_TOP
    )
    v_perno_comp = _buscar_vertice(
        geompy, acero, X_PERNO_COMP, Y_PERNO_SUP, Z_PERNO, GRUPO_PERNO_COMP_TOP
    )

    mesh_acero = smesh.Mesh(acero, "Mesh_acero")
    algo_ac = mesh_acero.Tetrahedron(algo=smeshBuilder.NETGEN_1D2D3D)
    p_ac = algo_ac.Parameters()
    p_ac.SetMaxSize(TAM_PILAR_MAX)
    p_ac.SetMinSize(TAM_PLACA_MIN)
    p_ac.SetSecondOrder(0)
    p_ac.SetOptimize(1)
    p_ac.SetFineness(2)

    sub_pla = mesh_acero.Tetrahedron(algo=smeshBuilder.NETGEN_1D2D3D, geom=sol_pla)
    p_pla = sub_pla.Parameters()
    p_pla.SetMaxSize(TAM_PLACA_MAX)
    p_pla.SetMinSize(TAM_PLACA_MIN)
    p_pla.SetSecondOrder(0)
    p_pla.SetOptimize(1)

    if not mesh_acero.Compute():
        raise RuntimeError("NETGEN_1D2D3D no pudo generar la malla del conjunto de acero.")

    mesh_acero.GroupOnGeom(sol_pla, GRUPO_PLACA, SMESH.VOLUME)
    mesh_acero.GroupOnGeom(sol_pil, GRUPO_PILAR, SMESH.VOLUME)
    mesh_acero.GroupOnGeom(grp_cara_pla, GRUPO_CARA_PLACA, SMESH.FACE)
    mesh_acero.GroupOnGeom(grp_cab_pil, GRUPO_CABEZA_PILAR, SMESH.FACE)
    mesh_acero.GroupOnGeom(grp_sim_ac, GRUPO_SIMETRIA_Z, SMESH.FACE)
    mesh_acero.GroupOnGeom(grp_arista_sim, GRUPO_ARISTA_SIM_PLACA, SMESH.NODE)
    mesh_acero.GroupOnGeom(
        _crear_grupo_vertice(geompy, acero, v_borde_trac), GRUPO_BORDE_TRAC, SMESH.NODE
    )
    mesh_acero.GroupOnGeom(
        _crear_grupo_vertice(geompy, acero, v_borde_comp), GRUPO_BORDE_COMP, SMESH.NODE
    )
    mesh_acero.GroupOnGeom(
        _crear_grupo_vertice(geompy, acero, v_cab_centro), GRUPO_CABEZA_CENTRO, SMESH.NODE
    )
    mesh_acero.GroupOnGeom(
        _crear_grupo_vertice(geompy, acero, v_perno_trac), GRUPO_PERNO_TRAC_TOP, SMESH.NODE
    )
    mesh_acero.GroupOnGeom(
        _crear_grupo_vertice(geompy, acero, v_perno_comp), GRUPO_PERNO_COMP_TOP, SMESH.NODE
    )

    # 2. Pedestal de hormigón independiente (sin partición con acero en y = 0)
    ped_box = geompy.MakeBoxTwoPnt(
        geompy.MakeVertex(X_PED_MIN, Y_PED_MIN, Z_SIM),
        geompy.MakeVertex(X_PED_MAX, Y_INTERFAZ, Z_PED_MAX),
    )
    f_huella = _crear_cara_rect_y(
        geompy, X_PLACA_MIN, X_PLACA_MAX, Y_INTERFAZ, Z_SIM, Z_PLACA_MAX
    )
    pedestal = geompy.MakePartition(
        [ped_box], [f_huella], [], [], geompy.ShapeType["SOLID"]
    )
    sol_ped_lista = geompy.SubShapeAllSortedCentres(pedestal, geompy.ShapeType["SOLID"])
    if len(sol_ped_lista) != 1:
        raise RuntimeError("El pedestal independiente debe tener exactamente 1 sólido.")
    sol_ped = sol_ped_lista[0]

    caras_ped = geompy.SubShapeAllSortedCentres(pedestal, geompy.ShapeType["FACE"])
    cls_caras_ped = clasificar_caras_pedestal(_cajas_y_cdg_subshapes(geompy, caras_ped))
    for clave in (GRUPO_BASE_PEDESTAL, GRUPO_CARA_PEDESTAL, GRUPO_SIMETRIA_Z, "huella_placa"):
        if not cls_caras_ped[clave]:
            raise RuntimeError("Grupo '{}' vacío en pedestal independiente.".format(clave))

    grp_base_ped = _crear_grupo_subshapes(
        geompy, pedestal, geompy.ShapeType["FACE"], caras_ped, cls_caras_ped[GRUPO_BASE_PEDESTAL]
    )
    grp_cara_ped = _crear_grupo_subshapes(
        geompy, pedestal, geompy.ShapeType["FACE"], caras_ped, cls_caras_ped[GRUPO_CARA_PEDESTAL]
    )
    grp_sim_ped = _crear_grupo_subshapes(
        geompy, pedestal, geompy.ShapeType["FACE"], caras_ped, cls_caras_ped[GRUPO_SIMETRIA_Z]
    )
    grp_huella_ped = _crear_grupo_subshapes(
        geompy, pedestal, geompy.ShapeType["FACE"], caras_ped, cls_caras_ped["huella_placa"]
    )

    mesh_ped = smesh.Mesh(pedestal, "Mesh_pedestal")
    algo_ped = mesh_ped.Tetrahedron(algo=smeshBuilder.NETGEN_1D2D3D)
    p_ped = algo_ped.Parameters()
    p_ped.SetMaxSize(TAM_PED_MAX)
    p_ped.SetMinSize(TAM_PED_MIN)
    p_ped.SetSecondOrder(0)
    p_ped.SetOptimize(1)
    p_ped.SetFineness(2)

    sub_hue_ped = mesh_ped.Triangle(algo=smeshBuilder.NETGEN_1D2D, geom=grp_huella_ped)
    p_hp = sub_hue_ped.Parameters()
    p_hp.SetMaxSize(TAM_HUELLA_MAX)
    p_hp.SetMinSize(TAM_PED_MIN)

    if not mesh_ped.Compute():
        raise RuntimeError("NETGEN_1D2D3D no pudo generar la malla del pedestal.")

    mesh_ped.GroupOnGeom(sol_ped, GRUPO_PEDESTAL, SMESH.VOLUME)
    mesh_ped.GroupOnGeom(grp_base_ped, GRUPO_BASE_PEDESTAL, SMESH.FACE)
    mesh_ped.GroupOnGeom(grp_base_ped, GRUPO_BASE_PEDESTAL_NO, SMESH.NODE)
    mesh_ped.GroupOnGeom(grp_cara_ped, GRUPO_CARA_PEDESTAL, SMESH.FACE)
    mesh_ped.GroupOnGeom(grp_sim_ped, GRUPO_SIMETRIA_Z, SMESH.FACE)

    # 3. Malla compuesta SIN fusionar nodos en y = 0 (mergeNodesAndElements=False),
    #    unificando el grupo de simetría simetria_z (uniteIdenticalGroups=True)
    mesh_contacto = smesh.Concatenate(
        [mesh_acero.GetMesh(), mesh_ped.GetMesh()],
        True,
        False,
        1.0e-5,
        False,
        "Mesh1_anclaje_contacto",
    )

    # 4. Pernos de anclaje 1D SEG2 BARRE unidos al nodo superior exacto de placa
    nid_trac_top = _obtener_nodo_de_grupo(
        mesh_contacto, GRUPO_PERNO_TRAC_TOP, (X_PERNO_TRAC, Y_PERNO_SUP, Z_PERNO)
    )
    nid_comp_top = _obtener_nodo_de_grupo(
        mesh_contacto, GRUPO_PERNO_COMP_TOP, (X_PERNO_COMP, Y_PERNO_SUP, Z_PERNO)
    )
    nid_trac_bot = mesh_contacto.AddNode(X_PERNO_TRAC, Y_PERNO_INF, Z_PERNO)
    nid_comp_bot = mesh_contacto.AddNode(X_PERNO_COMP, Y_PERNO_INF, Z_PERNO)

    eid_trac = mesh_contacto.AddEdge([nid_trac_top, nid_trac_bot])
    eid_comp = mesh_contacto.AddEdge([nid_comp_top, nid_comp_bot])

    grp_pernos = mesh_contacto.CreateEmptyGroup(SMESH.EDGE, GRUPO_PERNOS)
    grp_pernos.Add([eid_trac, eid_comp])

    grp_perno_trac = mesh_contacto.CreateEmptyGroup(SMESH.EDGE, GRUPO_PERNO_TRAC)
    grp_perno_trac.Add([eid_trac])

    grp_perno_comp = mesh_contacto.CreateEmptyGroup(SMESH.EDGE, GRUPO_PERNO_COMP)
    grp_perno_comp.Add([eid_comp])

    grp_base_pernos = mesh_contacto.CreateEmptyGroup(SMESH.NODE, GRUPO_BASE_PERNOS)
    grp_base_pernos.Add([nid_trac_bot, nid_comp_bot])

    ruta = carpeta_med / FICHERO_MED_CONTACTO
    mesh_contacto.ExportMED(str(ruta))
    print(
        "Malla contacto: {} nodos, {} tetraedros, {} pernos SEG2 -> {}".format(
            mesh_contacto.NbNodes(), mesh_contacto.NbTetras(), len(grp_pernos.GetIDs()), ruta
        )
    )
    return ruta


def ejecutar_salome(out_dir: Optional[str] = None) -> None:
    """Construye y exporta ambas mallas MED 3D dentro de Salome-Meca v2023."""
    verificar_geometria()

    import salome

    salome.salome_init()
    import GEOM  # noqa: F401
    import SMESH
    from salome.geom import geomBuilder
    from salome.smesh import smeshBuilder

    geompy = geomBuilder.New()
    smesh = smeshBuilder.New()

    destino_str = out_dir or os.environ.get("SALOME_OUT_DIR")
    if destino_str:
        carpeta_med = Path(destino_str).resolve()
    else:
        carpeta_med = Path(__file__).resolve().parent / "med"
    carpeta_med.mkdir(parents=True, exist_ok=True)

    _construir_malla_conforme(geompy, smesh, smeshBuilder, SMESH, carpeta_med)
    _construir_malla_contacto(geompy, smesh, smeshBuilder, SMESH, carpeta_med)


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Geometría y mallas 3D de la Práctica 12 (placa de anclaje sobre pedestal). "
            "Use --verificar-geometria para validar cotas, volúmenes y clasificadores "
            "en Python puro sin Salome-Meca."
        )
    )
    parser.add_argument(
        "--verificar-geometria",
        action="store_true",
        help="valida cotas, volúmenes, pernos y clasificadores sin Salome-Meca",
    )
    parser.add_argument(
        "--out-dir",
        default=None,
        help="directorio de salida para los ficheros .med (alternativa a SALOME_OUT_DIR)",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args, _desconocidos = _parser().parse_known_args(argv)
    if args.verificar_geometria:
        datos = verificar_geometria()
        imprimir_verificacion(datos)
        return 0
    ejecutar_salome(out_dir=args.out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
