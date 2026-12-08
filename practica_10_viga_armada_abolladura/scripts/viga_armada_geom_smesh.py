#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Geometría GEOM y malla SMESH 3D de láminas (DKT) de la Práctica 10.

Construye dos mallas 3D conformes de elementos cuadrangulares planos (QUAD4)
para una viga armada metálica soldada de alma esbelta (acero S355) de luz
L = 6,0 m, canto de alma h_w = 1,20 m (t_w = 6 mm, h_w/t_w = 200) y alas de
ancho b_f = 0,30 m (t_f = 20 mm):

1. ``Mesh1_viga_sin_rig.med``: rigidizadores transversales (t_s = 12 mm) solo
   en apoyos y sección de carga (x = 0,0; 3,0; 6,0 m -> dos paneles de alma
   de longitud a = 3,0 m, relación de aspecto alpha = a/h_w = 2,50).
2. ``Mesh1_viga_con_rig.med``: rigidizadores transversales en x = 0,0; 1,5;
   3,0; 4,5; 6,0 m (cuatro paneles de alma de longitud a = 1,5 m, relación de
   aspecto alpha = a/h_w = 1,25).

Conformidad total en todas las líneas de soldadura:
- Se crean planos rectangulares para el alma (z = 0), ala superior (y = +0,60),
  ala inferior (y = -0,60) y rigidizadores transversales (x = x_i).
- ``geompy.MakePartition(..., ShapeType["FACE"])`` particiona todas las caras
  simultáneamente para compartir exactamente aristas y nodos en cada unión
  alma-ala, alma-rigidizador y ala-rigidizador.
- Cada subcara resultante es un rectángulo alineado con los ejes XYZ, mallado
  de forma estructurada con ``Quadrangle`` (100 % QUAD4, relación de aspecto
  máxima 1,25) y discretización 1D controlada en aristas X, Y y Z.

Grupos exportados a ambos ficheros MED (idéntica interfaz para .comm):
- Caras (SMESH.FACE): ``alma``, ``alas``, ``ala_sup``, ``ala_inf``,
  ``rigidizadores``.
- Aristas (SMESH.EDGE): ``apoyo_izq`` (x = 0, y = -0,60), ``apoyo_der``
  (x = 6,0, y = -0,60), ``borde_sup_extremos`` (x = 0 y x = 6,0 en y = +0,60),
  ``linea_carga_sup`` (x = 3,0, y = +0,60).
- Nodos (SMESH.NODE): ``centro_inf`` en (3,0; -0,60; 0,0), ``centro_alma`` en
  (3,0; 0,0; 0,0) y ``nodo_alma_ctrl`` en el centro del panel crítico de alma
  ((1,50; 0,0; 0,0) sin rigidizadores intermedios; (2,25; 0,0; 0,0) con
  rigidizadores intermedios).

Ejecución:
- En Salome-Meca (modo texto, Python 3.6.5):
  ``salome -t viga_armada_geom_smesh.py``
  o especificando directorio de salida con ``--out-dir <ruta>`` o variable de
  entorno ``SALOME_OUT_DIR``.
- Verificación geométrica en Python puro (sin Salome-Meca):
  ``python3 viga_armada_geom_smesh.py --verificar-geometria``
"""

import argparse
import math
import os
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Parámetros geométricos y físicos SI
# ---------------------------------------------------------------------------
L_VIGA = 6.0              # luz entre apoyos [m]
H_ALMA = 1.20             # altura entre planos medios de alas [m]
Y_ALA_INF = -0.60         # cota plano medio ala inferior [m]
Y_ALA_SUP = 0.60          # cota plano medio ala superior [m]
B_ALA = 0.30              # ancho total de alas y rigidizadores [m]
Z_ALA_MIN = -0.15         # borde lateral negativo [m]
Z_ALA_MAX = 0.15          # borde lateral positivo [m]

T_ALMA = 0.006            # espesor del alma [m] (h_w/t_w = 200)
T_ALA = 0.020             # espesor de las alas [m]
T_RIG = 0.012             # espesor de rigidizadores transversales [m]

RHO_ACERO = 7850.0        # densidad del acero S355 [kg/m3]
TOL_GEOM = 1.0e-5         # tolerancia geométrica [m]

# Posiciones X de rigidizadores en las dos configuraciones
X_RIG_SIN_INTERMEDIOS = (0.0, 3.0, 6.0)
X_RIG_CON_INTERMEDIOS = (0.0, 1.5, 3.0, 4.5, 6.0)

# Parámetros de discretización estructurada QUAD4
# Panel base de 1,5 m -> 16 divisiones (dx = 0,09375 m)
# Panel largo de 3,0 m -> 32 divisiones (dx = 0,09375 m)
# Altura del alma 1,20 m -> 16 divisiones (dy = 0,075 m)
# Semiancho de ala 0,15 m -> 2 divisiones (dz = 0,075 m)
N_DIV_X_PANEL_CORTO = 16
N_DIV_X_PANEL_LARGO = 32
N_DIV_Y_ALMA = 16
N_DIV_Z_SEMI_ALA = 2

# Nombres exactos de grupos consumidos por los ficheros .comm
GRUPO_ALMA = "alma"
GRUPO_ALAS = "alas"
GRUPO_ALA_SUP = "ala_sup"
GRUPO_ALA_INF = "ala_inf"
GRUPO_RIGIDIZADORES = "rigidizadores"

GRUPO_APOYO_IZQ = "apoyo_izq"
GRUPO_APOYO_DER = "apoyo_der"
GRUPO_BORDE_SUP_EXTREMOS = "borde_sup_extremos"
GRUPO_LINEA_CARGA_SUP = "linea_carga_sup"

GRUPO_CENTRO_INF = "centro_inf"
GRUPO_CENTRO_ALMA = "centro_alma"
GRUPO_NODO_ALMA_CTRL = "nodo_alma_ctrl"

FICHERO_MED_SIN_RIG = "Mesh1_viga_sin_rig.med"
FICHERO_MED_CON_RIG = "Mesh1_viga_con_rig.med"


# ---------------------------------------------------------------------------
# Funciones matemáticas y de clasificación puras (sin Salome-Meca)
# ---------------------------------------------------------------------------
def clasificar_caras_viga(
    cajas_y_cdg: Sequence[Tuple[float, float, float, float, float, float, float, float, float]],
    x_rigidizadores: Sequence[float],
    tol: float = TOL_GEOM,
) -> Dict[str, List[int]]:
    """Clasifica caras planas por su caja envolvente y centroide.

    Cada tupla de entrada tiene el formato:
    ``(xc, yc, zc, x0, x1, y0, y1, z0, z1)``.
    """
    familias = {
        GRUPO_ALMA: [],
        GRUPO_ALAS: [],
        GRUPO_ALA_SUP: [],
        GRUPO_ALA_INF: [],
        GRUPO_RIGIDIZADORES: [],
    }  # type: Dict[str, List[int]]

    for idx, datos in enumerate(cajas_y_cdg):
        xc, yc, zc, x0, x1, y0, y1, z0, z1 = datos
        es_plana_z0 = (abs(z0) <= tol and abs(z1) <= tol and abs(zc) <= tol)
        es_plana_ysup = (
            abs(y0 - Y_ALA_SUP) <= tol
            and abs(y1 - Y_ALA_SUP) <= tol
            and abs(yc - Y_ALA_SUP) <= tol
        )
        es_plana_yinf = (
            abs(y0 - Y_ALA_INF) <= tol
            and abs(y1 - Y_ALA_INF) <= tol
            and abs(yc - Y_ALA_INF) <= tol
        )
        es_rigidizador = False
        for xr in x_rigidizadores:
            if abs(x0 - xr) <= tol and abs(x1 - xr) <= tol and abs(xc - xr) <= tol:
                es_rigidizador = True
                break

        if es_plana_z0:
            familias[GRUPO_ALMA].append(idx)
        elif es_plana_ysup:
            familias[GRUPO_ALAS].append(idx)
            familias[GRUPO_ALA_SUP].append(idx)
        elif es_plana_yinf:
            familias[GRUPO_ALAS].append(idx)
            familias[GRUPO_ALA_INF].append(idx)
        elif es_rigidizador:
            familias[GRUPO_RIGIDIZADORES].append(idx)
        else:
            raise RuntimeError(
                "Cara no clasificada (idx={0}, cdg=({1:.4f}, {2:.4f}, {3:.4f})).".format(
                    idx, xc, yc, zc
                )
            )
    return familias


def clasificar_aristas_viga(
    cajas_aristas: Sequence[Tuple[float, float, float, float, float, float]],
    tol: float = TOL_GEOM,
) -> Dict[str, List[int]]:
    """Clasifica aristas por orientación (X, Y, Z) y grupos de contorno/carga.

    Cada tupla de entrada tiene el formato ``(x0, x1, y0, y1, z0, z1)``.
    """
    grupos = {
        "aristas_x": [],
        "aristas_y": [],
        "aristas_z": [],
        GRUPO_APOYO_IZQ: [],
        GRUPO_APOYO_DER: [],
        GRUPO_BORDE_SUP_EXTREMOS: [],
        GRUPO_LINEA_CARGA_SUP: [],
    }  # type: Dict[str, List[int]]

    x_centro = 0.5 * L_VIGA
    for idx, caja in enumerate(cajas_aristas):
        x0, x1, y0, y1, z0, z1 = caja
        dx = x1 - x0
        dy = y1 - y0
        dz = z1 - z0

        if dx > tol and dy <= tol and dz <= tol:
            grupos["aristas_x"].append(idx)
        elif dy > tol and dx <= tol and dz <= tol:
            grupos["aristas_y"].append(idx)
        elif dz > tol and dx <= tol and dy <= tol:
            grupos["aristas_z"].append(idx)
            # Aristas transversales (paralelas a Z): apoyos y línea de carga
            en_y_inf = (abs(y0 - Y_ALA_INF) <= tol and abs(y1 - Y_ALA_INF) <= tol)
            en_y_sup = (abs(y0 - Y_ALA_SUP) <= tol and abs(y1 - Y_ALA_SUP) <= tol)
            en_x0 = (abs(x0) <= tol and abs(x1) <= tol)
            en_xl = (abs(x0 - L_VIGA) <= tol and abs(x1 - L_VIGA) <= tol)
            en_xmid = (abs(x0 - x_centro) <= tol and abs(x1 - x_centro) <= tol)

            if en_y_inf and en_x0:
                grupos[GRUPO_APOYO_IZQ].append(idx)
            elif en_y_inf and en_xl:
                grupos[GRUPO_APOYO_DER].append(idx)
            elif en_y_sup and (en_x0 or en_xl):
                grupos[GRUPO_BORDE_SUP_EXTREMOS].append(idx)
            elif en_y_sup and en_xmid:
                grupos[GRUPO_LINEA_CARGA_SUP].append(idx)
        else:
            raise RuntimeError(
                "Arista no alineada con ejes XYZ (idx={0}, dx={1:.4f}, dy={2:.4f}, dz={3:.4f}).".format(
                    idx, dx, dy, dz
                )
            )
    return grupos


def resumen_configuracion(nombre: str, x_rigidizadores: Sequence[float]) -> Dict[str, float]:
    """Calcula parámetros analíticos geométricos y de malla de una configuración."""
    n_rig = len(x_rigidizadores)
    n_paneles = n_rig - 1
    a_panel = L_VIGA / float(n_paneles)
    alpha = a_panel / H_ALMA

    # Número de caras después de MakePartition
    n_caras_alma = n_paneles
    n_caras_alas = 4 * n_paneles  # 2 alas * 2 semianchos * n_paneles
    n_caras_rig = 2 * n_rig       # 2 semianchos * n_rig
    n_caras_total = n_caras_alma + n_caras_alas + n_caras_rig

    # Áreas superficiales y masa de acero
    area_alma = L_VIGA * H_ALMA
    area_alas = 2.0 * L_VIGA * B_ALA
    area_rig = float(n_rig) * B_ALA * H_ALMA
    vol_acero = area_alma * T_ALMA + area_alas * T_ALA + area_rig * T_RIG
    masa_acero = vol_acero * RHO_ACERO

    # Conteo exacto de elementos QUAD4 estructurados
    n_div_x_panel = (
        N_DIV_X_PANEL_LARGO if n_paneles == 2 else N_DIV_X_PANEL_CORTO
    )
    n_div_x_total = n_paneles * n_div_x_panel
    dx = a_panel / float(n_div_x_panel)
    dy = H_ALMA / float(N_DIV_Y_ALMA)
    dz = (0.5 * B_ALA) / float(N_DIV_Z_SEMI_ALA)

    n_quad_alma = n_div_x_total * N_DIV_Y_ALMA
    n_quad_alas = 2 * n_div_x_total * (2 * N_DIV_Z_SEMI_ALA)
    n_quad_rig = n_rig * (2 * N_DIV_Z_SEMI_ALA) * N_DIV_Y_ALMA
    n_quad_total = n_quad_alma + n_quad_alas + n_quad_rig

    ar_max = max(dx / dy, dy / dx, dx / dz, dz / dx, dy / dz, dz / dy)
    x_ctrl = 1.50 if n_paneles == 2 else 2.25

    return {
        "nombre": nombre,
        "n_rig": float(n_rig),
        "n_paneles": float(n_paneles),
        "a_panel_m": a_panel,
        "alpha": alpha,
        "esbeltez_alma": H_ALMA / T_ALMA,
        "esbeltez_ala": (0.5 * B_ALA) / T_ALA,
        "n_caras_total": float(n_caras_total),
        "area_alma_m2": area_alma,
        "area_alas_m2": area_alas,
        "area_rig_m2": area_rig,
        "masa_acero_kg": masa_acero,
        "n_div_x_panel": float(n_div_x_panel),
        "dx_m": dx,
        "dy_m": dy,
        "dz_m": dz,
        "n_quad_alma": float(n_quad_alma),
        "n_quad_alas": float(n_quad_alas),
        "n_quad_rig": float(n_quad_rig),
        "n_quad_total": float(n_quad_total),
        "aspect_ratio_max": ar_max,
        "x_ctrl_m": x_ctrl,
    }


def _construir_cajas_sinteticas(
    x_rigidizadores: Sequence[float],
) -> Tuple[
    List[Tuple[float, float, float, float, float, float, float, float, float]],
    List[Tuple[float, float, float, float, float, float]],
]:
    """Genera las cajas exactas de caras y aristas tras MakePartition (para validar)."""
    caras = []
    aristas = []
    n_rig = len(x_rigidizadores)

    # Paneles entre x_i y x_{i+1}
    for i in range(n_rig - 1):
        xa = x_rigidizadores[i]
        xb = x_rigidizadores[i + 1]
        xm = 0.5 * (xa + xb)
        # Alma
        caras.append((xm, 0.0, 0.0, xa, xb, Y_ALA_INF, Y_ALA_SUP, 0.0, 0.0))
        # Alas superior e inferior (dos mitades en Z)
        for y_ala in (Y_ALA_INF, Y_ALA_SUP):
            for za, zb in ((Z_ALA_MIN, 0.0), (0.0, Z_ALA_MAX)):
                zm = 0.5 * (za + zb)
                caras.append((xm, y_ala, zm, xa, xb, y_ala, y_ala, za, zb))
            for z_lin in (Z_ALA_MIN, 0.0, Z_ALA_MAX):
                aristas.append((xa, xb, y_ala, y_ala, z_lin, z_lin))

    # Rigidizadores en x_i
    for xr in x_rigidizadores:
        for za, zb in ((Z_ALA_MIN, 0.0), (0.0, Z_ALA_MAX)):
            zm = 0.5 * (za + zb)
            caras.append((xr, 0.0, zm, xr, xr, Y_ALA_INF, Y_ALA_SUP, za, zb))
        for z_lin in (Z_ALA_MIN, 0.0, Z_ALA_MAX):
            aristas.append((xr, xr, Y_ALA_INF, Y_ALA_SUP, z_lin, z_lin))
        for y_ala in (Y_ALA_INF, Y_ALA_SUP):
            for za, zb in ((Z_ALA_MIN, 0.0), (0.0, Z_ALA_MAX)):
                aristas.append((xr, xr, y_ala, y_ala, za, zb))

    return caras, aristas


def verificar_geometria() -> Dict[str, Dict[str, float]]:
    """Ejecuta comprobaciones geométricas y de clasificación sin Salome-Meca."""
    resultados = {}  # type: Dict[str, Dict[str, float]]

    # Propiedades de la sección en I
    i_z = (
        2.0 * B_ALA * T_ALA * (0.5 * H_ALMA) ** 2
        + (T_ALMA * H_ALMA ** 3) / 12.0
    )
    a_w = H_ALMA * T_ALMA
    if abs(i_z - 0.005184) > 1.0e-9:
        raise RuntimeError("Inercia I_z inesperada: {0:.9f}".format(i_z))
    if abs(a_w - 0.00720) > 1.0e-9:
        raise RuntimeError("Área de alma A_w inesperada: {0:.9f}".format(a_w))

    configs = (
        ("sin_rig", X_RIG_SIN_INTERMEDIOS),
        ("con_rig", X_RIG_CON_INTERMEDIOS),
    )
    for clave, x_rigs in configs:
        res = resumen_configuracion(clave, x_rigs)
        caras_sint, aristas_sint = _construir_cajas_sinteticas(x_rigs)
        fam = clasificar_caras_viga(caras_sint, x_rigs)
        ari = clasificar_aristas_viga(aristas_sint)

        n_pan = len(x_rigs) - 1
        n_rig = len(x_rigs)
        if len(fam[GRUPO_ALMA]) != n_pan:
            raise RuntimeError("Número de caras de alma incorrecto en " + clave)
        if len(fam[GRUPO_ALAS]) != 4 * n_pan:
            raise RuntimeError("Número de caras de alas incorrecto en " + clave)
        if len(fam[GRUPO_RIGIDIZADORES]) != 2 * n_rig:
            raise RuntimeError("Número de caras de rigidizadores incorrecto en " + clave)
        if len(ari[GRUPO_APOYO_IZQ]) != 2 or len(ari[GRUPO_APOYO_DER]) != 2:
            raise RuntimeError("Aristas de apoyo incorrectas en " + clave)
        if len(ari[GRUPO_BORDE_SUP_EXTREMOS]) != 4:
            raise RuntimeError("Aristas de horquilla superior incorrectas en " + clave)
        if len(ari[GRUPO_LINEA_CARGA_SUP]) != 2:
            raise RuntimeError("Aristas de línea de carga incorrectas en " + clave)

        # Comprobación de que el nodo de control cae exactamente sobre la rejilla
        dx = res["dx_m"]
        x_ctrl = res["x_ctrl_m"]
        paso_x = x_ctrl / dx
        if abs(paso_x - round(paso_x)) > 1.0e-9:
            raise RuntimeError(
                "x_ctrl={0} no coincide con un nodo estructurado (dx={1}).".format(
                    x_ctrl, dx
                )
            )
        if N_DIV_Y_ALMA % 2 != 0:
            raise RuntimeError("N_DIV_Y_ALMA debe ser par para tener nodo en y=0.")

        res["I_z_m4"] = i_z
        res["A_w_m2"] = a_w
        resultados[clave] = res

    return resultados


def imprimir_verificacion(datos: Dict[str, Dict[str, float]]) -> None:
    """Imprime un informe legible de verificación geométrica y de mallado."""
    print("=================================================================")
    print("VERIFICACIÓN GEOMÉTRICA - PRÁCTICA 10 (VIGA ARMADA DKT 3D)")
    print("=================================================================")
    print("Geometría base:")
    print("  L = {0:.2f} m | h_w = {1:.2f} m | t_w = {2:.1f} mm (h_w/t_w = {3:.0f})".format(
        L_VIGA, H_ALMA, T_ALMA * 1.0e3, H_ALMA / T_ALMA
    ))
    print("  b_f = {0:.2f} m | t_f = {1:.1f} mm | t_s = {2:.1f} mm".format(
        B_ALA, T_ALA * 1.0e3, T_RIG * 1.0e3
    ))
    print("  I_z = {0:.6f} m4 ({1:.1f} cm4) | A_w = {2:.5f} m2 ({3:.1f} cm2)".format(
        datos["sin_rig"]["I_z_m4"],
        datos["sin_rig"]["I_z_m4"] * 1.0e8,
        datos["sin_rig"]["A_w_m2"],
        datos["sin_rig"]["A_w_m2"] * 1.0e4,
    ))
    for clave in ("sin_rig", "con_rig"):
        r = datos[clave]
        print("-----------------------------------------------------------------")
        print("Configuración '{0}':".format(clave))
        print("  Rigidizadores: {0:.0f} | Paneles: {1:.0f} | a = {2:.2f} m | alpha = {3:.2f}".format(
            r["n_rig"], r["n_paneles"], r["a_panel_m"], r["alpha"]
        ))
        print("  Caras particionadas: {0:.0f} | Masa acero: {1:.1f} kg".format(
            r["n_caras_total"], r["masa_acero_kg"]
        ))
        print("  Malla QUAD4: {0:.0f} elem (alma={1:.0f}, alas={2:.0f}, rig={3:.0f})".format(
            r["n_quad_total"], r["n_quad_alma"], r["n_quad_alas"], r["n_quad_rig"]
        ))
        print("  Tamaño elem: dx={0:.4f} m, dy={1:.4f} m, dz={2:.4f} m | AR_max={3:.2f}".format(
            r["dx_m"], r["dy_m"], r["dz_m"], r["aspect_ratio_max"]
        ))
        print("  Nodo control alma: ({0:.2f}, 0.00, 0.00) m".format(r["x_ctrl_m"]))
    print("=================================================================")
    print("Verificación geométrica y topológica superada correctamente.")


# ---------------------------------------------------------------------------
# Construcción GEOM + SMESH en Salome-Meca (Python 3.6.5)
# ---------------------------------------------------------------------------
def _crear_cara_rect(geompy, p1, p2, p3, p4):
    """Construye una cara plana rectangular a partir de cuatro vértices 3D."""
    v1 = geompy.MakeVertex(p1[0], p1[1], p1[2])
    v2 = geompy.MakeVertex(p2[0], p2[1], p2[2])
    v3 = geompy.MakeVertex(p3[0], p3[1], p3[2])
    v4 = geompy.MakeVertex(p4[0], p4[1], p4[2])
    e1 = geompy.MakeLineTwoPnt(v1, v2)
    e2 = geompy.MakeLineTwoPnt(v2, v3)
    e3 = geompy.MakeLineTwoPnt(v3, v4)
    e4 = geompy.MakeLineTwoPnt(v4, v1)
    wire = geompy.MakeWire([e1, e2, e3, e4], TOL_GEOM)
    return geompy.MakeFace(wire, 1)


def _crear_grupo_nodo_exacto(mesh, nombre, x0, y0, z0, tol=1.0e-3):
    """Crea un grupo SMESH.NODE con el nodo más cercano a (x0, y0, z0)."""
    import SMESH

    mejor_id = None
    mejor_d2 = 1.0e30
    for nid in mesh.GetNodesId():
        x, y, z = mesh.GetNodeXYZ(nid)
        d2 = (x - x0) ** 2 + (y - y0) ** 2 + (z - z0) ** 2
        if d2 < mejor_d2:
            mejor_d2 = d2
            mejor_id = nid
    if mejor_id is None or math.sqrt(mejor_d2) > tol:
        raise RuntimeError(
            "No se localizó nodo '{0}' en ({1:.3f}, {2:.3f}, {3:.3f}) "
            "(dist={4:.4e} m).".format(nombre, x0, y0, z0, math.sqrt(mejor_d2))
        )
    grp = mesh.CreateEmptyGroup(SMESH.NODE, nombre)
    grp.Add([mejor_id])
    return grp


def _generar_una_viga_salome(
    geompy,
    smesh,
    salome,
    nombre_estudio: str,
    x_rigidizadores: Sequence[float],
    x_ctrl: float,
    ruta_med: Path,
) -> None:
    """Construye geometría particionada, malla QUAD4 y exporta MED para una viga."""
    import SMESH
    from salome.smesh import smeshBuilder

    # 1. Planos base de alma, alas y rigidizadores
    cara_alma = _crear_cara_rect(
        geompy,
        (0.0, Y_ALA_INF, 0.0),
        (L_VIGA, Y_ALA_INF, 0.0),
        (L_VIGA, Y_ALA_SUP, 0.0),
        (0.0, Y_ALA_SUP, 0.0),
    )
    cara_ala_sup = _crear_cara_rect(
        geompy,
        (0.0, Y_ALA_SUP, Z_ALA_MIN),
        (L_VIGA, Y_ALA_SUP, Z_ALA_MIN),
        (L_VIGA, Y_ALA_SUP, Z_ALA_MAX),
        (0.0, Y_ALA_SUP, Z_ALA_MAX),
    )
    cara_ala_inf = _crear_cara_rect(
        geompy,
        (0.0, Y_ALA_INF, Z_ALA_MIN),
        (L_VIGA, Y_ALA_INF, Z_ALA_MIN),
        (L_VIGA, Y_ALA_INF, Z_ALA_MAX),
        (0.0, Y_ALA_INF, Z_ALA_MAX),
    )
    caras_rig = []
    for xr in x_rigidizadores:
        caras_rig.append(
            _crear_cara_rect(
                geompy,
                (xr, Y_ALA_INF, Z_ALA_MIN),
                (xr, Y_ALA_INF, Z_ALA_MAX),
                (xr, Y_ALA_SUP, Z_ALA_MAX),
                (xr, Y_ALA_SUP, Z_ALA_MIN),
            )
        )

    # 2. Partición conforme en caras (comparte aristas y nodos en cada soldadura)
    todas_caras = [cara_alma, cara_ala_sup, cara_ala_inf] + caras_rig
    viga = geompy.MakePartition(
        todas_caras, [], [], [], geompy.ShapeType["FACE"], 0, [], 0
    )

    # 3. Clasificación determinista de caras por centroide y caja envolvente
    sub_caras = geompy.SubShapeAllSortedCentres(viga, geompy.ShapeType["FACE"])
    cajas_y_cdg = []
    for cara in sub_caras:
        xc, yc, zc = geompy.PointCoordinates(geompy.MakeCDG(cara))
        x0, x1, y0, y1, z0, z1 = geompy.BoundingBox(cara)
        cajas_y_cdg.append((xc, yc, zc, x0, x1, y0, y1, z0, z1))
    fam_caras = clasificar_caras_viga(cajas_y_cdg, x_rigidizadores)

    def _grupo_caras(indices):
        grp = geompy.CreateGroup(viga, geompy.ShapeType["FACE"])
        geompy.UnionList(grp, [sub_caras[i] for i in indices])
        return grp

    grp_alma = _grupo_caras(fam_caras[GRUPO_ALMA])
    grp_alas = _grupo_caras(fam_caras[GRUPO_ALAS])
    grp_ala_sup = _grupo_caras(fam_caras[GRUPO_ALA_SUP])
    grp_ala_inf = _grupo_caras(fam_caras[GRUPO_ALA_INF])
    grp_rig = _grupo_caras(fam_caras[GRUPO_RIGIDIZADORES])

    # 4. Clasificación determinista de aristas por caja envolvente
    sub_aristas = geompy.SubShapeAllSortedCentres(viga, geompy.ShapeType["EDGE"])
    cajas_aristas = [geompy.BoundingBox(ar) for ar in sub_aristas]
    fam_aristas = clasificar_aristas_viga(cajas_aristas)

    def _grupo_aristas(indices):
        grp = geompy.CreateGroup(viga, geompy.ShapeType["EDGE"])
        geompy.UnionList(grp, [sub_aristas[i] for i in indices])
        return grp

    grp_ar_x = _grupo_aristas(fam_aristas["aristas_x"])
    grp_ar_y = _grupo_aristas(fam_aristas["aristas_y"])
    grp_apoyo_izq = _grupo_aristas(fam_aristas[GRUPO_APOYO_IZQ])
    grp_apoyo_der = _grupo_aristas(fam_aristas[GRUPO_APOYO_DER])
    grp_borde_sup = _grupo_aristas(fam_aristas[GRUPO_BORDE_SUP_EXTREMOS])
    grp_carga_sup = _grupo_aristas(fam_aristas[GRUPO_LINEA_CARGA_SUP])

    # 5. Mallado estructurado QUAD4 con discretización exacta en X, Y y Z
    n_paneles = len(x_rigidizadores) - 1
    n_div_x = N_DIV_X_PANEL_LARGO if n_paneles == 2 else N_DIV_X_PANEL_CORTO

    mesh1 = smesh.Mesh(viga, "Mesh1_" + nombre_estudio)
    # Discretización 1D por defecto (aplica a aristas Z: semiancho de ala)
    reg_1d = mesh1.Segment()
    reg_1d.NumberOfSegments(N_DIV_Z_SEMI_ALA)

    # Sub-mallas 1D para aristas X (paneles) y aristas Y (canto del alma)
    sub_x = mesh1.Segment(geom=grp_ar_x)
    sub_x.NumberOfSegments(n_div_x)
    sub_y = mesh1.Segment(geom=grp_ar_y)
    sub_y.NumberOfSegments(N_DIV_Y_ALMA)

    # Algoritmo 2D cuadrangular estructurado en todas las caras
    mesh1.Quadrangle(algo=smeshBuilder.QUADRANGLE)

    if not mesh1.Compute():
        raise RuntimeError(
            "SMESH Quadrangle no pudo generar la malla para " + nombre_estudio
        )

    # 6. Proyección de grupos geométricos a SMESH
    mesh1.GroupOnGeom(grp_alma, GRUPO_ALMA, SMESH.FACE)
    mesh1.GroupOnGeom(grp_alas, GRUPO_ALAS, SMESH.FACE)
    mesh1.GroupOnGeom(grp_ala_sup, GRUPO_ALA_SUP, SMESH.FACE)
    mesh1.GroupOnGeom(grp_ala_inf, GRUPO_ALA_INF, SMESH.FACE)
    mesh1.GroupOnGeom(grp_rig, GRUPO_RIGIDIZADORES, SMESH.FACE)

    mesh1.GroupOnGeom(grp_apoyo_izq, GRUPO_APOYO_IZQ, SMESH.EDGE)
    mesh1.GroupOnGeom(grp_apoyo_der, GRUPO_APOYO_DER, SMESH.EDGE)
    mesh1.GroupOnGeom(grp_borde_sup, GRUPO_BORDE_SUP_EXTREMOS, SMESH.EDGE)
    mesh1.GroupOnGeom(grp_carga_sup, GRUPO_LINEA_CARGA_SUP, SMESH.EDGE)

    # Nodos de control exactos (garantizados sobre la rejilla estructurada)
    _crear_grupo_nodo_exacto(mesh1, GRUPO_CENTRO_INF, 0.5 * L_VIGA, Y_ALA_INF, 0.0)
    _crear_grupo_nodo_exacto(mesh1, GRUPO_CENTRO_ALMA, 0.5 * L_VIGA, 0.0, 0.0)
    _crear_grupo_nodo_exacto(mesh1, GRUPO_NODO_ALMA_CTRL, x_ctrl, 0.0, 0.0)

    ruta_med.parent.mkdir(parents=True, exist_ok=True)
    mesh1.ExportMED(str(ruta_med))

    print(
        "Malla {0}: {1} nodos, {2} QUAD4, {3} TRIA3 -> {4}".format(
            nombre_estudio,
            mesh1.NbNodes(),
            mesh1.NbQuadrangles(),
            mesh1.NbTriangles(),
            ruta_med,
        )
    )

    if salome.sg.hasDesktop():
        geompy.addToStudy(viga, "viga_" + nombre_estudio)
        geompy.addToStudyInFather(viga, grp_alma, GRUPO_ALMA)
        geompy.addToStudyInFather(viga, grp_alas, GRUPO_ALAS)
        geompy.addToStudyInFather(viga, grp_rig, GRUPO_RIGIDIZADORES)
        salome.sg.updateObjBrowser()


def _resolver_directorio_salida(out_dir_arg: Optional[str]) -> Path:
    """Determina el directorio de salida MED (--out-dir > SALOME_OUT_DIR > ./med)."""
    if out_dir_arg:
        return Path(out_dir_arg).resolve()
    env_dir = os.environ.get("SALOME_OUT_DIR")
    if env_dir:
        return Path(env_dir).resolve()
    return Path(__file__).resolve().parent / "med"


def ejecutar_salome(out_dir: Path) -> None:
    """Genera ambas mallas MED de la Práctica 10 dentro de Salome-Meca."""
    import salome
    from salome.geom import geomBuilder
    from salome.smesh import smeshBuilder

    salome.salome_init()
    geompy = geomBuilder.New()
    smesh = smeshBuilder.New()

    _generar_una_viga_salome(
        geompy=geompy,
        smesh=smesh,
        salome=salome,
        nombre_estudio="viga_sin_rig",
        x_rigidizadores=X_RIG_SIN_INTERMEDIOS,
        x_ctrl=1.50,
        ruta_med=out_dir / FICHERO_MED_SIN_RIG,
    )
    _generar_una_viga_salome(
        geompy=geompy,
        smesh=smesh,
        salome=salome,
        nombre_estudio="viga_con_rig",
        x_rigidizadores=X_RIG_CON_INTERMEDIOS,
        x_ctrl=2.25,
        ruta_med=out_dir / FICHERO_MED_CON_RIG,
    )


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Geometría y mallas 3D DKT de la Práctica 10 (viga armada de alma "
            "esbelta sin y con rigidizadores intermedios). Use --verificar-geometria "
            "para validar dimensiones, partición y conteo QUAD4 sin Salome-Meca."
        )
    )
    parser.add_argument(
        "--verificar-geometria",
        action="store_true",
        help="verifica dimensiones, áreas, esbeltez, clasificación y conteo de "
        "elementos QUAD4 en Python puro sin Salome-Meca",
    )
    parser.add_argument(
        "--out-dir",
        type=str,
        default=None,
        help="directorio de salida para los ficheros .med (alternativa a SALOME_OUT_DIR)",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    # Salome invoca el script con argumentos propios; parse_known_args evita fallos
    args, _desconocidos = _parser().parse_known_args(argv)
    if args.verificar_geometria:
        datos = verificar_geometria()
        imprimir_verificacion(datos)
        return 0
    out_dir = _resolver_directorio_salida(args.out_dir)
    ejecutar_salome(out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
