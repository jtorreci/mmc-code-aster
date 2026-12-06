#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Geometría GEOM y malla SMESH 3D de la Práctica 3: muro con relleno parabólico.

Construye el semimodelo tridimensional simétrico respecto al plano z = 0 de un
muro en ménsula de longitud total L_z = 24.0 m (semimodelo z en [0.0, 12.0] m)
con altura de muro constante H_muro = 6.0 m y relleno en el trasdós de altura
variable parabólica:

    h(z) = H_max - (H_max - H_min) * (z / L_semi)^2
         = 6.0 - 3.5 * (z / 12.0)^2

con h(0) = 6.000 m, h(6.0) = 5.125 m, h(11.5) = 2.786 m, h(12.0) = 2.500 m y
altura media h_bar = 4.8333 m.

Sección transversal del muro (en el plano XY):
- Zapata: x en [0.0, 4.2] m, y en [-0.8, 0.0] m (B = 4.2 m, canto e_z = 0.8 m).
- Fuste:  x en [1.2, 1.8] m, y en [0.0, 6.0] m (espesor e_f = 0.6 m, H = 6.0 m).
- Dominio del suelo: x en [-8.0, 16.0] m, cimentación y en [-6.0, 0.0] m
  (recortando la huella de la zapata) y relleno tras el fuste x en [1.8, 16.0] m,
  y en [0.0, h(z)].

Malla 3D 100 % conforme bimaterial:
- Sólido ``hormigon``: extrusión ``MakePrismVecH`` de la sección XY a lo largo
  de z en [0.0, 12.0] m.
- Sólido ``suelo``: caja de cimentación unida (``MakeFuseList``) al sólido del
  relleno parabólico generado con ``MakeThruSections`` sobre N_z + 1 secciones
  transversales, recortado por el muro (``MakeCutList``) y particionado con
  ``MakePartition`` junto a ``hormigon`` para compartir exactamente las caras,
  aristas y nodos de toda la interfaz muro-suelo.

Grupos exportados a ``med/Mesh1_muro_3d.med``:
- Volúmenes (SMESH.VOLUME): ``hormigon``, ``suelo``.
- Caras (SMESH.FACE): ``base`` (y = -6), ``laterales_x`` (x = -8 y x = 16),
  ``simetria_z`` (z = 0), ``extremo_z`` (z = 12), ``sobrecarga_3d`` (cara
  superior parabólica del relleno).
- Nodos (SMESH.NODE): ``coronacion_centro`` en (1.2, 6.0, 0.0) y
  ``coronacion_extremo`` en (1.2, 6.0, 12.0).

Ejecución:
- En Salome-Meca (modo texto): ``salome -t muro_3d_geom_smesh.py``
- Verificación geométrica en Python puro (sin Salome):
  ``python3 muro_3d_geom_smesh.py --verificar-geometria``
"""

import argparse
import math
import sys
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

# ---------------------------------------------------------------------------
# Parámetros geométricos y físicos SI
# ---------------------------------------------------------------------------
X_MIN = -8.0             # límite izquierdo del dominio [m]
X_MAX = 16.0             # límite derecho del dominio [m]
Y_MIN = -6.0             # base del terreno de cimentación [m]
Y_ZAP_INF = -0.8         # cota inferior de la zapata [m]
Y_RASANTE = 0.0          # cota de la rasante delantera / base del fuste [m]
B_ZAP = 4.2              # ancho total de la zapata [m]
E_ZAP = 0.8              # canto de la zapata [m]
X_PUNTERA_FIN = 1.2      # abscisa del paramento frontal del fuste [m]
X_FUSTE_FIN = 1.8        # abscisa del trasdós del fuste [m]
H_MURO = 6.0             # altura constante del muro sobre la rasante [m]

L_Z_TOTAL = 24.0         # longitud total del muro completo [m]
L_SEMI = 12.0            # semimodelo simétrico z en [0.0, 12.0] [m]
H_MAX = 6.0              # altura del relleno en el plano central z = 0 [m]
H_MIN = 2.5              # altura del relleno en el extremo z = 12 [m]
N_SECCIONES_Z = 12       # número de intervalos para MakeThruSections (13 planos)
TOL_GEOM = 1.0e-5        # tolerancia geométrica [m]

# Parámetros físicos para verificación de referencias por franja 2D
RHO_S = 1900.0           # kg/m3
G = 9.81                 # m/s2
COH = 15.0e3             # Pa
PHI = 30.0               # grados
Q_SUP = 20.0e3           # Pa

# Sección transversal del muro en XY (sentido antihorario)
VERTICES_MURO_3D: Tuple[Tuple[float, float], ...] = (
    (0.0, Y_ZAP_INF),
    (B_ZAP, Y_ZAP_INF),
    (B_ZAP, Y_RASANTE),
    (X_FUSTE_FIN, Y_RASANTE),
    (X_FUSTE_FIN, H_MURO),
    (X_PUNTERA_FIN, H_MURO),
    (X_PUNTERA_FIN, Y_RASANTE),
    (0.0, Y_RASANTE),
)

# Parámetros de mallado 3D (NETGEN_1D2D3D)
TAMANO_GLOBAL_MAX = 1.50
TAMANO_GLOBAL_MIN = 0.15
TAMANO_HORMIGON_MAX = 0.35
TAMANO_HORMIGON_MIN = 0.10
TAMANO_INTERFAZ_MAX = 0.40

# Nombres exactos de grupos consumidos por los .comm 3D
GRUPO_HORMIGON = "hormigon"
GRUPO_SUELO = "suelo"
GRUPO_BASE = "base"
GRUPO_LATERALES_X = "laterales_x"
GRUPO_SIMETRIA_Z = "simetria_z"
GRUPO_EXTREMO_Z = "extremo_z"
GRUPO_SOBRECARGA_3D = "sobrecarga_3d"
GRUPO_INTERFAZ_3D = "interfaz_3d"
GRUPO_CORON_CENTRO = "coronacion_centro"
GRUPO_CORON_EXTREMO = "coronacion_extremo"

FICHERO_MED = "Mesh1_muro_3d.med"


# ---------------------------------------------------------------------------
# Funciones matemáticas puras (ejecutables sin Salome-Meca)
# ---------------------------------------------------------------------------
def altura_relleno(z: float) -> float:
    """Altura parabólica del relleno h(z) = 6.0 - 3.5 * (z / 12.0)^2."""
    return H_MAX - (H_MAX - H_MIN) * (z / L_SEMI) ** 2


def altura_media_relleno() -> float:
    """Altura media exacta en [0, L_semi]: H_max - (H_max - H_min) / 3."""
    return H_MAX - (H_MAX - H_MIN) / 3.0


def area_poligono(vertices: Sequence[Tuple[float, float]]) -> float:
    """Área de un polígono simple por la fórmula del cordón (shoelace)."""
    total = 0.0
    n = len(vertices)
    for i in range(n):
        x1, y1 = vertices[i]
        x2, y2 = vertices[(i + 1) % n]
        total += x1 * y2 - x2 * y1
    return 0.5 * total


def volumenes_exactos() -> Dict[str, float]:
    """Volúmenes analíticos exactos del semimodelo 3D (z en [0, 12] m)."""
    area_zap = B_ZAP * E_ZAP
    area_fuste = (X_FUSTE_FIN - X_PUNTERA_FIN) * H_MURO
    area_muro = area_poligono(VERTICES_MURO_3D)
    if abs(area_muro - (area_zap + area_fuste)) > TOL_GEOM:
        raise RuntimeError(
            f"El área del polígono del muro ({area_muro:.6f} m2) no coincide "
            f"con zapata + fuste ({area_zap + area_fuste:.6f} m2)."
        )
    vol_hormigon = area_muro * L_SEMI
    vol_caja_cim = (X_MAX - X_MIN) * (Y_RASANTE - Y_MIN) * L_SEMI
    vol_zapata = area_zap * L_SEMI
    vol_cim_neta = vol_caja_cim - vol_zapata
    vol_relleno = (X_MAX - X_FUSTE_FIN) * altura_media_relleno() * L_SEMI
    vol_suelo = vol_cim_neta + vol_relleno
    return {
        "area_zapata_m2": area_zap,
        "area_fuste_m2": area_fuste,
        "area_muro_m2": area_muro,
        "vol_hormigon_m3": vol_hormigon,
        "vol_cim_neta_m3": vol_cim_neta,
        "vol_relleno_m3": vol_relleno,
        "vol_suelo_m3": vol_suelo,
        "vol_total_m3": vol_hormigon + vol_suelo,
    }


def referencias_franjas_2d() -> Dict[str, Dict[str, float]]:
    """Empujes 2D independientes en z = 0, 6, 11.5, 12 m y totales integrados."""
    gam = RHO_S * G
    ka = math.tan(math.radians(45.0 - PHI / 2.0)) ** 2
    k0 = 1.0 - math.sin(math.radians(PHI))
    z0_q = (2.0 * COH / math.sqrt(ka) - Q_SUP) / gam

    estaciones: Dict[str, Dict[str, float]] = {}
    for z in (0.0, 6.0, 11.5, 12.0):
        h = altura_relleno(z)
        ea_gran = (0.5 * ka * gam * h ** 2 + ka * Q_SUP * h) / 1.0e3
        e0 = (0.5 * k0 * gam * h ** 2 + k0 * Q_SUP * h) / 1.0e3
        h_comp = max(0.0, h - z0_q)
        ea_coh = (0.5 * ka * gam * h_comp ** 2) / 1.0e3
        estaciones[f"z={z:g}"] = {
            "z_m": z,
            "h_m": h,
            "Ea_gran_kN_m": ea_gran,
            "E0_kN_m": e0,
            "Ea_coh_kN_m": ea_coh,
        }

    # Integrales analíticas exactas sobre z en [0, L_semi] (h(z) > z0_q en todo [0, 12])
    dh = H_MAX - H_MIN
    int_h = L_SEMI * (H_MAX - dh / 3.0)
    int_h2 = L_SEMI * (H_MAX ** 2 - (2.0 / 3.0) * H_MAX * dh + (1.0 / 5.0) * dh ** 2)
    hc0 = H_MAX - z0_q
    int_hc2 = L_SEMI * (hc0 ** 2 - (2.0 / 3.0) * hc0 * dh + (1.0 / 5.0) * dh ** 2)

    semi_gran = (0.5 * ka * gam * int_h2 + ka * Q_SUP * int_h) / 1.0e3
    semi_e0 = (0.5 * k0 * gam * int_h2 + k0 * Q_SUP * int_h) / 1.0e3
    semi_coh = (0.5 * ka * gam * int_hc2) / 1.0e3

    estaciones["total_semimuro_12m"] = {
        "Ea_gran_kN": semi_gran,
        "E0_kN": semi_e0,
        "Ea_coh_kN": semi_coh,
    }
    estaciones["total_muro_24m"] = {
        "Ea_gran_kN": 2.0 * semi_gran,
        "E0_kN": 2.0 * semi_e0,
        "Ea_coh_kN": 2.0 * semi_coh,
    }
    return estaciones


def clasificar_caras_3d(
    cajas_y_cdg: Sequence[Tuple[float, float, float, float, float, float, float, float, float]],
) -> Dict[str, List[int]]:
    """Clasifica caras 3D por (x_cdg, y_cdg, z_cdg, xmin, xmax, ymin, ymax, zmin, zmax).

    Función pura y testable sin Salome-Meca. Identifica los cinco grupos de
    contorno requeridos por los .comm 3D y las caras de interfaz muro-suelo:
    - ``base``: caras contenidas en el plano y = -6.0 m.
    - ``laterales_x``: caras contenidas en x = -8.0 m o x = 16.0 m.
    - ``simetria_z``: caras contenidas en z = 0.0 m.
    - ``extremo_z``: caras contenidas en z = 12.0 m.
    - ``sobrecarga_3d``: superficie superior parabólica del relleno
      (x en [1.8, 16.0], y >= H_min, no vertical ni en planos z constantes).
    - ``interfaz_3d``: caras compartidas entre hormigón y suelo (solera
      y = -0.8, canto derecho de zapata x = 4.2, cara superior del talón
      y = 0 en [1.8, 4.2], y trasdós del fuste x = 1.8 con y en [0, h(z)]).
    """
    familias: Dict[str, List[int]] = {
        GRUPO_BASE: [],
        GRUPO_LATERALES_X: [],
        GRUPO_SIMETRIA_Z: [],
        GRUPO_EXTREMO_Z: [],
        GRUPO_SOBRECARGA_3D: [],
        GRUPO_INTERFAZ_3D: [],
    }
    for idx, (xc, yc, zc, x0, x1, y0, y1, z0, z1) in enumerate(cajas_y_cdg):
        if abs(y0 - Y_MIN) <= TOL_GEOM and abs(y1 - Y_MIN) <= TOL_GEOM:
            familias[GRUPO_BASE].append(idx)
        elif (
            (abs(x0 - X_MIN) <= TOL_GEOM and abs(x1 - X_MIN) <= TOL_GEOM)
            or (abs(x0 - X_MAX) <= TOL_GEOM and abs(x1 - X_MAX) <= TOL_GEOM)
        ):
            familias[GRUPO_LATERALES_X].append(idx)
        elif abs(z0) <= TOL_GEOM and abs(z1) <= TOL_GEOM:
            familias[GRUPO_SIMETRIA_Z].append(idx)
        elif abs(z0 - L_SEMI) <= TOL_GEOM and abs(z1 - L_SEMI) <= TOL_GEOM:
            familias[GRUPO_EXTREMO_Z].append(idx)
        elif (
            x0 >= X_FUSTE_FIN - TOL_GEOM
            and x1 <= X_MAX + TOL_GEOM
            and (x1 - x0) > 1.0
            and y0 >= H_MIN - TOL_GEOM
            and (z1 - z0) > 0.1
        ):
            familias[GRUPO_SOBRECARGA_3D].append(idx)
        else:
            # Comprobar si pertenece a la interfaz muro-suelo
            es_solera = (
                abs(y0 - Y_ZAP_INF) <= TOL_GEOM
                and abs(y1 - Y_ZAP_INF) <= TOL_GEOM
                and x0 >= -TOL_GEOM
                and x1 <= B_ZAP + TOL_GEOM
            )
            es_frente_zap_izq = (
                abs(x0) <= TOL_GEOM
                and abs(x1) <= TOL_GEOM
                and y0 >= Y_ZAP_INF - TOL_GEOM
                and y1 <= Y_RASANTE + TOL_GEOM
            )
            es_canto_talon = (
                abs(x0 - B_ZAP) <= TOL_GEOM
                and abs(x1 - B_ZAP) <= TOL_GEOM
                and y0 >= Y_ZAP_INF - TOL_GEOM
                and y1 <= Y_RASANTE + TOL_GEOM
            )
            es_techo_talon = (
                abs(y0 - Y_RASANTE) <= TOL_GEOM
                and abs(y1 - Y_RASANTE) <= TOL_GEOM
                and x0 >= X_FUSTE_FIN - TOL_GEOM
                and x1 <= B_ZAP + TOL_GEOM
            )
            es_trasdos = (
                abs(x0 - X_FUSTE_FIN) <= TOL_GEOM
                and abs(x1 - X_FUSTE_FIN) <= TOL_GEOM
                and y0 >= Y_RASANTE - TOL_GEOM
                and yc <= altura_relleno(zc) + 0.05
            )
            if (
                es_solera
                or es_frente_zap_izq
                or es_canto_talon
                or es_techo_talon
                or es_trasdos
            ):
                familias[GRUPO_INTERFAZ_3D].append(idx)
    return familias


def verificar_geometria() -> Dict[str, object]:
    """Ejecuta todas las comprobaciones geométricas y de franjas sin Salome."""
    assert abs(B_ZAP - 4.2) <= TOL_GEOM
    assert abs(E_ZAP - 0.8) <= TOL_GEOM
    assert abs((X_FUSTE_FIN - X_PUNTERA_FIN) - 0.6) <= TOL_GEOM
    assert abs((B_ZAP - X_FUSTE_FIN) - 2.4) <= TOL_GEOM
    assert abs(H_MURO - 6.0) <= TOL_GEOM
    assert abs(L_Z_TOTAL - 2.0 * L_SEMI) <= TOL_GEOM
    assert abs(altura_relleno(0.0) - 6.0) <= TOL_GEOM
    assert abs(altura_relleno(6.0) - 5.125) <= TOL_GEOM
    assert abs(altura_relleno(11.5) - 2.7855902777777777) <= TOL_GEOM
    assert abs(altura_relleno(12.0) - 2.5) <= TOL_GEOM
    assert abs(altura_media_relleno() - (29.0 / 6.0)) <= TOL_GEOM

    vols = volumenes_exactos()
    assert abs(vols["vol_hormigon_m3"] - 83.52) <= 1.0e-6
    assert abs(vols["vol_cim_neta_m3"] - 1687.68) <= 1.0e-6
    assert abs(vols["vol_relleno_m3"] - 823.60) <= 1.0e-6
    assert abs(vols["vol_suelo_m3"] - 2511.28) <= 1.0e-6

    # Prueba sintética del clasificador de caras 3D
    muestra_caras = [
        (4.0, -6.0, 6.0, -8.0, 16.0, -6.0, -6.0, 0.0, 12.0),          # base
        (-8.0, -3.0, 6.0, -8.0, -8.0, -6.0, 0.0, 0.0, 12.0),          # lateral izq
        (16.0, 0.0, 6.0, 16.0, 16.0, -6.0, 6.0, 0.0, 12.0),           # lateral der
        (4.0, 0.0, 0.0, -8.0, 16.0, -6.0, 6.0, 0.0, 0.0),             # simetria_z
        (4.0, 0.0, 12.0, -8.0, 16.0, -6.0, 6.0, 12.0, 12.0),          # extremo_z
        (8.9, 4.83, 6.0, 1.8, 16.0, 2.5, 6.0, 0.0, 12.0),             # sobrecarga_3d
        (2.1, -0.8, 6.0, 0.0, 4.2, -0.8, -0.8, 0.0, 12.0),            # interfaz solera
        (1.8, 2.4, 6.0, 1.8, 1.8, 0.0, 6.0, 0.0, 12.0),               # interfaz trasdós
        (1.5, 6.0, 6.0, 1.2, 1.8, 6.0, 6.0, 0.0, 12.0),               # coronación libre
    ]
    clasif = clasificar_caras_3d(muestra_caras)
    assert clasif[GRUPO_BASE] == [0]
    assert clasif[GRUPO_LATERALES_X] == [1, 2]
    assert clasif[GRUPO_SIMETRIA_Z] == [3]
    assert clasif[GRUPO_EXTREMO_Z] == [4]
    assert clasif[GRUPO_SOBRECARGA_3D] == [5]
    assert clasif[GRUPO_INTERFAZ_3D] == [6, 7]

    refs = referencias_franjas_2d()
    return {"volumenes": vols, "referencias": refs, "clasificacion_ok": True}


def imprimir_verificacion(datos: Dict[str, object]) -> None:
    """Imprime un resumen tabular legible del chequeo geométrico 3D."""
    vols = datos["volumenes"]  # type: ignore[assignment]
    refs = datos["referencias"]  # type: ignore[assignment]
    sep = "-" * 78
    print(sep)
    print("  Práctica 3 (3D): verificación geométrica — muro con relleno parabólico")
    print(sep)
    print(
        f"  Muro constante: zapata [{0.0:.1f}, {B_ZAP:.1f}] x [{Y_ZAP_INF:.1f}, 0.0] m ; "
        f"fuste [{X_PUNTERA_FIN:.1f}, {X_FUSTE_FIN:.1f}] x [0.0, {H_MURO:.1f}] m"
    )
    print(
        f"  Semimodelo 3D : x en [{X_MIN:.1f}, {X_MAX:.1f}] m ; "
        f"cimiento y en [{Y_MIN:.1f}, 0.0] m ; z en [0.0, {L_SEMI:.1f}] m (L_z = {L_Z_TOTAL:.1f} m)"
    )
    print(
        f"  Relleno h(z)  : 6.0 - 3.5*(z/12)^2 -> "
        f"h(0)={altura_relleno(0.0):.3f} m, h(6)={altura_relleno(6.0):.3f} m, "
        f"h(11.5)={altura_relleno(11.5):.4f} m, h(12)={altura_relleno(12.0):.3f} m, "
        f"h_bar={altura_media_relleno():.4f} m"
    )
    print("")
    print("  Volúmenes exactos del semimodelo (z en [0, 12] m):")
    print(f"    Hormigón (zapata + fuste): {vols['vol_hormigon_m3']:10.2f} m3 "
          f"(sección {vols['area_muro_m2']:.2f} m2 x 12 m)")
    print(f"    Cimentación neta         : {vols['vol_cim_neta_m3']:10.2f} m3")
    print(f"    Relleno parabólico       : {vols['vol_relleno_m3']:10.2f} m3")
    print(f"    Suelo total              : {vols['vol_suelo_m3']:10.2f} m3")
    print("")
    print("  Referencias por franjas 2D independientes:")
    print(f"    {'Sección':<20s}{'h(z) [m]':>10s}{'Ea,gran':>14s}{'E0':>14s}{'Ea,coh':>14s}")
    for clave in ("z=0", "z=6", "z=11.5", "z=12"):
        r = refs[clave]
        print(
            f"    {clave:<20s}{r['h_m']:10.4f}"
            f"{r['Ea_gran_kN_m']:11.2f} kN/m"
            f"{r['E0_kN_m']:11.2f} kN/m"
            f"{r['Ea_coh_kN_m']:11.2f} kN/m"
        )
    s12 = refs["total_semimuro_12m"]
    s24 = refs["total_muro_24m"]
    print(
        f"    {'Semimuro (12 m)':<20s}{'—':>10s}"
        f"{s12['Ea_gran_kN']:11.2f} kN  "
        f"{s12['E0_kN']:11.2f} kN  "
        f"{s12['Ea_coh_kN']:11.2f} kN"
    )
    print(
        f"    {'Muro completo (24 m)':<20s}{'—':>10s}"
        f"{s24['Ea_gran_kN']:11.2f} kN  "
        f"{s24['E0_kN']:11.2f} kN  "
        f"{s24['Ea_coh_kN']:11.2f} kN"
    )
    print("")
    print("  Clasificador geométrico de caras 3D: verificado (base, laterales_x,")
    print("  simetria_z, extremo_z, sobrecarga_3d e interfaz_3d).")
    print(sep)


# ---------------------------------------------------------------------------
# Construcción GEOM + mallado SMESH en Salome-Meca
# ---------------------------------------------------------------------------
def ejecutar_salome() -> None:
    """Construye geometría 3D conforme, malla tetraédrica y exporta el MED."""
    verificar_geometria()

    import salome

    salome.salome_init()
    import GEOM  # noqa: F401
    import SMESH
    from salome.geom import geomBuilder
    from salome.smesh import smeshBuilder

    geompy = geomBuilder.New()
    smesh = smeshBuilder.New()

    # 1. Sólido de hormigón: extrusión de la sección del muro a lo largo de Z
    pts_muro = [geompy.MakeVertex(x, y, 0.0) for (x, y) in VERTICES_MURO_3D]
    aristas_muro = [
        geompy.MakeEdge(pts_muro[i], pts_muro[(i + 1) % len(pts_muro)])
        for i in range(len(pts_muro))
    ]
    cara_muro = geompy.MakeFace(geompy.MakeWire(aristas_muro), True)
    vz = geompy.MakeVectorDXDYDZ(0.0, 0.0, 1.0)
    solido_hormigon = geompy.MakePrismVecH(cara_muro, vz, L_SEMI)

    # 2. Sólido del suelo: cimentación + relleno parabólico (MakeThruSections)
    p_cim_0 = geompy.MakeVertex(X_MIN, Y_MIN, 0.0)
    p_cim_1 = geompy.MakeVertex(X_MAX, Y_RASANTE, L_SEMI)
    caja_cim = geompy.MakeBoxTwoPnt(p_cim_0, p_cim_1)

    secciones_relleno = []
    for k in range(N_SECCIONES_Z + 1):
        z_k = L_SEMI * k / float(N_SECCIONES_Z)
        h_k = altura_relleno(z_k)
        v0 = geompy.MakeVertex(X_FUSTE_FIN, Y_RASANTE, z_k)
        v1 = geompy.MakeVertex(X_MAX, Y_RASANTE, z_k)
        v2 = geompy.MakeVertex(X_MAX, h_k, z_k)
        v3 = geompy.MakeVertex(X_FUSTE_FIN, h_k, z_k)
        wire_k = geompy.MakeWire(
            [
                geompy.MakeEdge(v0, v1),
                geompy.MakeEdge(v1, v2),
                geompy.MakeEdge(v2, v3),
                geompy.MakeEdge(v3, v0),
            ]
        )
        secciones_relleno.append(wire_k)

    # MakeThruSections(secciones, theModeSolid=True, thePreci=1e-6, theRuled=False)
    relleno = geompy.MakeThruSections(secciones_relleno, True, 1.0e-6, False)
    suelo_bruto = geompy.MakeFuseList([caja_cim, relleno], True, True)
    suelo_cortado = geompy.MakeCutList(suelo_bruto, [solido_hormigon], True)

    # 3. Partición bimaterial 3D: garantiza caras y nodos 100 % conformes
    dominio = geompy.MakePartition(
        [suelo_cortado, solido_hormigon],
        [solido_hormigon],
        [],
        [],
        geompy.ShapeType["SOLID"],
    )
    solidos = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["SOLID"])
    if len(solidos) != 2:
        raise RuntimeError(
            f"La partición 3D devolvió {len(solidos)} sólidos (se esperaban 2)."
        )

    # Identificación geométrica de los dos sólidos por BoundingBox
    sol_horm = None
    sol_suel = None
    for sol in solidos:
        x0, x1, y0, y1, z0, z1 = geompy.BoundingBox(sol)
        if (
            abs(x0) <= TOL_GEOM
            and abs(x1 - B_ZAP) <= TOL_GEOM
            and abs(y0 - Y_ZAP_INF) <= TOL_GEOM
            and abs(y1 - H_MURO) <= TOL_GEOM
            and abs(z0) <= TOL_GEOM
            and abs(z1 - L_SEMI) <= TOL_GEOM
        ):
            sol_horm = sol
        elif (
            abs(x0 - X_MIN) <= TOL_GEOM
            and abs(x1 - X_MAX) <= TOL_GEOM
            and abs(y0 - Y_MIN) <= TOL_GEOM
            and abs(z0) <= TOL_GEOM
            and abs(z1 - L_SEMI) <= TOL_GEOM
        ):
            sol_suel = sol
    if sol_horm is None or sol_suel is None:
        raise RuntimeError(
            "No se pudieron identificar los sólidos hormigon y suelo por BoundingBox."
        )

    # 4. Grupos GEOM de caras (por centroide y BoundingBox)
    caras = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["FACE"])
    cajas_y_cdg = []
    for cara in caras:
        xc, yc, zc = geompy.PointCoordinates(geompy.MakeCDG(cara))
        x0, x1, y0, y1, z0, z1 = geompy.BoundingBox(cara)
        cajas_y_cdg.append((xc, yc, zc, x0, x1, y0, y1, z0, z1))
    familias = clasificar_caras_3d(cajas_y_cdg)

    for clave in (
        GRUPO_BASE,
        GRUPO_LATERALES_X,
        GRUPO_SIMETRIA_Z,
        GRUPO_EXTREMO_Z,
        GRUPO_SOBRECARGA_3D,
    ):
        if not familias[clave]:
            raise RuntimeError(f"El grupo de caras 3D '{clave}' resultó vacío.")

    def _crear_grupo_caras(indices: Sequence[int]):
        grp = geompy.CreateGroup(dominio, geompy.ShapeType["FACE"])
        geompy.UnionList(grp, [caras[i] for i in indices])
        return grp

    grp_base = _crear_grupo_caras(familias[GRUPO_BASE])
    grp_lat_x = _crear_grupo_caras(familias[GRUPO_LATERALES_X])
    grp_sim_z = _crear_grupo_caras(familias[GRUPO_SIMETRIA_Z])
    grp_ext_z = _crear_grupo_caras(familias[GRUPO_EXTREMO_Z])
    grp_sob_3d = _crear_grupo_caras(familias[GRUPO_SOBRECARGA_3D])
    grp_interfaz = (
        _crear_grupo_caras(familias[GRUPO_INTERFAZ_3D])
        if familias[GRUPO_INTERFAZ_3D]
        else None
    )

    # 5. Vértices de control de coronación en z = 0 y z = 12
    v_centro = None
    v_extremo = None
    for vtx in geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["VERTEX"]):
        vx, vy, vz_c = geompy.PointCoordinates(vtx)
        if abs(vx - X_PUNTERA_FIN) <= TOL_GEOM and abs(vy - H_MURO) <= TOL_GEOM:
            if abs(vz_c) <= TOL_GEOM:
                v_centro = vtx
            elif abs(vz_c - L_SEMI) <= TOL_GEOM:
                v_extremo = vtx
    if v_centro is None or v_extremo is None:
        raise RuntimeError(
            "No se localizaron los vértices coronacion_centro (1.2, 6.0, 0.0) "
            "y coronacion_extremo (1.2, 6.0, 12.0)."
        )
    grp_coron_centro = geompy.CreateGroup(dominio, geompy.ShapeType["VERTEX"])
    geompy.AddObject(grp_coron_centro, geompy.GetSubShapeID(dominio, v_centro))
    grp_coron_extremo = geompy.CreateGroup(dominio, geompy.ShapeType["VERTEX"])
    geompy.AddObject(grp_coron_extremo, geompy.GetSubShapeID(dominio, v_extremo))

    # 6. Mallado tetraédrico 3D NETGEN_1D2D3D con refinamiento en hormigón e interfaz
    mesh1 = smesh.Mesh(dominio, "Mesh1")
    netgen = mesh1.Tetrahedron(algo=smeshBuilder.NETGEN_1D2D3D)
    params = netgen.Parameters()
    params.SetMaxSize(TAMANO_GLOBAL_MAX)
    params.SetMinSize(TAMANO_GLOBAL_MIN)
    params.SetSecondOrder(0)
    params.SetOptimize(1)
    params.SetFineness(2)

    sub_horm = mesh1.Tetrahedron(algo=smeshBuilder.NETGEN_1D2D3D, geom=sol_horm)
    params_h = sub_horm.Parameters()
    params_h.SetMaxSize(TAMANO_HORMIGON_MAX)
    params_h.SetMinSize(TAMANO_HORMIGON_MIN)
    params_h.SetSecondOrder(0)
    params_h.SetOptimize(1)

    if grp_interfaz is not None:
        sub_int = mesh1.Triangle(algo=smeshBuilder.NETGEN_1D2D, geom=grp_interfaz)
        params_i = sub_int.Parameters()
        params_i.SetMaxSize(TAMANO_INTERFAZ_MAX)
        params_i.SetMinSize(TAMANO_HORMIGON_MIN)

    if not mesh1.Compute():
        raise RuntimeError("NETGEN_1D2D3D no pudo generar la malla 3D del muro.")

    # 7. Proyección de grupos a SMESH
    mesh1.GroupOnGeom(sol_horm, GRUPO_HORMIGON, SMESH.VOLUME)
    mesh1.GroupOnGeom(sol_suel, GRUPO_SUELO, SMESH.VOLUME)
    mesh1.GroupOnGeom(grp_base, GRUPO_BASE, SMESH.FACE)
    mesh1.GroupOnGeom(grp_lat_x, GRUPO_LATERALES_X, SMESH.FACE)
    mesh1.GroupOnGeom(grp_sim_z, GRUPO_SIMETRIA_Z, SMESH.FACE)
    mesh1.GroupOnGeom(grp_ext_z, GRUPO_EXTREMO_Z, SMESH.FACE)
    mesh1.GroupOnGeom(grp_sob_3d, GRUPO_SOBRECARGA_3D, SMESH.FACE)
    mesh1.GroupOnGeom(grp_coron_centro, GRUPO_CORON_CENTRO, SMESH.NODE)
    mesh1.GroupOnGeom(grp_coron_extremo, GRUPO_CORON_EXTREMO, SMESH.NODE)

    carpeta_med = Path(__file__).resolve().parent / "med"
    carpeta_med.mkdir(parents=True, exist_ok=True)
    ruta_med = carpeta_med / FICHERO_MED
    mesh1.ExportMED(str(ruta_med))

    print(
        f"Malla 3D Mesh1: {mesh1.NbNodes()} nodos, "
        f"{mesh1.NbTetras()} tetraedros -> {ruta_med}"
    )

    if salome.sg.hasDesktop():
        geompy.addToStudy(dominio, "dominio_muro_3d")
        salome.sg.updateObjBrowser()


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Geometría y malla 3D de la Práctica 3 (muro con relleno parabólico). "
            "Use --verificar-geometria para validar cotas, volúmenes y franjas "
            "en Python puro sin Salome-Meca."
        )
    )
    parser.add_argument(
        "--verificar-geometria",
        action="store_true",
        help="verifica cotas, perfil parabólico h(z), volúmenes exactos y "
        "referencias por franja 2D sin requerir Salome-Meca",
    )
    return parser


def main(argv: Sequence[str] = None) -> int:
    # Salome invoca el script con argumentos propios; solo se parsea en CLI puro
    args, _desconocidos = _parser().parse_known_args(argv)
    if args.verificar_geometria:
        datos = verificar_geometria()
        imprimir_verificacion(datos)
        return 0
    ejecutar_salome()
    return 0


if __name__ == "__main__":
    sys.exit(main())
