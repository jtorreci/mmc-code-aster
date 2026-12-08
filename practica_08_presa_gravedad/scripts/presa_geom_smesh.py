#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Geometría GEOM y mallas SMESH de la Práctica 8: presa de gravedad sobre cimiento rocoso.

Construye el dominio bidimensional en deformación plana (``D_PLAN``) de una
presa de gravedad de hormigón de altura H_d = 40.0 m, coronación b_c = 4.0 m
y base B = 28.0 m (paramento de aguas arriba vertical en x = 0 y talud de
aguas abajo 0.60) apoyada sobre un macizo rocoso de cimentación
(x en [-30.0, 60.0] m, y en [-30.0, 0.0] m), y genera las tres mallas MED
empleadas en las etapas progresivas de Code_Aster v16.5:

1. ``Mesh1_presa_sola.med`` (Etapa 1: base rígida empotrada).
   - Grupos: ``presa`` (FACE); ``base_presa``, ``paramento_aa`` (EDGE);
     ``coronacion`` (NODE en (0.0, 40.0, 0.0)).
2. ``Mesh1_presa_conforme.med`` (Etapa 2: bimaterial elástico lineal con
   cimiento rocoso deformable; partición conforme ``MakePartition``).
   - Grupos: ``presa``, ``cimiento`` (FACE); ``base_presa``, ``paramento_aa``,
     ``base_cimiento_inf``, ``laterales_cimiento`` (EDGE);
     ``coronacion`` (NODE).
3. ``Mesh1_presa_contacto.med`` (Etapa 3: contacto unilateral con fricción
   de Coulomb y subpresión; dos caras independientes concatenadas SIN fundir
   nodos en la interfaz ``base_presa`` / ``base_cimiento``).
   - Grupos: ``presa``, ``cimiento`` (FACE); ``base_presa`` (esclava, EDGE),
     ``base_cimiento`` (maestra, EDGE), ``paramento_aa``, ``base_cimiento_inf``,
     ``laterales_cimiento`` (EDGE); ``coronacion`` (NODE).

Compatibilidad Python 3.6.5 (Salome-Meca v2023): sin anotaciones PEP 585 ni
operador morsa. Todas las selecciones de grupos son estrictamente geométricas
por centroide y caja envolvente (nunca por índices internos de OpenCascade).

Ejecución:
- Verificación geométrica en Python puro (sin Salome-Meca):
  ``python3 presa_geom_smesh.py --verificar-geometria``
- Generación de las tres mallas en Salome-Meca (modo texto):
  ``salome -t presa_geom_smesh.py -- --out-dir /ruta/de/salida``
  (o definiendo la variable de entorno ``SALOME_OUT_DIR``).
"""

import argparse
import math
import os
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Parámetros geométricos y físicos en unidades SI
# ---------------------------------------------------------------------------
H_DAM = 40.0            # altura de la presa [m]
B_CREST = 4.0           # ancho de coronación [m]
B_BASE = 28.0           # ancho de base de la presa [m]
H_WATER = 39.0          # cota de lámina de agua aguas arriba [m]

X_CIM_MIN = -30.0       # límite aguas arriba del cimiento rocoso [m]
X_CIM_MAX = 60.0        # límite aguas abajo del cimiento rocoso [m]
Y_CIM_MIN = -30.0       # cota inferior del cimiento rocoso [m]
Y_BASE = 0.0            # cota de la interfaz presa-cimiento [m]

TOL_GEOM = 1.0e-5       # tolerancia de clasificación geométrica [m]

# Parámetros físicos para comprobación rápida del "número gordo"
G_ACCEL = 9.81          # aceleración de la gravedad [m/s2]
RHO_HORM = 2400.0       # densidad del hormigón [kg/m3]
RHO_ROCA = 2600.0       # densidad del macizo rocoso [kg/m3]
RHO_AGUA = 1000.0       # densidad del agua [kg/m3]
MU_CARACT = 0.95        # coeficiente de fricción característico roca-hormigón
MU_DISENO = 0.75        # coeficiente de fricción minorado de proyecto

# Polígonos en sentido antihorario (normal +Z)
VERTICES_PRESA = (
    (0.0, Y_BASE),
    (B_BASE, Y_BASE),
    (B_CREST, H_DAM),
    (0.0, H_DAM),
)  # type: Tuple[Tuple[float, float], ...]

# Se incluyen explícitamente (B_BASE, 0) y (0, 0) en el contorno superior del
# cimiento para aislar la arista exacta de contacto base_cimiento en [0, B].
VERTICES_CIMIENTO = (
    (X_CIM_MIN, Y_CIM_MIN),
    (X_CIM_MAX, Y_CIM_MIN),
    (X_CIM_MAX, Y_BASE),
    (B_BASE, Y_BASE),
    (0.0, Y_BASE),
    (X_CIM_MIN, Y_BASE),
)  # type: Tuple[Tuple[float, float], ...]

# ---------------------------------------------------------------------------
# Parámetros de mallado (malla ligera: resolución en Code_Aster < 20 s)
# ---------------------------------------------------------------------------
TAMANO_PRESA_MAX = 1.50         # tamaño máximo de triángulo en presa [m]
TAMANO_PRESA_MIN = 0.15         # tamaño mínimo en presa [m]
TAMANO_CIMIENTO_MAX = 3.00      # tamaño máximo en cimiento lejano [m]
TAMANO_CIMIENTO_MIN = 0.20      # tamaño mínimo en cimiento [m]

# En contacto CONTINUE conviene malla esclava (base_presa) ligeramente más fina
# que la maestra (base_cimiento): 56 segmentos (0.50 m) frente a 40 (0.70 m).
SEGMENTOS_BASE_PRESA = 56
SEGMENTOS_BASE_CIMIENTO = 40
SEGMENTOS_PARAMENTO_AA = 40
SEGMENTOS_CORONACION = 6
SEGMENTOS_PARAMENTO_AB = 40

# Nombres exactos de grupos consumidos por los .comm de Code_Aster
GRUPO_PRESA = "presa"
GRUPO_CIMIENTO = "cimiento"
GRUPO_BASE_PRESA = "base_presa"
GRUPO_BASE_CIMIENTO = "base_cimiento"
GRUPO_PARAMENTO_AA = "paramento_aa"
GRUPO_CORONACION_BORDE = "coronacion_borde"
GRUPO_PARAMENTO_AB = "paramento_ab"
GRUPO_BASE_CIMIENTO_INF = "base_cimiento_inf"
GRUPO_LATERALES_CIMIENTO = "laterales_cimiento"
GRUPO_TERRENO_LIBRE = "terreno_libre"
GRUPO_CORONACION = "coronacion"

# Nombres de los ficheros MED exportados
MED_PRESA_SOLA = "Mesh1_presa_sola.med"
MED_PRESA_CONFORME = "Mesh1_presa_conforme.med"
MED_PRESA_CONTACTO = "Mesh1_presa_contacto.med"


# ---------------------------------------------------------------------------
# Utilidades geométricas puras (ejecutables sin Salome-Meca)
# ---------------------------------------------------------------------------
def _area_poligono(vertices):
    # type: (Sequence[Tuple[float, float]]) -> float
    """Área orientada de un polígono simple mediante la fórmula del cordón."""
    total = 0.0
    n_verts = len(vertices)
    for idx in range(n_verts):
        x1, y1 = vertices[idx]
        x2, y2 = vertices[(idx + 1) % n_verts]
        total += x1 * y2 - x2 * y1
    return 0.5 * total


def _segmentos_de_poligono(vertices):
    # type: (Sequence[Tuple[float, float]]) -> List[Tuple[float, float, float, float, float, float]]
    """Devuelve (x_cdg, y_cdg, x_min, y_min, x_max, y_max) para cada lado."""
    res = []  # type: List[Tuple[float, float, float, float, float, float]]
    n_verts = len(vertices)
    for idx in range(n_verts):
        x1, y1 = vertices[idx]
        x2, y2 = vertices[(idx + 1) % n_verts]
        res.append((
            0.5 * (x1 + x2),
            0.5 * (y1 + y2),
            min(x1, x2),
            min(y1, y2),
            max(x1, x2),
            max(y1, y2),
        ))
    return res


def _cerca(valor, objetivo, tol=TOL_GEOM):
    # type: (float, float, float) -> bool
    return abs(valor - objetivo) <= tol


def clasificar_aristas_presa(candidatos):
    # type: (Sequence[Tuple[float, float, float, float, float, float]]) -> Dict[str, List[int]]
    """Clasifica las 4 aristas de la cara presa por centroide y BoundingBox."""
    familias = {
        GRUPO_BASE_PRESA: [],
        GRUPO_PARAMENTO_AA: [],
        GRUPO_CORONACION_BORDE: [],
        GRUPO_PARAMENTO_AB: [],
    }  # type: Dict[str, List[int]]
    for idx, (x_c, y_c, x0, y0, x1, y1) in enumerate(candidatos):
        if _cerca(y0, Y_BASE) and _cerca(y1, Y_BASE) and _cerca(x0, 0.0) and _cerca(x1, B_BASE):
            familias[GRUPO_BASE_PRESA].append(idx)
        elif _cerca(x0, 0.0) and _cerca(x1, 0.0) and _cerca(y0, Y_BASE) and _cerca(y1, H_DAM):
            familias[GRUPO_PARAMENTO_AA].append(idx)
        elif _cerca(y0, H_DAM) and _cerca(y1, H_DAM) and _cerca(x0, 0.0) and _cerca(x1, B_CREST):
            familias[GRUPO_CORONACION_BORDE].append(idx)
        elif _cerca(x0, B_CREST) and _cerca(x1, B_BASE) and _cerca(y0, Y_BASE) and _cerca(y1, H_DAM):
            familias[GRUPO_PARAMENTO_AB].append(idx)
        else:
            raise RuntimeError(
                "Arista de presa no clasificable: CDG=({:.4f}, {:.4f}), "
                "caja=({:.4f}, {:.4f}, {:.4f}, {:.4f}).".format(
                    x_c, y_c, x0, y0, x1, y1
                )
            )
    return familias


def clasificar_aristas_cimiento(candidatos):
    # type: (Sequence[Tuple[float, float, float, float, float, float]]) -> Dict[str, List[int]]
    """Clasifica las 6 aristas de la cara cimiento por centroide y BoundingBox."""
    familias = {
        GRUPO_BASE_CIMIENTO_INF: [],
        GRUPO_LATERALES_CIMIENTO: [],
        GRUPO_BASE_CIMIENTO: [],
        GRUPO_TERRENO_LIBRE: [],
    }  # type: Dict[str, List[int]]
    for idx, (x_c, y_c, x0, y0, x1, y1) in enumerate(candidatos):
        if _cerca(y0, Y_CIM_MIN) and _cerca(y1, Y_CIM_MIN):
            familias[GRUPO_BASE_CIMIENTO_INF].append(idx)
        elif (_cerca(x0, X_CIM_MIN) and _cerca(x1, X_CIM_MIN)) or (
            _cerca(x0, X_CIM_MAX) and _cerca(x1, X_CIM_MAX)
        ):
            familias[GRUPO_LATERALES_CIMIENTO].append(idx)
        elif _cerca(y0, Y_BASE) and _cerca(y1, Y_BASE):
            if _cerca(x0, 0.0) and _cerca(x1, B_BASE):
                familias[GRUPO_BASE_CIMIENTO].append(idx)
            elif (_cerca(x0, X_CIM_MIN) and _cerca(x1, 0.0)) or (
                _cerca(x0, B_BASE) and _cerca(x1, X_CIM_MAX)
            ):
                familias[GRUPO_TERRENO_LIBRE].append(idx)
            else:
                raise RuntimeError(
                    "Arista superior de cimiento inesperada: "
                    "caja=({:.4f}, {:.4f}, {:.4f}, {:.4f}).".format(
                        x0, y0, x1, y1
                    )
                )
        else:
            raise RuntimeError(
                "Arista de cimiento no clasificable: CDG=({:.4f}, {:.4f}), "
                "caja=({:.4f}, {:.4f}, {:.4f}, {:.4f}).".format(
                    x_c, y_c, x0, y0, x1, y1
                )
            )
    return familias


def clasificar_aristas_conforme(candidatos):
    # type: (Sequence[Tuple[float, float, float, float, float, float]]) -> Dict[str, List[int]]
    """Clasifica las 9 aristas del dominio particionado conforme (presa + cimiento)."""
    familias = {
        GRUPO_BASE_PRESA: [],
        GRUPO_PARAMENTO_AA: [],
        GRUPO_CORONACION_BORDE: [],
        GRUPO_PARAMENTO_AB: [],
        GRUPO_BASE_CIMIENTO_INF: [],
        GRUPO_LATERALES_CIMIENTO: [],
        GRUPO_TERRENO_LIBRE: [],
    }  # type: Dict[str, List[int]]
    for idx, (x_c, y_c, x0, y0, x1, y1) in enumerate(candidatos):
        if _cerca(y0, Y_CIM_MIN) and _cerca(y1, Y_CIM_MIN):
            familias[GRUPO_BASE_CIMIENTO_INF].append(idx)
        elif (_cerca(x0, X_CIM_MIN) and _cerca(x1, X_CIM_MIN)) or (
            _cerca(x0, X_CIM_MAX) and _cerca(x1, X_CIM_MAX)
        ):
            familias[GRUPO_LATERALES_CIMIENTO].append(idx)
        elif _cerca(y0, Y_BASE) and _cerca(y1, Y_BASE):
            if _cerca(x0, 0.0) and _cerca(x1, B_BASE):
                familias[GRUPO_BASE_PRESA].append(idx)
            elif (_cerca(x0, X_CIM_MIN) and _cerca(x1, 0.0)) or (
                _cerca(x0, B_BASE) and _cerca(x1, X_CIM_MAX)
            ):
                familias[GRUPO_TERRENO_LIBRE].append(idx)
            else:
                raise RuntimeError(
                    "Arista horizontal en y=0 no clasificable: "
                    "caja=({:.4f}, {:.4f}, {:.4f}, {:.4f}).".format(
                        x0, y0, x1, y1
                    )
                )
        elif _cerca(x0, 0.0) and _cerca(x1, 0.0) and _cerca(y0, Y_BASE) and _cerca(y1, H_DAM):
            familias[GRUPO_PARAMENTO_AA].append(idx)
        elif _cerca(y0, H_DAM) and _cerca(y1, H_DAM) and _cerca(x0, 0.0) and _cerca(x1, B_CREST):
            familias[GRUPO_CORONACION_BORDE].append(idx)
        elif _cerca(x0, B_CREST) and _cerca(x1, B_BASE) and _cerca(y0, Y_BASE) and _cerca(y1, H_DAM):
            familias[GRUPO_PARAMENTO_AB].append(idx)
        else:
            raise RuntimeError(
                "Arista del dominio conforme no clasificable: CDG=({:.4f}, {:.4f}), "
                "caja=({:.4f}, {:.4f}, {:.4f}, {:.4f}).".format(
                    x_c, y_c, x0, y0, x1, y1
                )
            )
    return familias


def verificar_geometria():
    # type: () -> Dict[str, float]
    """Valida cotas, áreas, clasificación topológica y equilibrio analítico."""
    talud_ab = (B_BASE - B_CREST) / H_DAM
    if not _cerca(talud_ab, 0.60, 1.0e-9):
        raise RuntimeError("El talud de aguas abajo ({:.4f}) difiere de 0.60.".format(talud_ab))

    area_presa = _area_poligono(VERTICES_PRESA)
    area_presa_esp = 0.5 * (B_CREST + B_BASE) * H_DAM
    if not _cerca(area_presa, area_presa_esp, 1.0e-6):
        raise RuntimeError("Área de la presa incoherente.")

    area_cimiento = _area_poligono(VERTICES_CIMIENTO)
    area_cimiento_esp = (X_CIM_MAX - X_CIM_MIN) * (Y_BASE - Y_CIM_MIN)
    if not _cerca(area_cimiento, area_cimiento_esp, 1.0e-6):
        raise RuntimeError("Área del cimiento incoherente.")

    # Verificación de clasificación geométrica de las tres topologías
    fam_presa = clasificar_aristas_presa(_segmentos_de_poligono(VERTICES_PRESA))
    for clave in (
        GRUPO_BASE_PRESA,
        GRUPO_PARAMENTO_AA,
        GRUPO_CORONACION_BORDE,
        GRUPO_PARAMENTO_AB,
    ):
        if len(fam_presa[clave]) != 1:
            raise RuntimeError("Recuento inválido en presa para '{}'.".format(clave))

    fam_cim = clasificar_aristas_cimiento(_segmentos_de_poligono(VERTICES_CIMIENTO))
    esperados_cim = {
        GRUPO_BASE_CIMIENTO_INF: 1,
        GRUPO_LATERALES_CIMIENTO: 2,
        GRUPO_BASE_CIMIENTO: 1,
        GRUPO_TERRENO_LIBRE: 2,
    }
    for clave, cuenta in esperados_cim.items():
        if len(fam_cim[clave]) != cuenta:
            raise RuntimeError("Recuento inválido en cimiento para '{}'.".format(clave))

    # Dominio conforme: unión sin duplicar la arista compartida base_presa
    segs_conf = list(_segmentos_de_poligono(VERTICES_PRESA))
    for seg in _segmentos_de_poligono(VERTICES_CIMIENTO):
        if not (_cerca(seg[3], Y_BASE) and _cerca(seg[5], Y_BASE) and _cerca(seg[2], 0.0) and _cerca(seg[4], B_BASE)):
            segs_conf.append(seg)
    fam_conf = clasificar_aristas_conforme(segs_conf)
    esperados_conf = {
        GRUPO_BASE_PRESA: 1,
        GRUPO_PARAMENTO_AA: 1,
        GRUPO_CORONACION_BORDE: 1,
        GRUPO_PARAMENTO_AB: 1,
        GRUPO_BASE_CIMIENTO_INF: 1,
        GRUPO_LATERALES_CIMIENTO: 2,
        GRUPO_TERRENO_LIBRE: 2,
    }
    for clave, cuenta in esperados_conf.items():
        if len(fam_conf[clave]) != cuenta:
            raise RuntimeError("Recuento inválido en conforme para '{}'.".format(clave))

    # Comprobación del corte MACR_LIGN_COUPE a y = 0.20 m
    y_corte = 0.20
    x_paramento_ab_corte = B_BASE - talud_ab * y_corte
    if 27.85 >= x_paramento_ab_corte:
        raise RuntimeError("El extremo x=27.85 m del corte excede la cara aguas abajo.")

    # Verificación rápida del equilibrio analítico (número gordo)
    gamma_c = RHO_HORM * G_ACCEL
    gamma_w = RHO_AGUA * G_ACCEL
    a_rect = B_CREST * H_DAM
    a_tri = 0.5 * (B_BASE - B_CREST) * H_DAM
    x_w = (a_rect * (0.5 * B_CREST) + a_tri * (B_CREST + (B_BASE - B_CREST) / 3.0)) / area_presa
    peso_w = gamma_c * area_presa
    empuje_fw = 0.5 * gamma_w * H_WATER * H_WATER
    u_0 = gamma_w * H_WATER
    subp_u = 0.5 * u_0 * B_BASE
    n_eff = peso_w - subp_u
    m_centro = -peso_w * (0.5 * B_BASE - x_w) + empuje_fw * (H_WATER / 3.0) + subp_u * (B_BASE / 6.0)
    sig_pie_aa_eff = -n_eff / B_BASE + 6.0 * m_centro / (B_BASE * B_BASE)
    sig_pie_ab_eff = -n_eff / B_BASE - 6.0 * m_centro / (B_BASE * B_BASE)
    fs_desl_caract = MU_CARACT * n_eff / empuje_fw
    fs_desl_diseno = MU_DISENO * n_eff / empuje_fw

    if sig_pie_aa_eff <= 0.0:
        raise RuntimeError("Bajo subpresión plena se esperaba tracción en pie aguas arriba.")
    if fs_desl_caract <= 1.15:
        raise RuntimeError(
            "FS de deslizamiento característico demasiado bajo ({:.3f}).".format(fs_desl_caract)
        )

    return {
        "altura_presa_m": H_DAM,
        "ancho_coronacion_m": B_CREST,
        "ancho_base_m": B_BASE,
        "talud_aguas_abajo": talud_ab,
        "altura_agua_m": H_WATER,
        "area_presa_m2": area_presa,
        "area_cimiento_m2": area_cimiento,
        "centroide_x_presa_m": x_w,
        "x_ab_en_corte_y02_m": x_paramento_ab_corte,
        "peso_W_kN_m": peso_w / 1.0e3,
        "empuje_Fw_kN_m": empuje_fw / 1.0e3,
        "subpresion_U_kN_m": subp_u / 1.0e3,
        "sigma_eff_pie_aa_kPa": sig_pie_aa_eff / 1.0e3,
        "sigma_eff_pie_ab_kPa": sig_pie_ab_eff / 1.0e3,
        "fs_deslizamiento_mu095": fs_desl_caract,
        "fs_deslizamiento_mu075": fs_desl_diseno,
        "aristas_presa": float(sum(len(v) for v in fam_presa.values())),
        "aristas_cimiento": float(sum(len(v) for v in fam_cim.values())),
        "aristas_conforme": float(sum(len(v) for v in fam_conf.values())),
    }


def imprimir_verificacion(datos):
    # type: (Dict[str, float]) -> None
    """Imprime un resumen claro de la verificación geométrica en consola."""
    print("=== Verificación geométrica: Práctica 8 (Presa de gravedad) ===")
    print(
        "  Presa: H = {:.2f} m, b_c = {:.2f} m, B = {:.2f} m, talud AB = {:.2f}, "
        "A = {:.1f} m2, x_W = {:.3f} m".format(
            datos["altura_presa_m"],
            datos["ancho_coronacion_m"],
            datos["ancho_base_m"],
            datos["talud_aguas_abajo"],
            datos["area_presa_m2"],
            datos["centroide_x_presa_m"],
        )
    )
    print(
        "  Cimiento: [{:.1f}, {:.1f}] x [{:.1f}, {:.1f}] m, A = {:.1f} m2".format(
            X_CIM_MIN, X_CIM_MAX, Y_CIM_MIN, Y_BASE, datos["area_cimiento_m2"]
        )
    )
    print(
        "  Aristas clasificadas: presa={:.0f}, cimiento={:.0f}, conforme={:.0f}".format(
            datos["aristas_presa"],
            datos["aristas_cimiento"],
            datos["aristas_conforme"],
        )
    )
    print(
        "  Corte MACR_LIGN_COUPE y=0.20 m: extremo aguas abajo x_AB = {:.2f} m "
        "(corte seguro hasta x=27.85 m)".format(datos["x_ab_en_corte_y02_m"])
    )
    print(
        "  Equilibrio (H_w={:.1f} m, subpresión plena): W={:.1f} kN/m, "
        "F_w={:.1f} kN/m, U={:.1f} kN/m".format(
            datos["altura_agua_m"],
            datos["peso_W_kN_m"],
            datos["empuje_Fw_kN_m"],
            datos["subpresion_U_kN_m"],
        )
    )
    print(
        "  Navier efectiva: pie AA = {:+.1f} kPa (tracción), pie AB = {:+.1f} kPa; "
        "FS_d(mu=0.95) = {:.2f}, FS_d(mu=0.75) = {:.2f}".format(
            datos["sigma_eff_pie_aa_kPa"],
            datos["sigma_eff_pie_ab_kPa"],
            datos["fs_deslizamiento_mu095"],
            datos["fs_deslizamiento_mu075"],
        )
    )
    print("VERIFICACION GEOMETRICA OK")


# ---------------------------------------------------------------------------
# Construcción GEOM y mallado SMESH (solo dentro de Salome-Meca v2023)
# ---------------------------------------------------------------------------
def _resolver_directorio_salida(out_dir_cli):
    # type: (Optional[str]) -> Path
    if out_dir_cli:
        carpeta = Path(out_dir_cli).expanduser().resolve()
    elif os.environ.get("SALOME_OUT_DIR"):
        carpeta = Path(os.environ["SALOME_OUT_DIR"]).expanduser().resolve()
    else:
        carpeta = Path(__file__).resolve().parent / "med"
    carpeta.mkdir(parents=True, exist_ok=True)
    return carpeta


def ejecutar_salome(out_dir_cli=None):
    # type: (Optional[str]) -> None
    """Genera las tres mallas MED de la Práctica 8 usando GEOM y SMESH."""
    import salome

    salome.salome_init()
    import GEOM  # noqa: F401
    import SMESH
    from salome.geom import geomBuilder
    from salome.smesh import smeshBuilder

    geompy = geomBuilder.New()
    smesh = smeshBuilder.New()

    verificar_geometria()
    carpeta_med = _resolver_directorio_salida(out_dir_cli)

    def _cara_desde_poligono(vertices):
        puntos = [geompy.MakeVertex(x, y, 0.0) for (x, y) in vertices]
        aristas = [
            geompy.MakeEdge(puntos[i], puntos[(i + 1) % len(puntos)])
            for i in range(len(puntos))
        ]
        contorno = geompy.MakeWire(aristas)
        return geompy.MakeFace(contorno, True)

    def _candidatos_aristas(forma):
        aristas = geompy.SubShapeAllSortedCentres(forma, geompy.ShapeType["EDGE"])
        candidatos = []
        for arista in aristas:
            x_c, y_c, _z_c = geompy.PointCoordinates(geompy.MakeCDG(arista))
            xmin, xmax, ymin, ymax, _zmin, _zmax = geompy.BoundingBox(arista)
            candidatos.append((x_c, y_c, xmin, ymin, xmax, ymax))
        return aristas, candidatos

    def _crear_grupo_aristas(forma, aristas, indices):
        grupo = geompy.CreateGroup(forma, geompy.ShapeType["EDGE"])
        geompy.UnionList(grupo, [aristas[i] for i in indices])
        return grupo

    def _buscar_vertice_coronacion(forma):
        for vertice in geompy.SubShapeAllSortedCentres(forma, geompy.ShapeType["VERTEX"]):
            x, y, _z = geompy.PointCoordinates(vertice)
            if _cerca(x, 0.0) and _cerca(y, H_DAM):
                grp = geompy.CreateGroup(forma, geompy.ShapeType["VERTEX"])
                geompy.AddObject(grp, geompy.GetSubShapeID(forma, vertice))
                return grp
        raise RuntimeError("No se encontró el vértice de coronación (0.0, 40.0, 0.0).")

    # -----------------------------------------------------------------------
    # 1. Malla de la presa aislada (Mesh1_presa_sola.med) — también esclava
    #    del modelo de contacto
    # -----------------------------------------------------------------------
    cara_presa = _cara_desde_poligono(VERTICES_PRESA)
    aristas_p, cand_p = _candidatos_aristas(cara_presa)
    fam_p = clasificar_aristas_presa(cand_p)

    grp_p_base = _crear_grupo_aristas(cara_presa, aristas_p, fam_p[GRUPO_BASE_PRESA])
    grp_p_aa = _crear_grupo_aristas(cara_presa, aristas_p, fam_p[GRUPO_PARAMENTO_AA])
    grp_p_cor_borde = _crear_grupo_aristas(
        cara_presa, aristas_p, fam_p[GRUPO_CORONACION_BORDE]
    )
    grp_p_ab = _crear_grupo_aristas(cara_presa, aristas_p, fam_p[GRUPO_PARAMENTO_AB])
    grp_p_cor_nodo = _buscar_vertice_coronacion(cara_presa)

    mesh_presa = smesh.Mesh(cara_presa, "Mesh_presa")
    algo_p = mesh_presa.Triangle(algo=smeshBuilder.NETGEN_1D2D)
    algo_p.SetMaxSize(TAMANO_PRESA_MAX)
    algo_p.SetMinSize(TAMANO_PRESA_MIN)

    mesh_presa.Segment(geom=grp_p_base).NumberOfSegments(SEGMENTOS_BASE_PRESA)
    mesh_presa.Segment(geom=grp_p_aa).NumberOfSegments(SEGMENTOS_PARAMENTO_AA)
    mesh_presa.Segment(geom=grp_p_cor_borde).NumberOfSegments(SEGMENTOS_CORONACION)
    mesh_presa.Segment(geom=grp_p_ab).NumberOfSegments(SEGMENTOS_PARAMENTO_AB)

    if not mesh_presa.Compute():
        raise RuntimeError("NETGEN_1D2D no pudo mallar la presa aislada.")

    mesh_presa.GroupOnGeom(cara_presa, GRUPO_PRESA, SMESH.FACE)
    mesh_presa.GroupOnGeom(grp_p_base, GRUPO_BASE_PRESA, SMESH.EDGE)
    mesh_presa.GroupOnGeom(grp_p_aa, GRUPO_PARAMENTO_AA, SMESH.EDGE)
    mesh_presa.GroupOnGeom(grp_p_cor_nodo, GRUPO_CORONACION, SMESH.NODE)

    ruta_sola = carpeta_med / MED_PRESA_SOLA
    mesh_presa.ExportMED(str(ruta_sola))
    print(
        "Malla 1 ({}): {} nodos, {} triángulos -> {}".format(
            MED_PRESA_SOLA, mesh_presa.NbNodes(), mesh_presa.NbTriangles(), ruta_sola
        )
    )

    # -----------------------------------------------------------------------
    # 2. Malla conforme bimaterial presa + cimiento (Mesh1_presa_conforme.med)
    # -----------------------------------------------------------------------
    cara_presa_conf = _cara_desde_poligono(VERTICES_PRESA)
    cara_cimiento_conf = _cara_desde_poligono(VERTICES_CIMIENTO)
    dominio_conf = geompy.MakePartition(
        [cara_cimiento_conf, cara_presa_conf],
        [cara_presa_conf],
        [],
        [],
        geompy.ShapeType["FACE"],
    )

    caras_conf = geompy.SubShapeAllSortedCentres(dominio_conf, geompy.ShapeType["FACE"])
    if len(caras_conf) != 2:
        raise RuntimeError(
            "La partición conforme debía tener 2 caras (tiene {}).".format(len(caras_conf))
        )
    cara_conf_presa = None
    cara_conf_cimiento = None
    for cara in caras_conf:
        _xc, yc, _zc = geompy.PointCoordinates(geompy.MakeCDG(cara))
        if yc > 0.0:
            cara_conf_presa = cara
        else:
            cara_conf_cimiento = cara
    if cara_conf_presa is None or cara_conf_cimiento is None:
        raise RuntimeError("No se pudieron identificar presa y cimiento por centroide.")

    aristas_conf, cand_conf = _candidatos_aristas(dominio_conf)
    fam_conf = clasificar_aristas_conforme(cand_conf)

    grp_c_base_p = _crear_grupo_aristas(
        dominio_conf, aristas_conf, fam_conf[GRUPO_BASE_PRESA]
    )
    grp_c_aa = _crear_grupo_aristas(
        dominio_conf, aristas_conf, fam_conf[GRUPO_PARAMENTO_AA]
    )
    grp_c_cor_borde = _crear_grupo_aristas(
        dominio_conf, aristas_conf, fam_conf[GRUPO_CORONACION_BORDE]
    )
    grp_c_ab = _crear_grupo_aristas(
        dominio_conf, aristas_conf, fam_conf[GRUPO_PARAMENTO_AB]
    )
    grp_c_base_inf = _crear_grupo_aristas(
        dominio_conf, aristas_conf, fam_conf[GRUPO_BASE_CIMIENTO_INF]
    )
    grp_c_lat = _crear_grupo_aristas(
        dominio_conf, aristas_conf, fam_conf[GRUPO_LATERALES_CIMIENTO]
    )
    grp_c_cor_nodo = _buscar_vertice_coronacion(dominio_conf)

    mesh_conf = smesh.Mesh(dominio_conf, "Mesh_conforme")
    algo_conf = mesh_conf.Triangle(algo=smeshBuilder.NETGEN_1D2D)
    algo_conf.SetMaxSize(TAMANO_CIMIENTO_MAX)
    algo_conf.SetMinSize(TAMANO_PRESA_MIN)

    mesh_conf.Segment(geom=grp_c_base_p).NumberOfSegments(SEGMENTOS_BASE_PRESA)
    mesh_conf.Segment(geom=grp_c_aa).NumberOfSegments(SEGMENTOS_PARAMENTO_AA)
    mesh_conf.Segment(geom=grp_c_cor_borde).NumberOfSegments(SEGMENTOS_CORONACION)
    mesh_conf.Segment(geom=grp_c_ab).NumberOfSegments(SEGMENTOS_PARAMENTO_AB)

    if not mesh_conf.Compute():
        raise RuntimeError("NETGEN_1D2D no pudo mallar el dominio conforme.")

    mesh_conf.GroupOnGeom(cara_conf_presa, GRUPO_PRESA, SMESH.FACE)
    mesh_conf.GroupOnGeom(cara_conf_cimiento, GRUPO_CIMIENTO, SMESH.FACE)
    mesh_conf.GroupOnGeom(grp_c_base_p, GRUPO_BASE_PRESA, SMESH.EDGE)
    mesh_conf.GroupOnGeom(grp_c_aa, GRUPO_PARAMENTO_AA, SMESH.EDGE)
    mesh_conf.GroupOnGeom(grp_c_base_inf, GRUPO_BASE_CIMIENTO_INF, SMESH.EDGE)
    mesh_conf.GroupOnGeom(grp_c_lat, GRUPO_LATERALES_CIMIENTO, SMESH.EDGE)
    mesh_conf.GroupOnGeom(grp_c_cor_nodo, GRUPO_CORONACION, SMESH.NODE)

    ruta_conf = carpeta_med / MED_PRESA_CONFORME
    mesh_conf.ExportMED(str(ruta_conf))
    print(
        "Malla 2 ({}): {} nodos, {} triángulos -> {}".format(
            MED_PRESA_CONFORME, mesh_conf.NbNodes(), mesh_conf.NbTriangles(), ruta_conf
        )
    )

    # -----------------------------------------------------------------------
    # 3. Malla no conforme para contacto unilateral (Mesh1_presa_contacto.med)
    #    Concatenación SIN fusión de nodos entre mesh_presa y mesh_cimiento
    # -----------------------------------------------------------------------
    cara_cimiento = _cara_desde_poligono(VERTICES_CIMIENTO)
    aristas_cim, cand_cim = _candidatos_aristas(cara_cimiento)
    fam_cim = clasificar_aristas_cimiento(cand_cim)

    grp_cim_base_inf = _crear_grupo_aristas(
        cara_cimiento, aristas_cim, fam_cim[GRUPO_BASE_CIMIENTO_INF]
    )
    grp_cim_lat = _crear_grupo_aristas(
        cara_cimiento, aristas_cim, fam_cim[GRUPO_LATERALES_CIMIENTO]
    )
    grp_cim_base = _crear_grupo_aristas(
        cara_cimiento, aristas_cim, fam_cim[GRUPO_BASE_CIMIENTO]
    )

    mesh_cimiento = smesh.Mesh(cara_cimiento, "Mesh_cimiento")
    algo_cim = mesh_cimiento.Triangle(algo=smeshBuilder.NETGEN_1D2D)
    algo_cim.SetMaxSize(TAMANO_CIMIENTO_MAX)
    algo_cim.SetMinSize(TAMANO_CIMIENTO_MIN)

    mesh_cimiento.Segment(geom=grp_cim_base).NumberOfSegments(SEGMENTOS_BASE_CIMIENTO)

    if not mesh_cimiento.Compute():
        raise RuntimeError("NETGEN_1D2D no pudo mallar el cimiento independiente.")

    mesh_cimiento.GroupOnGeom(cara_cimiento, GRUPO_CIMIENTO, SMESH.FACE)
    mesh_cimiento.GroupOnGeom(grp_cim_base, GRUPO_BASE_CIMIENTO, SMESH.EDGE)
    mesh_cimiento.GroupOnGeom(grp_cim_base_inf, GRUPO_BASE_CIMIENTO_INF, SMESH.EDGE)
    mesh_cimiento.GroupOnGeom(grp_cim_lat, GRUPO_LATERALES_CIMIENTO, SMESH.EDGE)

    # Concatenación preservando todos los grupos y SIN fusionar nodos en y = 0
    mesh_contacto = smesh.Concatenate(
        [mesh_presa.GetMesh(), mesh_cimiento.GetMesh()],
        True,
        False,
    )

    ruta_contacto = carpeta_med / MED_PRESA_CONTACTO
    mesh_contacto.ExportMED(str(ruta_contacto))
    print(
        "Malla 3 ({}): {} nodos, {} triángulos -> {}".format(
            MED_PRESA_CONTACTO,
            mesh_contacto.NbNodes(),
            mesh_contacto.NbTriangles(),
            ruta_contacto,
        )
    )

    if salome.sg.hasDesktop():
        geompy.addToStudy(dominio_conf, "presa_cimiento_conforme")
        salome.sg.updateObjBrowser()


def _construir_parser():
    # type: () -> argparse.ArgumentParser
    parser = argparse.ArgumentParser(
        description=(
            "Geometría y mallas MED de la Práctica 8 (presa de gravedad sobre "
            "cimiento rocoso). Compatible con Salome-Meca v2023 (Python 3.6.5)."
        )
    )
    parser.add_argument(
        "--verificar-geometria",
        action="store_true",
        help="valida cotas, áreas, clasificación geométrica y número gordo sin Salome",
    )
    parser.add_argument(
        "--out-dir",
        type=str,
        default=None,
        help="directorio de salida para los ficheros .med (por defecto SALOME_OUT_DIR o ./med)",
    )
    return parser


def main(argv=None):
    # type: (Optional[Sequence[str]]) -> int
    args, _desconocidos = _construir_parser().parse_known_args(argv)
    if args.verificar_geometria:
        datos = verificar_geometria()
        imprimir_verificacion(datos)
        return 0
    ejecutar_salome(out_dir_cli=args.out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
