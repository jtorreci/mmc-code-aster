# -*- coding: utf-8 -*-
"""Geometría GEOM y mallas SMESH de la Práctica 6: viga de hormigón armado.

Genera dos mallas MED reproducibles para el estudio progresivo de una viga
simplemente apoyada de hormigón armado (franja unitaria de ancho b = 1,0 m,
luz L = 6,0 m, canto total h = 0,50 m, recubrimiento mecánico d' = 0,05 m,
canto útil d = 0,45 m):

1. ``Mesh1_viga_1d.med`` (Etapa 1: viga 1D ``POU_D_E``):
   - Línea de luz L = 6,0 m dividida en dos tramos simétricos por el punto
     central (3,0; 0,0; 0,0), discretizada con 60 elementos ``SEG2``
     (dx = 0,10 m, 61 nodos).
   - Grupos: ``viga`` (EDGE), ``apoyo_izq``, ``apoyo_der``, ``centro`` (NODE).

2. ``Mesh1_viga_2d.med`` (Etapas 2, 3 y 4: 2D ``C_PLAN`` + ``2D_BARRE``):
   - Rectángulo [0, 6,0] x [0, 0,50] particionado conforme mediante la recta
     horizontal de la armadura (y = 0,05 m) y la sección central (x = 3,0 m),
     dando 4 subcaras rectangulares de exactamente 4 lados.
   - Malla estructurada uniforme ``QUAD4`` de 60 x 10 = 600 cuadrángulos
     (dx = 0,10 m, dy = 0,05 m, relación de aspecto 2,0, 671 nodos).
   - La armadura inferior ``armadura`` es un grupo de 60 elementos ``SEG2``
     embebidos a y = 0,05 m que comparten exactamente los mismos nodos que los
     elementos ``QUAD4`` de hormigón (adherencia perfecta sin elementos de
     contacto ni nodos duplicados).
   - Grupos: ``hormigon`` (FACE), ``armadura`` (EDGE), ``borde_sup`` (EDGE),
     ``apoyo_izq`` (NODE), ``apoyo_der`` (NODE), ``centro_inf`` (NODE),
     ``centro_arm`` (NODE).

Uso
---
Verificación geométrica fuera de Salome (Python 3 puro):

    python3 viga_ha_geom_smesh.py --verificar-geometria

Generación de mallas dentro de Salome-Meca v2023 (Python 3.6.5):

    salome -t viga_ha_geom_smesh.py
    SALOME_OUT_DIR=/ruta/salida salome -t viga_ha_geom_smesh.py
    salome -t viga_ha_geom_smesh.py args:--out-dir,/ruta/salida
"""

import argparse
import os
import sys
from pathlib import Path

# ---------------------------------------------------------------------------
# Parámetros geométricos y de mallado (unidades SI: metros)
# ---------------------------------------------------------------------------
L_VIGA = 6.0          # luz entre apoyos [m]
X_CENTRO = 3.0        # sección de centro de vano [m]
H_VIGA = 0.50         # canto total de la viga [m]
B_VIGA = 1.0          # ancho unitario (coherente con C_PLAN t = 1,0 m) [m]
D_PRIMA = 0.05        # recubrimiento mecánico inferior (eje armadura) [m]
D_UTIL = H_VIGA - D_PRIMA  # canto útil d = 0,45 m [m]
RHO_S = 0.008         # cuantía geométrica de armadura traccionada (0,8 %)
A_S = RHO_S * B_VIGA * D_UTIL  # área de acero por metro de ancho [m2/m]

TOL_GEOM = 1.0e-6     # tolerancia geométrica de selección [m]

# Discretización estructurada 60 x 10 (600 QUAD4, 671 nodos)
N_X_MITAD = 30        # divisiones por semivano [0, 3] y [3, 6] -> 60 en X
N_X_TOTAL = 2 * N_X_MITAD
N_Y_RECUB = 1         # divisiones en recubrimiento [0, 0,05] (dy = 0,05 m)
N_Y_ALMA = 9          # divisiones en núcleo [0,05, 0,50] (dy = 0,05 m)
N_Y_TOTAL = N_Y_RECUB + N_Y_ALMA

# Nombres exactos de ficheros MED y grupos exigidos por los ficheros .comm
FICHERO_MED_1D = "Mesh1_viga_1d.med"
FICHERO_MED_2D = "Mesh1_viga_2d.med"

GRUPO_VIGA_1D = "viga"
GRUPO_CENTRO_1D = "centro"

GRUPO_HORMIGON = "hormigon"
GRUPO_ARMADURA = "armadura"
GRUPO_BORDE_SUP = "borde_sup"
GRUPO_APOYO_IZQ = "apoyo_izq"
GRUPO_APOYO_DER = "apoyo_der"
GRUPO_CENTRO_INF = "centro_inf"
GRUPO_CENTRO_ARM = "centro_arm"


def mapear_caja(caja):
    """Convierte BoundingBox de Salome [Xmin, Xmax, Ymin, Ymax, Zmin, Zmax]
    a la tupla (x_min, y_min, x_max, y_max)."""
    x_min, x_max, y_min, y_max, _z_min, _z_max = caja
    return (x_min, y_min, x_max, y_max)


def clasificar_aristas_2d(candidatos):
    """Clasifica las 12 aristas del dominio 2D particionado por CDG y caja.

    ``candidatos`` es una secuencia de tuplas
    ``(x_cdg, y_cdg, x_min, y_min, x_max, y_max)``.
    Devuelve un diccionario con los índices de cada familia:

    - ``borde_sup``: 2 aristas horizontales en y = H_VIGA.
    - ``borde_inf``: 2 aristas horizontales en y = 0.
    - ``armadura``: 2 aristas horizontales internas en y = D_PRIMA.
    - ``vert_recub``: 3 aristas verticales en y en [0, D_PRIMA].
    - ``vert_alma``: 3 aristas verticales en y en [D_PRIMA, H_VIGA].
    """
    familias = {
        "borde_sup": [],
        "borde_inf": [],
        "armadura": [],
        "vert_recub": [],
        "vert_alma": [],
    }
    for indice, (x_cdg, y_cdg, x_0, y_0, x_1, y_1) in enumerate(candidatos):
        es_horizontal = abs(y_1 - y_0) <= TOL_GEOM and (x_1 - x_0) > TOL_GEOM
        es_vertical = abs(x_1 - x_0) <= TOL_GEOM and (y_1 - y_0) > TOL_GEOM
        if es_horizontal:
            if abs(y_cdg - H_VIGA) <= TOL_GEOM:
                familias["borde_sup"].append(indice)
            elif abs(y_cdg - D_PRIMA) <= TOL_GEOM:
                familias["armadura"].append(indice)
            elif abs(y_cdg) <= TOL_GEOM:
                familias["borde_inf"].append(indice)
            else:
                raise RuntimeError(
                    "Arista horizontal fuera de cotas esperadas: "
                    "y_cdg={:.6f}".format(y_cdg)
                )
        elif es_vertical:
            en_x_valido = (
                abs(x_cdg) <= TOL_GEOM
                or abs(x_cdg - X_CENTRO) <= TOL_GEOM
                or abs(x_cdg - L_VIGA) <= TOL_GEOM
            )
            if not en_x_valido:
                raise RuntimeError(
                    "Arista vertical fuera de abscisas esperadas: "
                    "x_cdg={:.6f}".format(x_cdg)
                )
            if y_0 >= -TOL_GEOM and y_1 <= D_PRIMA + TOL_GEOM:
                familias["vert_recub"].append(indice)
            elif y_0 >= D_PRIMA - TOL_GEOM and y_1 <= H_VIGA + TOL_GEOM:
                familias["vert_alma"].append(indice)
            else:
                raise RuntimeError(
                    "Arista vertical con rango y inesperado: "
                    "[{:.6f}, {:.6f}]".format(y_0, y_1)
                )
        else:
            raise RuntimeError(
                "Arista no alineada con los ejes XY: "
                "caja=({:.6f}, {:.6f}, {:.6f}, {:.6f})".format(x_0, y_0, x_1, y_1)
            )
    return familias


def clasificar_vertices_2d(coordenadas):
    """Identifica los vértices clave del dominio 2D por coordenadas exactas.

    ``coordenadas`` es una secuencia de tuplas ``(x, y, z)``.
    Devuelve un diccionario ``{nombre_grupo: indice}`` para:
    ``apoyo_izq``, ``apoyo_der``, ``centro_inf`` y ``centro_arm``.
    """
    objetivos = {
        GRUPO_APOYO_IZQ: (0.0, 0.0),
        GRUPO_APOYO_DER: (L_VIGA, 0.0),
        GRUPO_CENTRO_INF: (X_CENTRO, 0.0),
        GRUPO_CENTRO_ARM: (X_CENTRO, D_PRIMA),
    }
    encontrados = {}
    for indice, (x, y, _z) in enumerate(coordenadas):
        for nombre, (x_obj, y_obj) in objetivos.items():
            if abs(x - x_obj) <= TOL_GEOM and abs(y - y_obj) <= TOL_GEOM:
                if nombre in encontrados:
                    raise RuntimeError(
                        "Vértice duplicado para el grupo '{}'.".format(nombre)
                    )
                encontrados[nombre] = indice
    for nombre in objetivos:
        if nombre not in encontrados:
            raise RuntimeError(
                "No se ha localizado el vértice del grupo '{}'.".format(nombre)
            )
    return encontrados


def clasificar_vertices_1d(coordenadas):
    """Identifica los 3 vértices de la viga 1D por coordenadas exactas."""
    objetivos = {
        GRUPO_APOYO_IZQ: (0.0, 0.0),
        GRUPO_CENTRO_1D: (X_CENTRO, 0.0),
        GRUPO_APOYO_DER: (L_VIGA, 0.0),
    }
    encontrados = {}
    for indice, (x, y, _z) in enumerate(coordenadas):
        for nombre, (x_obj, y_obj) in objetivos.items():
            if abs(x - x_obj) <= TOL_GEOM and abs(y - y_obj) <= TOL_GEOM:
                encontrados[nombre] = indice
    for nombre in objetivos:
        if nombre not in encontrados:
            raise RuntimeError(
                "No se ha localizado el vértice 1D del grupo '{}'.".format(nombre)
            )
    return encontrados


def verificar_geometria():
    """Comprueba cotas, áreas, clasificación topológica y recuentos de malla.

    Se ejecuta íntegramente en Python 3 estándar (sin Salome) y levanta
    ``RuntimeError`` ante cualquier discrepancia.
    """
    if abs(L_VIGA - 6.0) > TOL_GEOM or abs(H_VIGA - 0.50) > TOL_GEOM:
        raise RuntimeError("Dimensiones principales L o H fuera de especificación.")
    if abs(D_PRIMA - 0.05) > TOL_GEOM or abs(D_UTIL - 0.45) > TOL_GEOM:
        raise RuntimeError("Recubrimiento d' o canto útil d fuera de especificación.")
    if abs(A_S - 3.60e-3) > 1.0e-9:
        raise RuntimeError("Área de armadura A_s distinta de 3,60e-3 m2/m.")

    # Verificación del orden de desempaquetado de BoundingBox
    caja_prueba = [0.0, 6.0, 0.0, 0.50, 0.0, 0.0]
    if mapear_caja(caja_prueba) != (0.0, 0.0, 6.0, 0.50):
        raise RuntimeError("Error en mapear_caja.")

    # Verificación de áreas de las 4 subcaras rectangulares
    area_recub_izq = X_CENTRO * D_PRIMA
    area_recub_der = (L_VIGA - X_CENTRO) * D_PRIMA
    area_alma_izq = X_CENTRO * D_UTIL
    area_alma_der = (L_VIGA - X_CENTRO) * D_UTIL
    area_total = area_recub_izq + area_recub_der + area_alma_izq + area_alma_der
    if abs(area_total - L_VIGA * H_VIGA) > TOL_GEOM:
        raise RuntimeError("La suma de áreas de subcaras no coincide con L*H.")

    # Verificación de los pasos de malla estructurada
    dx = L_VIGA / float(N_X_TOTAL)
    dy_recub = D_PRIMA / float(N_Y_RECUB)
    dy_alma = D_UTIL / float(N_Y_ALMA)
    if abs(dx - 0.10) > TOL_GEOM:
        raise RuntimeError("Paso longitudinal dx != 0,10 m.")
    if abs(dy_recub - 0.05) > TOL_GEOM or abs(dy_alma - 0.05) > TOL_GEOM:
        raise RuntimeError("Paso vertical dy no es uniforme de 0,05 m.")

    # Prueba sintética de clasificación de las 12 aristas del dominio 2D
    aristas_sinteticas = [
        # Horizontales (y = 0, y = 0,05, y = 0,50) en [0, 3] y [3, 6]
        (1.5, 0.0, 0.0, 0.0, 3.0, 0.0),
        (4.5, 0.0, 3.0, 0.0, 6.0, 0.0),
        (1.5, 0.05, 0.0, 0.05, 3.0, 0.05),
        (4.5, 0.05, 3.0, 0.05, 6.0, 0.05),
        (1.5, 0.50, 0.0, 0.50, 3.0, 0.50),
        (4.5, 0.50, 3.0, 0.50, 6.0, 0.50),
        # Verticales recubrimiento (x = 0, 3, 6) en [0, 0,05]
        (0.0, 0.025, 0.0, 0.0, 0.0, 0.05),
        (3.0, 0.025, 3.0, 0.0, 3.0, 0.05),
        (6.0, 0.025, 6.0, 0.0, 6.0, 0.05),
        # Verticales alma (x = 0, 3, 6) en [0,05, 0,50]
        (0.0, 0.275, 0.0, 0.05, 0.0, 0.50),
        (3.0, 0.275, 3.0, 0.05, 3.0, 0.50),
        (6.0, 0.275, 6.0, 0.05, 6.0, 0.50),
    ]
    familias = clasificar_aristas_2d(aristas_sinteticas)
    esperados = {
        "borde_sup": 2,
        "borde_inf": 2,
        "armadura": 2,
        "vert_recub": 3,
        "vert_alma": 3,
    }
    for clave, cuenta in esperados.items():
        if len(familias[clave]) != cuenta:
            raise RuntimeError(
                "Recuento inesperado en familia '{}': {} != {}".format(
                    clave, len(familias[clave]), cuenta
                )
            )

    # Prueba sintética de vértices 2D (9 vértices) y 1D (3 vértices)
    vertices_2d = [
        (x, y, 0.0)
        for x in (0.0, X_CENTRO, L_VIGA)
        for y in (0.0, D_PRIMA, H_VIGA)
    ]
    v2d = clasificar_vertices_2d(vertices_2d)
    if len(v2d) != 4:
        raise RuntimeError("No se clasificaron los 4 vértices clave 2D.")

    vertices_1d = [(0.0, 0.0, 0.0), (X_CENTRO, 0.0, 0.0), (L_VIGA, 0.0, 0.0)]
    v1d = clasificar_vertices_1d(vertices_1d)
    if len(v1d) != 3:
        raise RuntimeError("No se clasificaron los 3 vértices clave 1D.")

    resumen = {
        "L_m": L_VIGA,
        "h_m": H_VIGA,
        "b_m": B_VIGA,
        "d_prima_m": D_PRIMA,
        "d_util_m": D_UTIL,
        "A_s_m2": A_S,
        "area_total_m2": area_total,
        "dx_m": dx,
        "dy_m": dy_recub,
        "aspect_ratio": dx / dy_recub,
        "elem_1d_seg2": N_X_TOTAL,
        "nodos_1d": N_X_TOTAL + 1,
        "elem_2d_quad4": N_X_TOTAL * N_Y_TOTAL,
        "elem_2d_armadura": N_X_TOTAL,
        "elem_2d_borde_sup": N_X_TOTAL,
        "nodos_2d": (N_X_TOTAL + 1) * (N_Y_TOTAL + 1),
    }
    return resumen


def _construir_malla_1d(geompy, smesh, SMESH, carpeta_salida):
    """Construye y exporta ``Mesh1_viga_1d.med`` (60 SEG2, 61 nodos)."""
    p_izq = geompy.MakeVertex(0.0, 0.0, 0.0)
    p_cen = geompy.MakeVertex(X_CENTRO, 0.0, 0.0)
    p_der = geompy.MakeVertex(L_VIGA, 0.0, 0.0)

    e_izq = geompy.MakeEdge(p_izq, p_cen)
    e_der = geompy.MakeEdge(p_cen, p_der)
    viga_1d = geompy.MakeWire([e_izq, e_der])

    aristas = geompy.SubShapeAllSortedCentres(viga_1d, geompy.ShapeType["EDGE"])
    if len(aristas) != 2:
        raise RuntimeError(
            "La viga 1D debe tener 2 aristas (tiene {}).".format(len(aristas))
        )
    grp_viga = geompy.CreateGroup(viga_1d, geompy.ShapeType["EDGE"])
    geompy.UnionList(grp_viga, aristas)

    vertices = geompy.SubShapeAllSortedCentres(viga_1d, geompy.ShapeType["VERTEX"])
    coords = [geompy.PointCoordinates(v) for v in vertices]
    mapa_v = clasificar_vertices_1d(coords)

    grupos_v = {}
    for nombre, idx in mapa_v.items():
        grp = geompy.CreateGroup(viga_1d, geompy.ShapeType["VERTEX"])
        geompy.AddObject(grp, geompy.GetSubShapeID(viga_1d, vertices[idx]))
        grupos_v[nombre] = grp

    mesh_1d = smesh.Mesh(viga_1d, "Mesh1_viga_1d")
    seg = mesh_1d.Segment()
    seg.NumberOfSegments(N_X_MITAD)
    if not mesh_1d.Compute():
        raise RuntimeError("Error al mallar la viga 1D.")

    mesh_1d.GroupOnGeom(grp_viga, GRUPO_VIGA_1D, SMESH.EDGE)
    mesh_1d.GroupOnGeom(grupos_v[GRUPO_APOYO_IZQ], GRUPO_APOYO_IZQ, SMESH.NODE)
    mesh_1d.GroupOnGeom(grupos_v[GRUPO_APOYO_DER], GRUPO_APOYO_DER, SMESH.NODE)
    mesh_1d.GroupOnGeom(grupos_v[GRUPO_CENTRO_1D], GRUPO_CENTRO_1D, SMESH.NODE)

    if mesh_1d.NbEdges() != N_X_TOTAL or mesh_1d.NbNodes() != (N_X_TOTAL + 1):
        raise RuntimeError(
            "Malla 1D inesperada: {} aristas, {} nodos.".format(
                mesh_1d.NbEdges(), mesh_1d.NbNodes()
            )
        )

    ruta_1d = carpeta_salida / FICHERO_MED_1D
    mesh_1d.ExportMED(str(ruta_1d))
    return mesh_1d, ruta_1d


def _construir_malla_2d(geompy, smesh, smeshBuilder, SMESH, carpeta_salida):
    """Construye y exporta ``Mesh1_viga_2d.med`` (60x10 QUAD4 + 60 SEG2)."""
    # Rectángulo base [0, L] x [0, H] en el plano XY (z = 0)
    p0 = geompy.MakeVertex(0.0, 0.0, 0.0)
    p1 = geompy.MakeVertex(L_VIGA, 0.0, 0.0)
    p2 = geompy.MakeVertex(L_VIGA, H_VIGA, 0.0)
    p3 = geompy.MakeVertex(0.0, H_VIGA, 0.0)
    contorno = geompy.MakeWire([
        geompy.MakeEdge(p0, p1),
        geompy.MakeEdge(p1, p2),
        geompy.MakeEdge(p2, p3),
        geompy.MakeEdge(p3, p0),
    ])
    rectangulo = geompy.MakeFace(contorno, True)

    # Líneas de partición: armadura horizontal (y = d') y centro de vano (x = L/2)
    linea_arm = geompy.MakeEdge(
        geompy.MakeVertex(0.0, D_PRIMA, 0.0),
        geompy.MakeVertex(L_VIGA, D_PRIMA, 0.0),
    )
    linea_cen = geompy.MakeEdge(
        geompy.MakeVertex(X_CENTRO, 0.0, 0.0),
        geompy.MakeVertex(X_CENTRO, H_VIGA, 0.0),
    )

    dominio = geompy.MakePartition(
        [rectangulo], [linea_arm, linea_cen], [], [], geompy.ShapeType["FACE"]
    )

    # Comprobación y agrupación de las 4 subcaras de hormigón
    caras = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["FACE"])
    if len(caras) != 4:
        raise RuntimeError(
            "La partición 2D debe devolver 4 caras (devolvió {}).".format(len(caras))
        )
    grp_hormigon = geompy.CreateGroup(dominio, geompy.ShapeType["FACE"])
    geompy.UnionList(grp_hormigon, caras)

    # Clasificación determinista de las 12 aristas por CDG y BoundingBox
    aristas = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["EDGE"])
    if len(aristas) != 12:
        raise RuntimeError(
            "La partición 2D debe tener 12 aristas (tiene {}).".format(len(aristas))
        )
    candidatos = []
    for arista in aristas:
        x_cdg, y_cdg, _z_cdg = geompy.PointCoordinates(geompy.MakeCDG(arista))
        x_0, y_0, x_1, y_1 = mapear_caja(geompy.BoundingBox(arista))
        candidatos.append((x_cdg, y_cdg, x_0, y_0, x_1, y_1))
    familias = clasificar_aristas_2d(candidatos)

    def _crear_grupo_aristas(indices):
        grp = geompy.CreateGroup(dominio, geompy.ShapeType["EDGE"])
        geompy.UnionList(grp, [aristas[i] for i in indices])
        return grp

    grp_borde_sup = _crear_grupo_aristas(familias["borde_sup"])
    grp_armadura = _crear_grupo_aristas(familias["armadura"])
    grp_vert_recub = _crear_grupo_aristas(familias["vert_recub"])
    grp_vert_alma = _crear_grupo_aristas(familias["vert_alma"])

    # Clasificación determinista de los 4 vértices clave por coordenadas
    vertices = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["VERTEX"])
    coords_v = [geompy.PointCoordinates(v) for v in vertices]
    mapa_v = clasificar_vertices_2d(coords_v)

    grupos_v = {}
    for nombre, idx in mapa_v.items():
        grp = geompy.CreateGroup(dominio, geompy.ShapeType["VERTEX"])
        geompy.AddObject(grp, geompy.GetSubShapeID(dominio, vertices[idx]))
        grupos_v[nombre] = grp

    # Malla estructurada QUAD4: 30 segmentos por semivano horizontal,
    # 1 segmento vertical en recubrimiento y 9 segmentos verticales en el alma
    mesh_2d = smesh.Mesh(dominio, "Mesh1_viga_2d")
    mesh_2d.Quadrangle(algo=smeshBuilder.QUADRANGLE)

    seg_horiz = mesh_2d.Segment()
    seg_horiz.NumberOfSegments(N_X_MITAD)

    sub_recub = mesh_2d.Segment(geom=grp_vert_recub)
    sub_recub.NumberOfSegments(N_Y_RECUB)

    sub_alma = mesh_2d.Segment(geom=grp_vert_alma)
    sub_alma.NumberOfSegments(N_Y_ALMA)

    if not mesh_2d.Compute():
        raise RuntimeError("SMESH Quadrangle no ha podido mallar la viga 2D.")

    # Proyección de grupos al MED (nombres exactos para los ficheros .comm)
    mesh_2d.GroupOnGeom(grp_hormigon, GRUPO_HORMIGON, SMESH.FACE)
    mesh_2d.GroupOnGeom(grp_armadura, GRUPO_ARMADURA, SMESH.EDGE)
    mesh_2d.GroupOnGeom(grp_borde_sup, GRUPO_BORDE_SUP, SMESH.EDGE)
    mesh_2d.GroupOnGeom(grupos_v[GRUPO_APOYO_IZQ], GRUPO_APOYO_IZQ, SMESH.NODE)
    mesh_2d.GroupOnGeom(grupos_v[GRUPO_APOYO_DER], GRUPO_APOYO_DER, SMESH.NODE)
    mesh_2d.GroupOnGeom(grupos_v[GRUPO_CENTRO_INF], GRUPO_CENTRO_INF, SMESH.NODE)
    mesh_2d.GroupOnGeom(grupos_v[GRUPO_CENTRO_ARM], GRUPO_CENTRO_ARM, SMESH.NODE)

    n_quad_esp = N_X_TOTAL * N_Y_TOTAL
    n_nod_esp = (N_X_TOTAL + 1) * (N_Y_TOTAL + 1)
    if (
        mesh_2d.NbQuadrangles() != n_quad_esp
        or mesh_2d.NbTriangles() != 0
        or mesh_2d.NbNodes() != n_nod_esp
    ):
        raise RuntimeError(
            "Malla 2D inesperada: {} QUAD4, {} TRIA3, {} nodos "
            "(esperados: {} QUAD4, 0 TRIA3, {} nodos).".format(
                mesh_2d.NbQuadrangles(),
                mesh_2d.NbTriangles(),
                mesh_2d.NbNodes(),
                n_quad_esp,
                n_nod_esp,
            )
        )

    ruta_2d = carpeta_salida / FICHERO_MED_2D
    mesh_2d.ExportMED(str(ruta_2d))
    return mesh_2d, ruta_2d


def generar_en_salome(carpeta_salida):
    """Ejecuta la construcción GEOM + SMESH dentro del entorno Salome-Meca."""
    import salome

    salome.salome_init()

    import GEOM  # noqa: F401 - registro de tipos GEOM en Salome 9.x
    import SMESH
    from salome.geom import geomBuilder
    from salome.smesh import smeshBuilder

    geompy = geomBuilder.New()
    smesh = smeshBuilder.New()

    carpeta_salida.mkdir(parents=True, exist_ok=True)
    mesh_1d, ruta_1d = _construir_malla_1d(geompy, smesh, SMESH, carpeta_salida)
    mesh_2d, ruta_2d = _construir_malla_2d(
        geompy, smesh, smeshBuilder, SMESH, carpeta_salida
    )

    print(
        "Malla 1D exportada: {} ({} nodos, {} SEG2).".format(
            ruta_1d, mesh_1d.NbNodes(), mesh_1d.NbEdges()
        )
    )
    print(
        "Malla 2D exportada: {} ({} nodos, {} QUAD4, {} aristas).".format(
            ruta_2d,
            mesh_2d.NbNodes(),
            mesh_2d.NbQuadrangles(),
            mesh_2d.NbEdges(),
        )
    )
    print(
        "Grupos 2D: hormigon (FACE); armadura, borde_sup (EDGE); "
        "apoyo_izq, apoyo_der, centro_inf, centro_arm (NODE)."
    )

    if salome.sg.hasDesktop():
        salome.sg.updateObjBrowser()


def _parsear_argumentos(argv):
    """Analiza los argumentos CLI de forma tolerante a los parámetros de Salome."""
    parser = argparse.ArgumentParser(
        description=(
            "Generación de geometría y mallas MED (1D y 2D estructurada) "
            "para la Práctica 6: viga de hormigón armado a flexión."
        )
    )
    parser.add_argument(
        "--verificar-geometria",
        action="store_true",
        help="Ejecuta las comprobaciones geométricas en Python puro sin Salome.",
    )
    parser.add_argument(
        "--out-dir",
        type=str,
        default=None,
        help="Directorio de salida para los ficheros .med (alternativa a SALOME_OUT_DIR).",
    )
    args, _desconocidos = parser.parse_known_args(argv)
    return args


def main(argv=None):
    """Punto de entrada principal (verificación pura o ejecución en Salome)."""
    if argv is None:
        argv = sys.argv[1:]
    args = _parsear_argumentos(argv)

    resumen = verificar_geometria()
    if args.verificar_geometria:
        print("Verificación geométrica de la Práctica 6: OK")
        print(
            "  Viga: L = {:.2f} m, h = {:.2f} m, b = {:.2f} m, "
            "d' = {:.2f} m, d = {:.2f} m, A_s = {:.2f} cm2/m".format(
                resumen["L_m"],
                resumen["h_m"],
                resumen["b_m"],
                resumen["d_prima_m"],
                resumen["d_util_m"],
                resumen["A_s_m2"] * 1.0e4,
            )
        )
        print(
            "  Malla 1D prevista: {} SEG2, {} nodos (dx = {:.2f} m).".format(
                resumen["elem_1d_seg2"], resumen["nodos_1d"], resumen["dx_m"]
            )
        )
        print(
            "  Malla 2D prevista: {} QUAD4 ({} x {}), {} nodos, "
            "{} SEG2 en armadura, aspecto = {:.1f}.".format(
                resumen["elem_2d_quad4"],
                N_X_TOTAL,
                N_Y_TOTAL,
                resumen["nodos_2d"],
                resumen["elem_2d_armadura"],
                resumen["aspect_ratio"],
            )
        )
        return 0

    out_dir_str = args.out_dir or os.environ.get("SALOME_OUT_DIR")
    if out_dir_str:
        carpeta_salida = Path(out_dir_str).expanduser().resolve()
    else:
        carpeta_salida = Path(__file__).resolve().parent / "med"

    generar_en_salome(carpeta_salida)
    return 0


if __name__ == "__main__":
    sys.exit(main())
