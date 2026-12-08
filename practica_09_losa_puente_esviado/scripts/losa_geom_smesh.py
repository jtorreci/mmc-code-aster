# -*- coding: utf-8 -*-
"""Geometría GEOM y mallas SMESH de la Práctica 9: losa de puente esviado.

Construye la losa de tablero de puente esviado en el plano XY (z = 0) para
modelización con placas de Kirchhoff-Mindlin (``MODELISATION='DKT'``) y genera
dos mallas MED conformes:

1. ``Mesh1_losa_gruesa.med``: malla gruesa (~1.0 m) con vértices topológicos
   exactos en los 6 apoyos (``ap_i1``..``ap_d3``) y en el centro geométrico
   del vano (``centro``).
2. ``Mesh1_losa_fina.med``: malla fina (~0.40 m global, ~0.13 m en apoyos) con
   6 parches de capitel de 0.80 m x 0.80 m (paralelogramos alineados con el
   esviaje, enrasados con los bordes de estribo para evitar astillas)
   particionados de forma conforme sobre la losa (``pad_i1``..``pad_d3``),
   sus grupos de nodos completos (``npad_i1``..``npad_d3``) y los 6 nodos
   centrales exactos (``ap_i1``..``ap_d3``) más ``centro``.

Compatibilidad estricta con Python 3.6.5 (entorno Salome-Meca v2023).

Uso:
    python3 losa_geom_smesh.py --verificar-geometria
    salome -t losa_geom_smesh.py
    salome -t losa_geom_smesh.py -- --out-dir /ruta/salida
    SALOME_OUT_DIR=/ruta/salida salome -t losa_geom_smesh.py
"""

import argparse
import math
import os
import sys

# ---------------------------------------------------------------------------
# Parámetros geométricos en unidades SI (metros y grados)
# ---------------------------------------------------------------------------
L_VANO = 16.0             # luz longitudinal según X [m]
W_ANCHO = 10.0            # ancho transversal según Y [m]
ALPHA_DEG = 40.0          # ángulo de esviaje [grados]
ALPHA_RAD = math.radians(ALPHA_DEG)
TAN_ALPHA = math.tan(ALPHA_RAD)
COS_ALPHA = math.cos(ALPHA_RAD)
DX_ESVIAJE = W_ANCHO * TAN_ALPHA   # desplazamiento en X entre y=0 e y=W [m]
H_LOSA = 0.65             # canto constante de la losa [m]

# Posición de los 6 apoyos:
# Retranqueo longitudinal u_in = 0.40 m respecto a cada borde de estribo
# (u = x - y*tan(alpha)), de modo que cada parche de apoyo de 0.80 m x 0.80 m
# queda íntegramente contenido dentro del tablero y enrasado con el borde de
# estribo (sin franjas estrechas ni astillas geométricas).
# Posiciones transversales y = 2.5, 5.0, 7.5 m (voladizos laterales de 2.5 m,
# sección canónica de tablero de puente de carretera de 10 m de anchura que
# desarrolla levantamiento real en los apoyos centrales bajo carga uniforme).
PAD_LU = 0.80             # longitud del parche de capitel según X [m]
PAD_LY = 0.80             # anchura del parche de capitel según Y [m]
U_INSET = 0.5 * PAD_LU    # retranqueo del eje de apoyos = 0.40 m
Y_APOYOS = (2.5, 5.0, 7.5)

TOL_GEOM = 1.0e-4         # tolerancia geométrica de identificación [m]

# Parámetros de mallado SMESH (NETGEN_1D2D)
GRUESA_MAX = 1.00         # tamaño máximo de la malla gruesa [m]
GRUESA_MIN = 0.25         # tamaño mínimo de la malla gruesa [m]
FINA_MAX = 0.40           # tamaño máximo global de la malla fina [m]
FINA_MIN = 0.10           # tamaño mínimo global de la malla fina [m]
SEG_SEMI_PAD = 3          # divisiones 1D por semiarista (0.40 m -> ~0.133 m)

# Nombres exactos de los grupos MED esperados por los ficheros .comm
GRUPO_LOSA = "losa"
GRUPO_CENTRO = "centro"
NOMBRES_APOYOS = ("ap_i1", "ap_i2", "ap_i3", "ap_d1", "ap_d2", "ap_d3")
NOMBRES_PADS = ("pad_i1", "pad_i2", "pad_i3", "pad_d1", "pad_d2", "pad_d3")
NOMBRES_NPADS = ("npad_i1", "npad_i2", "npad_i3", "npad_d1", "npad_d2", "npad_d3")

FICHERO_MED_GRUESA = "Mesh1_losa_gruesa.med"
FICHERO_MED_FINA = "Mesh1_losa_fina.med"


def uv_a_xy(u_coord, y_coord):
    """Convierte coordenadas oblicuas (u, y) del paralelogramo a (x, y).

    La coordenada ``u = x - y * tan(alpha)`` varía en [0, L_VANO] y ``y`` en
    [0, W_ANCHO].
    """
    return (u_coord + y_coord * TAN_ALPHA, y_coord)


def xy_a_uv(x_coord, y_coord):
    """Convierte coordenadas cartesianas (x, y) a oblicuas (u, y)."""
    return (x_coord - y_coord * TAN_ALPHA, y_coord)


def vertices_tablero():
    """Devuelve los 4 vértices del tablero en sentido antihorario (normal +Z)."""
    return (
        uv_a_xy(0.0, 0.0),
        uv_a_xy(L_VANO, 0.0),
        uv_a_xy(L_VANO, W_ANCHO),
        uv_a_xy(0.0, W_ANCHO),
    )


def coordenadas_apoyos():
    """Devuelve diccionario {nombre_apoyo: (x, y, u, y_ap)} de los 6 apoyos."""
    datos = {}
    for idx, y_ap in enumerate(Y_APOYOS, 1):
        u_izq = U_INSET
        x_izq, _ = uv_a_xy(u_izq, y_ap)
        datos["ap_i{0}".format(idx)] = (x_izq, y_ap, u_izq, y_ap)

        u_der = L_VANO - U_INSET
        x_der, _ = uv_a_xy(u_der, y_ap)
        datos["ap_d{0}".format(idx)] = (x_der, y_ap, u_der, y_ap)
    return datos


def coordenada_centro():
    """Devuelve las coordenadas (x, y) del centro geométrico del tablero."""
    return uv_a_xy(0.5 * L_VANO, 0.5 * W_ANCHO)


def poligono_pad(u_centro, y_centro):
    """Devuelve los 4 vértices CCW de un parche de capitel (0.80 x 0.80 m)."""
    du = 0.5 * PAD_LU
    dy = 0.5 * PAD_LY
    return (
        uv_a_xy(u_centro - du, y_centro - dy),
        uv_a_xy(u_centro + du, y_centro - dy),
        uv_a_xy(u_centro + du, y_centro + dy),
        uv_a_xy(u_centro - du, y_centro + dy),
    )


def area_poligono(vertices):
    """Área orientada (fórmula del cordón) de un polígono plano en XY."""
    total = 0.0
    n_verts = len(vertices)
    for i in range(n_verts):
        x1, y1 = vertices[i]
        x2, y2 = vertices[(i + 1) % n_verts]
        total += x1 * y2 - x2 * y1
    return 0.5 * total


def clasificar_cara_en_pad(x_cent, y_cent, apoyos):
    """Devuelve el nombre del parche ``pad_*`` si el centroide cae dentro, o None."""
    u_c, y_c = xy_a_uv(x_cent, y_cent)
    du = 0.5 * PAD_LU
    dy = 0.5 * PAD_LY
    for nombre_ap, nombre_pad in zip(NOMBRES_APOYOS, NOMBRES_PADS):
        _xa, _ya, u_ap, y_ap = apoyos[nombre_ap]
        if abs(u_c - u_ap) <= du + TOL_GEOM and abs(y_c - y_ap) <= dy + TOL_GEOM:
            return nombre_pad
    return None


def arista_pertenece_a_pad(x_mid, y_mid, apoyos):
    """Indica si el punto medio de una arista cae sobre alguno de los 6 parches."""
    return clasificar_cara_en_pad(x_mid, y_mid, apoyos) is not None


def verificar_geometria():
    """Comprobación analítica pura (sin Salome) de cotas, áreas y parches."""
    verts = vertices_tablero()
    area_losa = area_poligono(verts)
    area_esperada = L_VANO * W_ANCHO
    if abs(area_losa - area_esperada) > 1.0e-6:
        raise RuntimeError(
            "Área del tablero incorrecta: {0:.6f} m2 != {1:.6f} m2".format(
                area_losa, area_esperada
            )
        )

    apoyos = coordenadas_apoyos()
    if len(apoyos) != 6:
        raise RuntimeError("Se esperaban exactamente 6 apoyos.")

    area_pad_esperada = PAD_LU * PAD_LY
    for nombre_ap, nombre_pad in zip(NOMBRES_APOYOS, NOMBRES_PADS):
        x_ap, y_ap, u_ap, _ = apoyos[nombre_ap]
        poly = poligono_pad(u_ap, y_ap)
        area_p = area_poligono(poly)
        if abs(area_p - area_pad_esperada) > 1.0e-6:
            raise RuntimeError(
                "Área del parche {0} incorrecta: {1:.6f} m2".format(
                    nombre_pad, area_p
                )
            )
        # Verificar contención íntegra dentro del paralelogramo [0, L] x [0, W]
        for vx, vy in poly:
            vu, vv = xy_a_uv(vx, vy)
            if vu < -1.0e-6 or vu > L_VANO + 1.0e-6:
                raise RuntimeError(
                    "Vértice de {0} fuera de [0, L]: u={1:.6f}".format(nombre_pad, vu)
                )
            if vv < -1.0e-6 or vv > W_ANCHO + 1.0e-6:
                raise RuntimeError(
                    "Vértice de {0} fuera de [0, W]: y={1:.6f}".format(nombre_pad, vv)
                )
        # Verificar que el centro del parche clasifica en su propio grupo
        if clasificar_cara_en_pad(x_ap, y_ap, apoyos) != nombre_pad:
            raise RuntimeError(
                "Clasificación incoherente en el centro de {0}".format(nombre_pad)
            )

    # Verificar que no haya solapes entre los 6 parches
    claves = list(NOMBRES_APOYOS)
    for i in range(len(claves)):
        for j in range(i + 1, len(claves)):
            _xi, _yi, ui, yi = apoyos[claves[i]]
            _xj, _yj, uj, yj = apoyos[claves[j]]
            if abs(ui - uj) < PAD_LU - 1.0e-6 and abs(yi - yj) < PAD_LY - 1.0e-6:
                raise RuntimeError(
                    "Solape detectado entre {0} y {1}".format(claves[i], claves[j])
                )

    xc, yc = coordenada_centro()
    if clasificar_cara_en_pad(xc, yc, apoyos) is not None:
        raise RuntimeError("El centro del vano no debe caer dentro de ningún parche.")

    # Distancias diagonales de diagnóstico
    xi3, yi3, _, _ = apoyos["ap_i3"]
    xd1, yd1, _, _ = apoyos["ap_d1"]
    xi1, yi1, _, _ = apoyos["ap_i1"]
    xd3, yd3, _, _ = apoyos["ap_d3"]
    l_diag_obt = math.hypot(xd1 - xi3, yd1 - yi3)
    l_diag_acu = math.hypot(xd3 - xi1, yd3 - yi1)
    if l_diag_obt >= l_diag_acu:
        raise RuntimeError("La diagonal obtusa debe ser más corta que la aguda.")

    return {
        "area_losa_m2": area_losa,
        "dx_esviaje_m": DX_ESVIAJE,
        "centro_xy": (xc, yc),
        "apoyos": apoyos,
        "area_pad_m2": area_pad_esperada,
        "l_diag_obtusa_m": l_diag_obt,
        "l_diag_aguda_m": l_diag_acu,
    }


def _imprimir_verificacion(info):
    """Muestra por stdout el resumen de la verificación geométrica."""
    print("Verificación geométrica de la Práctica 9 (losa de puente esviado): OK")
    print(
        "  Tablero: L = {0:.2f} m, W = {1:.2f} m, alpha = {2:.1f} deg, h = {3:.2f} m".format(
            L_VANO, W_ANCHO, ALPHA_DEG, H_LOSA
        )
    )
    print(
        "  Área tablero = {0:.2f} m2 | Desfase esviaje W*tan(alpha) = {1:.6f} m".format(
            info["area_losa_m2"], info["dx_esviaje_m"]
        )
    )
    xc, yc = info["centro_xy"]
    print("  Centro del vano: ({0:.6f}, {1:.6f}, 0.000000) m".format(xc, yc))
    print(
        "  Diagonal obtusa (ap_i3 -> ap_d1) = {0:.4f} m | "
        "Diagonal aguda (ap_i1 -> ap_d3) = {1:.4f} m".format(
            info["l_diag_obtusa_m"], info["l_diag_aguda_m"]
        )
    )
    print(
        "  Parches de capitel: 6 x ({0:.2f} x {1:.2f} m = {2:.2f} m2)".format(
            PAD_LU, PAD_LY, info["area_pad_m2"]
        )
    )
    for nombre in NOMBRES_APOYOS:
        x_ap, y_ap, u_ap, _ = info["apoyos"][nombre]
        print(
            "    {0}: x = {1:9.6f} m, y = {2:6.3f} m (u = {3:6.3f} m)".format(
                nombre, x_ap, y_ap, u_ap
            )
        )


# ---------------------------------------------------------------------------
# Construcción GEOM y mallado SMESH (importación diferida de Salome)
# ---------------------------------------------------------------------------
def _hacer_cara_poligono(geompy, vertices):
    """Construye una cara plana en z = 0 a partir de vértices CCW."""
    pts = [geompy.MakeVertex(x, y, 0.0) for (x, y) in vertices]
    aristas = [
        geompy.MakeEdge(pts[i], pts[(i + 1) % len(pts)])
        for i in range(len(pts))
    ]
    wire = geompy.MakeWire(aristas)
    return geompy.MakeFace(wire, True)


def _hacer_segmento(geompy, p1, p2):
    """Construye una arista recta entre p1=(x1,y1) y p2=(x2,y2) en z = 0."""
    v1 = geompy.MakeVertex(p1[0], p1[1], 0.0)
    v2 = geompy.MakeVertex(p2[0], p2[1], 0.0)
    return geompy.MakeEdge(v1, v2)


def _buscar_vertice(geompy, forma, x_obj, y_obj, etiqueta):
    """Localiza un vértice por coordenadas (x, y), nunca por índice interno."""
    for vert in geompy.SubShapeAllSortedCentres(forma, geompy.ShapeType["VERTEX"]):
        vx, vy, _vz = geompy.PointCoordinates(vert)
        if abs(vx - x_obj) <= TOL_GEOM and abs(vy - y_obj) <= TOL_GEOM:
            return vert
    raise RuntimeError(
        "No se encontró el vértice '{0}' en ({1:.6f}, {2:.6f}, 0.0).".format(
            etiqueta, x_obj, y_obj
        )
    )


def _crear_grupo_vertice(geompy, forma, vertice):
    """Crea un grupo GEOM de un único vértice."""
    grp = geompy.CreateGroup(forma, geompy.ShapeType["VERTEX"])
    geompy.AddObject(grp, geompy.GetSubShapeID(forma, vertice))
    return grp


def _construir_malla_gruesa(geompy, smesh, smeshBuilder, SMESH, ruta_salida):
    """Construye y exporta Mesh1_losa_gruesa.med (~1.0 m, apoyos puntuales)."""
    cara_base = _hacer_cara_poligono(geompy, vertices_tablero())

    # Líneas de partición limpias que convierten los 6 apoyos y 'centro' en
    # vértices topológicos exactos de sub-caras (garantía 100 % en NETGEN).
    herramientas = []
    for y_ap in Y_APOYOS:
        herramientas.append(
            _hacer_segmento(geompy, uv_a_xy(0.0, y_ap), uv_a_xy(L_VANO, y_ap))
        )
    for u_corte in (U_INSET, 0.5 * L_VANO, L_VANO - U_INSET):
        herramientas.append(
            _hacer_segmento(geompy, uv_a_xy(u_corte, 0.0), uv_a_xy(u_corte, W_ANCHO))
        )

    dominio = geompy.MakePartition(
        [cara_base], herramientas, [], [], geompy.ShapeType["FACE"]
    )
    caras = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["FACE"])
    if len(caras) != 16:
        raise RuntimeError(
            "Partición gruesa inesperada: {0} caras (se esperaban 16).".format(
                len(caras)
            )
        )

    grp_losa = geompy.CreateGroup(dominio, geompy.ShapeType["FACE"])
    geompy.UnionList(grp_losa, caras)

    apoyos = coordenadas_apoyos()
    grupos_nodos = {}
    for nombre in NOMBRES_APOYOS:
        xa, ya, _, _ = apoyos[nombre]
        v = _buscar_vertice(geompy, dominio, xa, ya, nombre)
        grupos_nodos[nombre] = _crear_grupo_vertice(geompy, dominio, v)

    xc, yc = coordenada_centro()
    v_centro = _buscar_vertice(geompy, dominio, xc, yc, GRUPO_CENTRO)
    grupos_nodos[GRUPO_CENTRO] = _crear_grupo_vertice(geompy, dominio, v_centro)

    malla = smesh.Mesh(dominio, "Mesh1_losa_gruesa")
    netgen = malla.Triangle(algo=smeshBuilder.NETGEN_1D2D)
    netgen.SetMaxSize(GRUESA_MAX)
    netgen.SetMinSize(GRUESA_MIN)

    if not malla.Compute():
        raise RuntimeError("NETGEN_1D2D falló al mallar la losa gruesa.")

    g_losa_m = malla.GroupOnGeom(grp_losa, GRUPO_LOSA, SMESH.FACE)
    if g_losa_m.Size() == 0:
        raise RuntimeError("El grupo de caras 'losa' en malla gruesa está vacío.")

    for nombre, grp_v in grupos_nodos.items():
        g_n = malla.GroupOnGeom(grp_v, nombre, SMESH.NODE)
        if g_n.Size() != 1:
            raise RuntimeError(
                "El grupo de nodo '{0}' (gruesa) tiene {1} nodos (se esperaba 1).".format(
                    nombre, g_n.Size()
                )
            )

    ruta_med = os.path.join(ruta_salida, FICHERO_MED_GRUESA)
    malla.ExportMED(ruta_med)
    return malla, ruta_med


def _construir_malla_fina(geompy, smesh, smeshBuilder, SMESH, ruta_salida):
    """Construye y exporta Mesh1_losa_fina.med con los 6 parches de capitel."""
    cara_base = _hacer_cara_poligono(geompy, vertices_tablero())
    apoyos = coordenadas_apoyos()

    # Herramientas de partición:
    # 1) Los 6 contornos cerrados de parche (0.80 x 0.80 m) + su cruz interna
    #    que convierte el centro de cada parche (ap_i1..ap_d3) en vértice exacto.
    # 2) Cruz central en (u = L/2, y = W/2) para fijar el vértice 'centro'.
    herramientas = []
    du = 0.5 * PAD_LU
    dy = 0.5 * PAD_LY
    for nombre in NOMBRES_APOYOS:
        _, _, u_ap, y_ap = apoyos[nombre]
        cara_pad = _hacer_cara_poligono(geompy, poligono_pad(u_ap, y_ap))
        herramientas.append(cara_pad)
        herramientas.append(
            _hacer_segmento(
                geompy, uv_a_xy(u_ap - du, y_ap), uv_a_xy(u_ap + du, y_ap)
            )
        )
        herramientas.append(
            _hacer_segmento(
                geompy, uv_a_xy(u_ap, y_ap - dy), uv_a_xy(u_ap, y_ap + dy)
            )
        )

    # Eje medio longitudinal y transversal completo (fija 'centro' sin aristas sueltas)
    herramientas.append(
        _hacer_segmento(
            geompy, uv_a_xy(0.5 * L_VANO, 0.0), uv_a_xy(0.5 * L_VANO, W_ANCHO)
        )
    )
    herramientas.append(
        _hacer_segmento(
            geompy,
            uv_a_xy(PAD_LU, 0.5 * W_ANCHO),
            uv_a_xy(L_VANO - PAD_LU, 0.5 * W_ANCHO),
        )
    )

    dominio = geompy.MakePartition(
        [cara_base], herramientas, [], [], geompy.ShapeType["FACE"]
    )
    caras = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["FACE"])

    # Clasificación determinista de caras por centroide (nunca por índice)
    grp_losa = geompy.CreateGroup(dominio, geompy.ShapeType["FACE"])
    geompy.UnionList(grp_losa, caras)

    caras_por_pad = {}
    for nombre_pad in NOMBRES_PADS:
        caras_por_pad[nombre_pad] = []

    for cara in caras:
        cdg = geompy.MakeCDG(cara)
        cx, cy, _cz = geompy.PointCoordinates(cdg)
        etiqueta = clasificar_cara_en_pad(cx, cy, apoyos)
        if etiqueta is not None:
            caras_por_pad[etiqueta].append(cara)

    grupos_pads = {}
    for nombre_pad in NOMBRES_PADS:
        lista_c = caras_por_pad[nombre_pad]
        if len(lista_c) != 4:
            raise RuntimeError(
                "El parche '{0}' tiene {1} sub-caras (se esperaban 4 cuadrantes).".format(
                    nombre_pad, len(lista_c)
                )
            )
        grp_p = geompy.CreateGroup(dominio, geompy.ShapeType["FACE"])
        geompy.UnionList(grp_p, lista_c)
        grupos_pads[nombre_pad] = grp_p

    # Grupo auxiliar de aristas de los 6 parches para refinamiento local 1D
    aristas_pad = []
    for arista in geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["EDGE"]):
        cdg_e = geompy.MakeCDG(arista)
        ex, ey, _ez = geompy.PointCoordinates(cdg_e)
        if arista_pertenece_a_pad(ex, ey, apoyos):
            aristas_pad.append(arista)
    if not aristas_pad:
        raise RuntimeError("No se localizaron aristas de parches para refinamiento.")
    grp_aristas_pads = geompy.CreateGroup(dominio, geompy.ShapeType["EDGE"])
    geompy.UnionList(grp_aristas_pads, aristas_pad)

    # Vértices exactos de apoyos y centro
    grupos_nodos = {}
    for nombre in NOMBRES_APOYOS:
        xa, ya, _, _ = apoyos[nombre]
        v = _buscar_vertice(geompy, dominio, xa, ya, nombre)
        grupos_nodos[nombre] = _crear_grupo_vertice(geompy, dominio, v)

    xc, yc = coordenada_centro()
    v_centro = _buscar_vertice(geompy, dominio, xc, yc, GRUPO_CENTRO)
    grupos_nodos[GRUPO_CENTRO] = _crear_grupo_vertice(geompy, dominio, v_centro)

    # Mallado NETGEN_1D2D con sub-malla 1D en todas las aristas de los parches
    malla = smesh.Mesh(dominio, "Mesh1_losa_fina")
    netgen = malla.Triangle(algo=smeshBuilder.NETGEN_1D2D)
    netgen.SetMaxSize(FINA_MAX)
    netgen.SetMinSize(FINA_MIN)

    seg_pads = malla.Segment(geom=grp_aristas_pads)
    seg_pads.NumberOfSegments(SEG_SEMI_PAD)

    if not malla.Compute():
        raise RuntimeError("NETGEN_1D2D falló al mallar la losa fina.")

    # Proyección de grupos a SMESH
    g_losa_m = malla.GroupOnGeom(grp_losa, GRUPO_LOSA, SMESH.FACE)
    if g_losa_m.Size() == 0:
        raise RuntimeError("El grupo 'losa' en malla fina está vacío.")

    for nombre_pad, nombre_npad in zip(NOMBRES_PADS, NOMBRES_NPADS):
        g_pf = malla.GroupOnGeom(grupos_pads[nombre_pad], nombre_pad, SMESH.FACE)
        g_pn = malla.GroupOnGeom(grupos_pads[nombre_pad], nombre_npad, SMESH.NODE)
        if g_pf.Size() < 8 or g_pn.Size() < 9:
            raise RuntimeError(
                "Parche '{0}' demasiado grueso: {1} caras, {2} nodos.".format(
                    nombre_pad, g_pf.Size(), g_pn.Size()
                )
            )

    for nombre, grp_v in grupos_nodos.items():
        g_n = malla.GroupOnGeom(grp_v, nombre, SMESH.NODE)
        if g_n.Size() != 1:
            raise RuntimeError(
                "El grupo de nodo '{0}' (fina) tiene {1} nodos (se esperaba 1).".format(
                    nombre, g_n.Size()
                )
            )

    ruta_med = os.path.join(ruta_salida, FICHERO_MED_FINA)
    malla.ExportMED(ruta_med)
    return malla, ruta_med


def ejecutar_salome(ruta_salida):
    """Inicializa Salome y genera ambas mallas MED en ruta_salida."""
    import salome

    salome.salome_init()
    import GEOM  # noqa: F401
    import SMESH
    from salome.geom import geomBuilder
    from salome.smesh import smeshBuilder

    geompy = geomBuilder.New()
    smesh = smeshBuilder.New()

    if not os.path.isdir(ruta_salida):
        os.makedirs(ruta_salida)

    m_gruesa, r_gruesa = _construir_malla_gruesa(
        geompy, smesh, smeshBuilder, SMESH, ruta_salida
    )
    print(
        "Malla gruesa: {0} nodos, {1} triángulos -> {2}".format(
            m_gruesa.NbNodes(), m_gruesa.NbTriangles(), r_gruesa
        )
    )

    m_fina, r_fina = _construir_malla_fina(
        geompy, smesh, smeshBuilder, SMESH, ruta_salida
    )
    print(
        "Malla fina:   {0} nodos, {1} triángulos -> {2}".format(
            m_fina.NbNodes(), m_fina.NbTriangles(), r_fina
        )
    )

    if salome.sg.hasDesktop():
        salome.sg.updateObjBrowser()


def _parse_args(argv):
    parser = argparse.ArgumentParser(
        description="Geometría y mallas MED de la Práctica 9 (losa de puente esviado)."
    )
    parser.add_argument(
        "--verificar-geometria",
        action="store_true",
        help="Ejecuta comprobaciones geométricas puras en Python sin Salome.",
    )
    parser.add_argument(
        "--out-dir",
        default=None,
        help="Directorio de salida de los ficheros .med (o variable SALOME_OUT_DIR).",
    )
    # parse_known_args tolera argumentos internos que pasa `salome -t`
    args, _ = parser.parse_known_args(argv)
    return args


def main(argv=None):
    args = _parse_args(sys.argv[1:] if argv is None else argv)
    info = verificar_geometria()

    if args.verificar_geometria:
        _imprimir_verificacion(info)
        return 0

    out_dir = args.out_dir or os.environ.get("SALOME_OUT_DIR")
    if not out_dir:
        out_dir = os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "med"
        )
    ejecutar_salome(out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
