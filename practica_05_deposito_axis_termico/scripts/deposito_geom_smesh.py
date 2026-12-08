# -*- coding: utf-8 -*-
"""Geometria GEOM y malla SMESH de la Practica 5: deposito cilindrico axisimetrico.

Construye el dominio 2D axisimetrico (``MODELISATION='AXIS'`` en Code_Aster,
donde el eje de simetria es siempre ``X = 0``, ``x = r`` es la coordenada
radial e ``y = z`` es la cota vertical) de la pared cilindrica de un deposito
de hormigon armado:

- Radio interior: ``R_i = 6.0 m``
- Espesor de pared: ``e = 0.30 m`` (``x`` en ``[6.0, 6.30] m``, radio medio
  ``R = 6.15 m``)
- Altura de pared: ``H = 5.0 m`` (``y`` en ``[0.0, 5.0] m``)

Malla estructurada ``QUAD4`` (``Quadrangle`` + ``Wire Discretisation``):

- ``NX_ESPESOR = 6`` elementos en el espesor (``dx = 0.05 m``) para capturar
  con precision la flexion de borde y el gradiente termico transversal.
- ``NY_ALTURA = 50`` elementos en altura (``dy = 0.10 m``), razon de aspecto
  ``dy / dx = 2.0``.
- Total: ``300`` elementos ``QUAD4`` y ``357`` nodos.

Grupos de malla exportados a ``Mesh1_deposito.med``:

- ``pared``      (``SMESH.FACE``): cara completa de la pared cilindrica.
- ``base``       (``SMESH.EDGE``): arista inferior ``y = 0.0 m``.
- ``coronacion`` (``SMESH.EDGE``): arista superior ``y = 5.0 m``.
- ``cara_int``   (``SMESH.EDGE``): paramento interior ``x = 6.0 m``.
- ``cara_ext``   (``SMESH.EDGE``): paramento exterior ``x = 6.30 m``.
- ``pie_int``    (``SMESH.NODE``): vertice interior de base ``(6.0, 0.0, 0.0)``.
- ``pie_ext``    (``SMESH.NODE``): vertice exterior de base ``(6.30, 0.0, 0.0)``.
- ``media_ext``  (``SMESH.NODE``): nodo a media altura en cara exterior
  ``(6.30, 2.50, 0.0)`` para series temporales de relajacion por fluencia.

Uso:
    # Verificacion geometrica en Python estandar (fuera de Salome):
    python3 deposito_geom_smesh.py --verificar-geometria

    # Generacion de malla en modo texto dentro de Salome-Meca v2023 (Python 3.6):
    salome -t deposito_geom_smesh.py
    SALOME_OUT_DIR=/ruta/salida salome -t deposito_geom_smesh.py
    salome -t deposito_geom_smesh.py args:--out-dir,/ruta/salida
"""

import argparse
import math
import os
import sys

# ---------------------------------------------------------------------------
# Parametros geometricos y de mallado (unidades SI: metros).
# Compatibles 100 % con Python 3.6.5 (entorno Salome-Meca v2023).
# ---------------------------------------------------------------------------
R_INT = 6.0             # radio interior del deposito [m]
ESPESOR = 0.30          # espesor de la pared de hormigon [m]
R_EXT = R_INT + ESPESOR # radio exterior del deposito [m] (= 6.30 m)
R_MEDIO = R_INT + 0.5 * ESPESOR  # radio medio de la lamina [m] (= 6.15 m)
ALTURA = 5.0            # altura de la pared cilindrica [m]
TOL_GEOM = 1.0e-6       # tolerancia geometrica para clasificacion [m]

# Discretizacion estructurada QUAD4
NX_ESPESOR = 6          # elementos a traves del espesor e
NY_ALTURA = 50          # elementos a lo largo de la altura H (par -> nodo exacto en H/2)

# Poligono de la seccion meridiana (sentido antihorario en plano XY, z = 0)
VERTICES_PARED = (
    (R_INT, 0.0),
    (R_EXT, 0.0),
    (R_EXT, ALTURA),
    (R_INT, ALTURA),
)

# Nombres exactos de los grupos esperados por los ficheros .comm
GRUPO_PARED = "pared"
GRUPO_BASE = "base"
GRUPO_CORONACION = "coronacion"
GRUPO_CARA_INT = "cara_int"
GRUPO_CARA_EXT = "cara_ext"
GRUPO_PIE_INT = "pie_int"
GRUPO_PIE_EXT = "pie_ext"
GRUPO_MEDIA_EXT = "media_ext"

# Grupo GEOM auxiliar para asignar la discretizacion vertical (no se exporta)
GRUPO_AUX_VERTICALES = "aux_aristas_verticales"

FICHERO_MED = "Mesh1_deposito.med"


def _area_poligono(vertices):
    """Calcula el area con signo de un poligono simple 2D (formula de Gauss)."""
    total = 0.0
    n = len(vertices)
    for i in range(n):
        x1, y1 = vertices[i]
        x2, y2 = vertices[(i + 1) % n]
        total += x1 * y2 - x2 * y1
    return 0.5 * total


def verificar_geometria():
    """Comprueba cotas, hipotesis axisimetricas y parametros de malla sin Salome.

    Devuelve un diccionario con las magnitudes geometricas y de discretizacion
    verificadas; lanza RuntimeError ante cualquier incoherencia.
    """
    if R_INT <= 0.0:
        raise RuntimeError(
            "En modelizacion AXIS todas las coordenadas X deben ser >= 0 "
            "(R_INT = {0}).".format(R_INT)
        )
    if abs((R_EXT - R_INT) - ESPESOR) > TOL_GEOM:
        raise RuntimeError("Incoherencia entre R_INT, R_EXT y ESPESOR.")
    if abs(R_MEDIO - 6.15) > TOL_GEOM:
        raise RuntimeError("Radio medio esperado 6.15 m, obtenido {0}.".format(R_MEDIO))
    if abs(ALTURA - 5.0) > TOL_GEOM:
        raise RuntimeError("Altura esperada 5.0 m, obtenida {0}.".format(ALTURA))

    area_pol = _area_poligono(VERTICES_PARED)
    area_esp = ESPESOR * ALTURA
    if abs(area_pol - area_esp) > TOL_GEOM:
        raise RuntimeError(
            "Area del poligono ({0}) distinta de e*H ({1}).".format(area_pol, area_esp)
        )

    if NX_ESPESOR < 4:
        raise RuntimeError("Se requieren al menos 4 elementos en el espesor.")
    if NY_ALTURA < 10 or (NY_ALTURA % 2) != 0:
        raise RuntimeError(
            "NY_ALTURA debe ser par y >= 10 para garantizar nodo exacto en y = H/2."
        )

    dx = ESPESOR / float(NX_ESPESOR)
    dy = ALTURA / float(NY_ALTURA)
    aspect_ratio = max(dx, dy) / min(dx, dy)
    n_elem = NX_ESPESOR * NY_ALTURA
    n_nodos = (NX_ESPESOR + 1) * (NY_ALTURA + 1)
    volumen_hormigon = math.pi * (R_EXT ** 2 - R_INT ** 2) * ALTURA
    volumen_agua = math.pi * (R_INT ** 2) * ALTURA
    esbeltez_r_e = R_MEDIO / ESPESOR

    return {
        "r_int_m": R_INT,
        "espesor_m": ESPESOR,
        "r_ext_m": R_EXT,
        "r_medio_m": R_MEDIO,
        "altura_m": ALTURA,
        "area_meridiana_m2": area_pol,
        "volumen_hormigon_m3": volumen_hormigon,
        "volumen_agua_m3": volumen_agua,
        "relacion_R_e": esbeltez_r_e,
        "nx_espesor": NX_ESPESOR,
        "ny_altura": NY_ALTURA,
        "dx_m": dx,
        "dy_m": dy,
        "razon_aspecto": aspect_ratio,
        "n_elem_quad4": n_elem,
        "n_nodos": n_nodos,
        "nodo_pie_int": (R_INT, 0.0, 0.0),
        "nodo_pie_ext": (R_EXT, 0.0, 0.0),
        "nodo_media_ext": (R_EXT, 0.5 * ALTURA, 0.0),
    }


def _resolver_directorio_salida(out_dir_cli):
    """Determina la carpeta de salida para el fichero MED."""
    if out_dir_cli:
        ruta = os.path.abspath(out_dir_cli)
    else:
        env_dir = os.environ.get("SALOME_OUT_DIR", "").strip()
        if env_dir:
            ruta = os.path.abspath(env_dir)
        else:
            ruta = os.path.join(os.path.dirname(os.path.abspath(__file__)), "med")
    if not os.path.isdir(ruta):
        os.makedirs(ruta)
    return ruta


def construir_y_mallar_salome(out_dir_cli=None):
    """Construye geometria, grupos deterministas, malla QUAD4 y exporta MED."""
    import salome

    salome.salome_init()

    import GEOM  # noqa: F401
    import SMESH
    from salome.geom import geomBuilder
    from salome.smesh import smeshBuilder

    geompy = geomBuilder.New()
    smesh = smeshBuilder.New()

    # --- 1. Geometria: rectangulo meridiano [R_INT, R_EXT] x [0, ALTURA] ----
    puntos = [geompy.MakeVertex(x, y, 0.0) for (x, y) in VERTICES_PARED]
    aristas = []
    n_v = len(puntos)
    for i in range(n_v):
        aristas.append(geompy.MakeEdge(puntos[i], puntos[(i + 1) % n_v]))
    contorno = geompy.MakeWire(aristas)
    dominio = geompy.MakeFaceWires([contorno], 1)

    geompy.addToStudy(dominio, "Pared_Deposito")

    # Comprobacion de caja envolvente del dominio
    xmin, xmax, ymin, ymax, zmin, zmax = geompy.BoundingBox(dominio)
    if (
        abs(xmin - R_INT) > TOL_GEOM
        or abs(xmax - R_EXT) > TOL_GEOM
        or abs(ymin - 0.0) > TOL_GEOM
        or abs(ymax - ALTURA) > TOL_GEOM
        or abs(zmin) > TOL_GEOM
        or abs(zmax) > TOL_GEOM
    ):
        raise RuntimeError(
            "Caja envolvente inesperada: ({0}, {1}, {2}, {3}, {4}, {5}).".format(
                xmin, xmax, ymin, ymax, zmin, zmax
            )
        )

    # --- 2. Grupos geometricos por coordenadas / centroides / BoundingBox ---
    # Cara completa (pared)
    caras = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["FACE"])
    if len(caras) != 1:
        raise RuntimeError("Se esperaba exactamente 1 cara, encontradas {0}.".format(len(caras)))
    g_pared = geompy.CreateGroup(dominio, geompy.ShapeType["FACE"])
    geompy.AddObject(g_pared, geompy.GetSubShapeID(dominio, caras[0]))
    geompy.addToStudyInFather(dominio, g_pared, GRUPO_PARED)

    # Clasificacion determinista de las 4 aristas por BoundingBox y centroide
    edges = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["EDGE"])
    if len(edges) != 4:
        raise RuntimeError("Se esperaban exactamente 4 aristas, encontradas {0}.".format(len(edges)))

    mapa_aristas = {
        GRUPO_BASE: [],
        GRUPO_CORONACION: [],
        GRUPO_CARA_INT: [],
        GRUPO_CARA_EXT: [],
    }
    for edge in edges:
        ex0, ex1, ey0, ey1, _ez0, _ez1 = geompy.BoundingBox(edge)
        cx, cy, _cz = geompy.PointCoordinates(geompy.MakeCDG(edge))
        if abs(ey0 - 0.0) <= TOL_GEOM and abs(ey1 - 0.0) <= TOL_GEOM and abs(cy - 0.0) <= TOL_GEOM:
            mapa_aristas[GRUPO_BASE].append(edge)
        elif abs(ey0 - ALTURA) <= TOL_GEOM and abs(ey1 - ALTURA) <= TOL_GEOM and abs(cy - ALTURA) <= TOL_GEOM:
            mapa_aristas[GRUPO_CORONACION].append(edge)
        elif abs(ex0 - R_INT) <= TOL_GEOM and abs(ex1 - R_INT) <= TOL_GEOM and abs(cx - R_INT) <= TOL_GEOM:
            mapa_aristas[GRUPO_CARA_INT].append(edge)
        elif abs(ex0 - R_EXT) <= TOL_GEOM and abs(ex1 - R_EXT) <= TOL_GEOM and abs(cx - R_EXT) <= TOL_GEOM:
            mapa_aristas[GRUPO_CARA_EXT].append(edge)
        else:
            raise RuntimeError(
                "Arista no clasificada en centroide ({0}, {1}).".format(cx, cy)
            )

    grupos_aristas = {}
    for nombre, lista_e in mapa_aristas.items():
        if len(lista_e) != 1:
            raise RuntimeError(
                "El grupo de aristas '{0}' tiene {1} entidades (esperada 1).".format(
                    nombre, len(lista_e)
                )
            )
        grp = geompy.CreateGroup(dominio, geompy.ShapeType["EDGE"])
        geompy.AddObject(grp, geompy.GetSubShapeID(dominio, lista_e[0]))
        geompy.addToStudyInFather(dominio, grp, nombre)
        grupos_aristas[nombre] = grp

    # Grupo auxiliar de las dos aristas verticales para fijar NY_ALTURA segmentos
    g_vert = geompy.CreateGroup(dominio, geompy.ShapeType["EDGE"])
    geompy.AddObject(g_vert, geompy.GetSubShapeID(dominio, mapa_aristas[GRUPO_CARA_INT][0]))
    geompy.AddObject(g_vert, geompy.GetSubShapeID(dominio, mapa_aristas[GRUPO_CARA_EXT][0]))
    geompy.addToStudyInFather(dominio, g_vert, GRUPO_AUX_VERTICALES)

    # Clasificacion determinista de los vertices de pie (pie_int, pie_ext)
    vertices = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["VERTEX"])
    v_pie_int = None
    v_pie_ext = None
    for vert in vertices:
        vx, vy, vz = geompy.PointCoordinates(vert)
        if abs(vx - R_INT) <= TOL_GEOM and abs(vy - 0.0) <= TOL_GEOM and abs(vz) <= TOL_GEOM:
            v_pie_int = vert
        elif abs(vx - R_EXT) <= TOL_GEOM and abs(vy - 0.0) <= TOL_GEOM and abs(vz) <= TOL_GEOM:
            v_pie_ext = vert
    if v_pie_int is None or v_pie_ext is None:
        raise RuntimeError("No se han localizado los vertices pie_int y pie_ext.")

    g_pie_int = geompy.CreateGroup(dominio, geompy.ShapeType["VERTEX"])
    geompy.AddObject(g_pie_int, geompy.GetSubShapeID(dominio, v_pie_int))
    geompy.addToStudyInFather(dominio, g_pie_int, GRUPO_PIE_INT)

    g_pie_ext = geompy.CreateGroup(dominio, geompy.ShapeType["VERTEX"])
    geompy.AddObject(g_pie_ext, geompy.GetSubShapeID(dominio, v_pie_ext))
    geompy.addToStudyInFather(dominio, g_pie_ext, GRUPO_PIE_EXT)

    # --- 3. Mallado estructurado QUAD4 (Quadrangle + Wire Discretisation) ---
    mesh1 = smesh.Mesh(dominio, "Mesh1_deposito")

    # Algoritmo 2D estructurado sobre caras cuadrilateras
    mesh1.Quadrangle(algo=smeshBuilder.QUADRANGLE)

    # Algoritmo 1D global (aplica a base y coronacion -> NX_ESPESOR segmentos)
    seg_global = mesh1.Segment()
    seg_global.NumberOfSegments(NX_ESPESOR)

    # Sub-malla 1D en las aristas verticales (cara_int y cara_ext -> NY_ALTURA)
    seg_vert = mesh1.Segment(geom=g_vert)
    seg_vert.NumberOfSegments(NY_ALTURA)

    if not mesh1.Compute():
        raise RuntimeError("SMESH no ha podido generar la malla estructurada QUAD4.")

    n_quad = mesh1.NbQuadrangles()
    n_tria = mesh1.NbTriangles()
    n_nodes = mesh1.NbNodes()
    n_quad_esp = NX_ESPESOR * NY_ALTURA
    n_nodes_esp = (NX_ESPESOR + 1) * (NY_ALTURA + 1)
    if n_quad != n_quad_esp or n_tria != 0 or n_nodes != n_nodes_esp:
        raise RuntimeError(
            "Malla inesperada: QUAD4={0} (esp {1}), TRIA3={2} (esp 0), "
            "nodos={3} (esp {4}).".format(
                n_quad, n_quad_esp, n_tria, n_nodes, n_nodes_esp
            )
        )

    # --- 4. Proyeccion de grupos a la malla SMESH ---------------------------
    mesh1.GroupOnGeom(g_pared, GRUPO_PARED, SMESH.FACE)
    mesh1.GroupOnGeom(grupos_aristas[GRUPO_BASE], GRUPO_BASE, SMESH.EDGE)
    mesh1.GroupOnGeom(grupos_aristas[GRUPO_CORONACION], GRUPO_CORONACION, SMESH.EDGE)
    mesh1.GroupOnGeom(grupos_aristas[GRUPO_CARA_INT], GRUPO_CARA_INT, SMESH.EDGE)
    mesh1.GroupOnGeom(grupos_aristas[GRUPO_CARA_EXT], GRUPO_CARA_EXT, SMESH.EDGE)
    mesh1.GroupOnGeom(g_pie_int, GRUPO_PIE_INT, SMESH.NODE)
    mesh1.GroupOnGeom(g_pie_ext, GRUPO_PIE_EXT, SMESH.NODE)

    # Nodo exacto a media altura en la cara exterior (R_EXT, ALTURA/2, 0)
    y_media = 0.5 * ALTURA
    nid_media_ext = mesh1.FindNodeClosestTo(R_EXT, y_media, 0.0)
    mx, my, mz = mesh1.GetNodeXYZ(nid_media_ext)
    if (
        abs(mx - R_EXT) > TOL_GEOM
        or abs(my - y_media) > TOL_GEOM
        or abs(mz - 0.0) > TOL_GEOM
    ):
        raise RuntimeError(
            "El nodo media_ext encontrado ({0}, {1}, {2}) no coincide con "
            "({3}, {4}, 0.0).".format(mx, my, mz, R_EXT, y_media)
        )
    mesh1.MakeGroupByIds(GRUPO_MEDIA_EXT, SMESH.NODE, [nid_media_ext])

    # --- 5. Exportacion MED -------------------------------------------------
    out_dir = _resolver_directorio_salida(out_dir_cli)
    ruta_med = os.path.join(out_dir, FICHERO_MED)
    mesh1.ExportMED(ruta_med)

    print(
        "Malla Mesh1_deposito: {0} nodos, {1} cuadrilateros QUAD4 (0 triangulos).".format(
            n_nodes, n_quad
        )
    )
    print("Malla exportada en: {0}".format(ruta_med))
    print(
        "Grupos MED: pared (FACE); base, coronacion, cara_int, cara_ext (EDGE); "
        "pie_int, pie_ext, media_ext (NODE)."
    )

    if salome.sg.hasDesktop():
        salome.sg.updateObjBrowser()

    return ruta_med


def _parsear_argumentos(argv):
    """Analiza los argumentos CLI tolerando opciones internas de Salome."""
    parser = argparse.ArgumentParser(
        description="Geometria y malla QUAD4 del deposito cilindrico (Practica 5)."
    )
    parser.add_argument(
        "--verificar-geometria",
        action="store_true",
        help="Ejecuta las comprobaciones geometricas puras en Python y sale con 0.",
    )
    parser.add_argument(
        "--out-dir",
        default=None,
        help="Directorio de salida para Mesh1_deposito.med (alternativa: SALOME_OUT_DIR).",
    )
    args, _desconocidos = parser.parse_known_args(argv)
    return args


def main(argv=None):
    """Punto de entrada principal (verificacion pura o generacion en Salome)."""
    if argv is None:
        argv = sys.argv[1:]
    args = _parsear_argumentos(argv)
    resumen = verificar_geometria()

    if args.verificar_geometria:
        print("Verificacion geometrica Practica 5 (deposito cilindrico AXIS): OK")
        print(
            "  R_i = {r_int_m:.2f} m, e = {espesor_m:.2f} m, "
            "R_e = {r_ext_m:.2f} m, R = {r_medio_m:.2f} m, H = {altura_m:.2f} m".format(
                **resumen
            )
        )
        print(
            "  Area meridiana = {area_meridiana_m2:.3f} m2, R/e = {relacion_R_e:.2f}, "
            "V_agua = {volumen_agua_m3:.2f} m3, V_horm = {volumen_hormigon_m3:.2f} m3".format(
                **resumen
            )
        )
        print(
            "  Malla QUAD4: {nx_espesor} x {ny_altura} = {n_elem_quad4} elementos, "
            "{n_nodos} nodos (dx = {dx_m:.3f} m, dy = {dy_m:.3f} m, AR = {razon_aspecto:.2f})".format(
                **resumen
            )
        )
        print(
            "  Nodos de control: pie_int={nodo_pie_int}, pie_ext={nodo_pie_ext}, "
            "media_ext={nodo_media_ext}".format(**resumen)
        )
        return 0

    construir_y_mallar_salome(out_dir_cli=args.out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
