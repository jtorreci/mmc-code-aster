# -*- coding: utf-8 -*-
"""
Mallado en SMESH de la placa con agujero del vídeo 0B (Módulo 0).

El script es autocontenido: reconstruye con GEOM la misma geometría
parametrizada de `placa_geom.py` (L = 1.0, H = 0.4, R = 0.08, con los grupos
apoyo, carga, agujero y punto_fijo ya publicados) y añade el mallado SMESH:

    1. Malla base sobre la cara con agujero: algoritmo global NETGEN 1D-2D
       (genera a la vez aristas y triángulos).
    2. Hipótesis globales NETGEN 2D Parameters:
       MaxSize = 0.025 m, MinSize = 0.005 m, elementos lineales (TRI3).
    3. Sub-malla 1D local en el borde del agujero: 36 segmentos iguales,
       que refinan la zona de mayor gradiente de tensiones.
    4. Compute y resumen de nodos y elementos.
    5. Grupos de malla proyectados desde la geometría (GroupOnGeom): tres
       grupos de aristas y el grupo de nodo punto_fijo.
    6. Exportación a MED para Code_Aster.

En la GUI el camino equivalente es: Mesh -> Create Mesh (algoritmo
"NETGEN 1D-2D", hipótesis "NETGEN 2D Parameters"), Create Sub-mesh sobre el
grupo agujero (Wire Discretisation, Number of Segments = 36), Mesh ->
Compute, Controls -> Face Controls (Aspect Ratio / Area), Mesh -> Create
Groups from Geometry y File -> Export -> MED file.

Ejecución: en Salome-Meca, File -> Load Script... sobre este fichero. Como
en 0B, todo es paramétrico: al cambiar L, H, R o las hipótesis y recargar,
geometría y malla se regeneran.
"""

import salome

# Inicialización de la sesión de Salome (arranque estándar de Salome 9 /
# Salome-Meca 2022-2024; este script no usa ninguna otra variante).
salome.salome_init()

import GEOM
import SMESH
from salome.geom import geomBuilder
from salome.smesh import smeshBuilder

geompy = geomBuilder.New()
smesh = smeshBuilder.New()

# ----------------------------------------------------------------------------
# Parámetros (m). Idénticos a los del vídeo 0B / placa_geom.py.
# ----------------------------------------------------------------------------
L = 1.0    # longitud de la placa (dirección X)
H = 0.4    # altura de la placa (dirección Y); y = 0 es el eje medio
R = 0.08   # radio del agujero, centrado en (L/2, 0)

TOL = 1.0e-4   # tolerancia de clasificación de subformas

# ----------------------------------------------------------------------------
# Geometría (GEOM clásico, como en placa_geom.py)
# ----------------------------------------------------------------------------
# El borde izquierdo se divide en dos aristas con vértice común en (0, 0, 0):
# ese vértice es punto_fijo, donde Code_Aster impondrá DY = 0 para bloquear
# el movimiento de sólido rígido en Y sin sobrerrestringir el efecto Poisson
# del borde izquierdo completo.
p_bl = geompy.MakeVertex(0.0, -H / 2.0, 0.0)
p_br = geompy.MakeVertex(L, -H / 2.0, 0.0)
p_tr = geompy.MakeVertex(L, H / 2.0, 0.0)
p_tl = geompy.MakeVertex(0.0, H / 2.0, 0.0)
p_mid = geompy.MakeVertex(0.0, 0.0, 0.0)

# Normal al plano XY para orientar el disco del agujero.
OZ = geompy.MakeVectorDXDYDZ(0, 0, 1)

centro_agujero = geompy.MakeVertex(L / 2.0, 0.0, 0.0)

# Contorno de cinco aristas (borde izquierdo partido en (0, 0)) y cara plana.
e_inf = geompy.MakeEdge(p_bl, p_br)
e_der = geompy.MakeEdge(p_br, p_tr)
e_sup = geompy.MakeEdge(p_tr, p_tl)
e_izq_sup = geompy.MakeEdge(p_tl, p_mid)
e_izq_inf = geompy.MakeEdge(p_mid, p_bl)

contorno = geompy.MakeWire([e_inf, e_der, e_sup, e_izq_sup, e_izq_inf])
cara_placa = geompy.MakeFace(contorno, 1)

# Disco coplanar centrado en (L/2, 0) y corte booleano: placa con agujero.
disco = geompy.MakeDiskPntVecR(centro_agujero, OZ, R)
face_agujero = geompy.MakeCut(cara_placa, disco)

# Clasificación de aristas por coordenadas de sus vértices: apoyo (x = 0),
# carga (x = L) y agujero (todas a distancia R del centro, con tolerancia;
# esa comprobación excluye por sí sola los bordes superior e inferior).
lista_apoyo = []
lista_carga = []
lista_agujero = []

for arista in geompy.SubShapeAll(face_agujero, geompy.ShapeType["EDGE"]):
    coords = [
        geompy.PointCoordinates(v)
        for v in geompy.SubShapeAll(arista, geompy.ShapeType["VERTEX"])
    ]
    en_izq = all(abs(c[0]) < TOL for c in coords)
    en_der = all(abs(c[0] - L) < TOL for c in coords)
    en_circulo = all(
        abs(((c[0] - L / 2.0) ** 2 + c[1] ** 2) ** 0.5 - R) < TOL
        for c in coords
    )

    if en_izq:
        lista_apoyo.append(arista)
    elif en_der:
        lista_carga.append(arista)
    elif en_circulo:
        lista_agujero.append(arista)

# Vértice punto_fijo en (0, 0, 0).
punto_fijo = None
for v in geompy.SubShapeAll(face_agujero, geompy.ShapeType["VERTEX"]):
    c = geompy.PointCoordinates(v)
    if abs(c[0]) < TOL and abs(c[1]) < TOL and abs(c[2]) < TOL:
        punto_fijo = v
        break

if punto_fijo is None:
    raise RuntimeError("No se encontro el vertice (0, 0, 0) del punto fijo.")

# Grupos geométricos.
grupo_apoyo = geompy.CreateGroup(face_agujero, geompy.ShapeType["EDGE"])
geompy.UnionList(grupo_apoyo, lista_apoyo)

grupo_carga = geompy.CreateGroup(face_agujero, geompy.ShapeType["EDGE"])
geompy.UnionList(grupo_carga, lista_carga)

grupo_agujero = geompy.CreateGroup(face_agujero, geompy.ShapeType["EDGE"])
geompy.UnionList(grupo_agujero, lista_agujero)

grupo_punto_fijo = geompy.CreateGroup(face_agujero, geompy.ShapeType["VERTEX"])
geompy.UnionList(grupo_punto_fijo, [punto_fijo])

# Publicación en el estudio.
geompy.addToStudy(face_agujero, "placa")
geompy.addToStudyInFather(face_agujero, grupo_apoyo, "apoyo")
geompy.addToStudyInFather(face_agujero, grupo_carga, "carga")
geompy.addToStudyInFather(face_agujero, grupo_agujero, "agujero")
geompy.addToStudyInFather(face_agujero, grupo_punto_fijo, "punto_fijo")

# ----------------------------------------------------------------------------
# Mallado SMESH
# ----------------------------------------------------------------------------
# Malla sobre la cara completa. Mallar toda la placa como una única forma
# garantiza que los triángulos compartan nodos en los contornos internos: es
# una malla conforme, condición que Code_Aster necesita (en la Práctica 2,
# el muro se particiona por el mismo motivo).
mesh1 = smesh.Mesh(face_agujero, "Mesh1")

# Algoritmo global NETGEN 1D-2D: discretiza las aristas y genera los
# triángulos en un solo paso.
algo2D = mesh1.Triangle(smeshBuilder.NETGEN_1D2D)

# Hipótesis globales (NETGEN 2D Parameters):
params_netgen = algo2D.Parameters()
params_netgen.SetMaxSize(0.025)   # tamaño máximo global de arista (m)
params_netgen.SetMinSize(0.005)   # tamaño mínimo de arista (m)
params_netgen.SetSecondOrder(0)   # 0 = triángulos lineales TRI3; para usar
                                  # elementos cuadráticos TRI6 basta con
                                  # SetSecondOrder(1) (y volver a Compute).

# Sub-malla 1D local en el contorno del agujero: al pasar el grupo como
# geometría del algoritmo, Segment crea la sub-malla sobre esas aristas
# solamente, y NumberOfSegments fija la división exacta del círculo en 36
# segmentos (10 grados por segmento): mide el refinamiento local sin tocar
# el resto de la malla.
algo_hole = mesh1.Segment(geom=grupo_agujero)
algo_hole.NumberOfSegments(36)

# Cálculo de la malla.
if not mesh1.Compute():
    raise RuntimeError("Error al calcular la malla: revisar hipótesis.")

# ----------------------------------------------------------------------------
# Grupos de malla proyectados desde la geometría
# ----------------------------------------------------------------------------
# GroupOnGeom crea el grupo de malla asociado al grupo geométrico: SMESH
# selecciona las aristas (o el nodo) de la malla que apoyan sobre esa
# geometría. En la GUI: Mesh -> Create Groups from Geometry. Estos grupos
# viajan en el .med y Code_Aster los lee por nombre (apoyo, carga, agujero,
# punto_fijo).
grupo_m_apoyo = mesh1.GroupOnGeom(grupo_apoyo, "apoyo", SMESH.EDGE)
grupo_m_carga = mesh1.GroupOnGeom(grupo_carga, "carga", SMESH.EDGE)
grupo_m_agujero = mesh1.GroupOnGeom(grupo_agujero, "agujero", SMESH.EDGE)
grupo_m_punto_fijo = mesh1.GroupOnGeom(grupo_punto_fijo, "punto_fijo", SMESH.NODE)

# ----------------------------------------------------------------------------
# Resumen y exportación
# ----------------------------------------------------------------------------
print("=" * 62)
print("Malla Mesh1 de la placa con agujero (L = %.3f, H = %.3f, R = %.3f)" % (L, H, R))
print("  nodos      : %d" % mesh1.NbNodes())
print("  triangulos : %d" % mesh1.NbTriangles())
print("  MaxSize    : %.4f   MinSize: %.4f   sub-malla agujero: 36" % (0.025, 0.005))

# Exportación a MED. El fichero queda en el directorio de trabajo de la
# sesión de Salome; en Code_Aster, LIRE_MAILLAGE lo lee y reconoce los
# grupos.
mesh1.ExportMED("Mesh1_agujero.med")
print("  export     : Mesh1_agujero.med")

# Actualización del Object Browser solo si la sesión tiene escritorio.
if salome.sg.hasDesktop():
    salome.sg.updateObjBrowser()
