# -*- coding: utf-8 -*-
"""
Placa rectangular con agujero central, construida con el módulo GEOM clásico
de Salome-Meca (v9, versiones 2022-2024).

Geometría (unidades en metros):

    - Rectángulo de L = 1.0 (dirección X) por H = 0.4 (dirección Y), con el
      borde izquierdo en x = 0 y el e medio de la placa en y = 0.
    - Agujero circular de radio R = 0.08 centrado en (L/2, 0).
    - Vértice punto_fijo en (0, 0, 0), en mitad del borde izquierdo.

Grupos geométricos creados (los usará Code_Aster en la Práctica 1):

    apoyo       : aristas del borde izquierdo (x = 0)   -> DX = 0
    carga       : aristas del borde derecho  (x = L)    -> tracción/presión
    agujero     : arista(s) circular(es) del contorno del agujero
    punto_fijo  : vértice (0, 0, 0)                     -> DY = 0

Ejecución: en Salome-Meca, File -> Load Script... sobre este fichero (o
pegarlo en la consola Python integrada). El modelo es paramétrico: cambiando
L, H o R arriba y recargando el script, la geometría y los grupos se
regeneran solos.

El mismo modelo puede construirse a mano en la interfaz (New Entity ->
Basic -> 2D Sketch, New Entity -> Build -> Face, Operations -> Boolean ->
Cut, New Entity -> Group -> Create) y después File -> Dump Study genera un
script equivalente: este fichero es esa versión, depurada y parametrizada,
con la API real de GEOM de Salome 9.
"""

import salome

# Inicialización de la sesión de Salome. En Salome 9 / Salome-Meca 2022-2024
# el arranque correcto del estudio es salome.salome_init(); este script no
# usa ninguna otra variante de inicialización.
salome.salome_init()

import GEOM
from salome.geom import geomBuilder

geompy = geomBuilder.New()

# ----------------------------------------------------------------------------
# Parámetros del modelo (metros). Placa de la Práctica 1.
# ----------------------------------------------------------------------------
L = 1.0    # longitud de la placa (dirección X)
H = 0.4    # altura de la placa (dirección Y); y = 0 es el eje medio
R = 0.08   # radio del agujero, centrado en (L/2, 0)

# Tolerancia para clasificar subformas por coordenadas: muy inferior a las
# distancias que separan entidades distintas (p. ej. R = 0.08 frente a
# H/2 = 0.2), de modo que no puede clasificar mal por redondeo.
TOL = 1.0e-4

# ----------------------------------------------------------------------------
# Primitivas: vértices y vector normal
# ----------------------------------------------------------------------------
# Contorno rectangular con el borde izquierdo dividido en dos aristas que se
# cortan en (0, 0, 0). Ese vértice común es punto_fijo: en Code_Aster se le
# impondrá DY = 0, que bloquea el único movimiento de sólido rígido que
# queda libre (la traslación en Y) sin sobrerrestringir el borde izquierdo:
# si DY se bloqueara en todo el apoyo, la contracción lateral del borde por
# efecto Poisson quedaría impedida y el resultado se vería alterado.
p_bl = geompy.MakeVertex(0.0, -H / 2.0, 0.0)   # (0, -H/2)
p_br = geompy.MakeVertex(L, -H / 2.0, 0.0)     # (L, -H/2)
p_tr = geompy.MakeVertex(L, H / 2.0, 0.0)      # (L, +H/2)
p_tl = geompy.MakeVertex(0.0, H / 2.0, 0.0)    # (0, +H/2)
p_mid = geompy.MakeVertex(0.0, 0.0, 0.0)       # (0, 0) -> punto_fijo

# Normal al plano XY, construida como vector de componentes (0, 0, 1): la
# necesita MakeDiskPntVecR para orientar el disco del agujero.
OZ = geompy.MakeVectorDXDYDZ(0, 0, 1)

# Centro del agujero, en el centro geométrico de la placa.
centro_agujero = geompy.MakeVertex(L / 2.0, 0.0, 0.0)

# ----------------------------------------------------------------------------
# Contorno y cara rectangular
# ----------------------------------------------------------------------------
# El contorno es un polígono de cinco aristas: los cuatro lados del
# rectángulo, con el izquierdo partido en dos por p_mid. En la GUI el camino
# equivalente es dibujar el croquis 2D clicando los cinco puntos en orden.
e_inf = geompy.MakeEdge(p_bl, p_br)
e_der = geompy.MakeEdge(p_br, p_tr)
e_sup = geompy.MakeEdge(p_tr, p_tl)
e_izq_sup = geompy.MakeEdge(p_tl, p_mid)
e_izq_inf = geompy.MakeEdge(p_mid, p_bl)

contorno = geompy.MakeWire([e_inf, e_der, e_sup, e_izq_sup, e_izq_inf])

# 1 = se exige cara plana (la contorno cierra en el plano XY).
cara_placa = geompy.MakeFace(contorno, 1)

# ----------------------------------------------------------------------------
# Agujero: disco coplanar y corte booleano
# ----------------------------------------------------------------------------
# Disco de radio R centrado en (L/2, 0), normal OZ. El corte booleano
# cara_placa - disco produce la placa con agujero; en la GUI equivale a
# Operations -> Boolean -> Cut. (Otra vía en GUI: croquis del círculo en el
# origen y Operations -> Transformation -> Translation hasta el centro; aquí
# el disco se crea directamente en su posición final, que es lo que hace el
# script de Dump Study cuando el disco ya está colocado.)
disco = geompy.MakeDiskPntVecR(centro_agujero, OZ, R)
placa = geompy.MakeCut(cara_placa, disco)

# ----------------------------------------------------------------------------
# Clasificación de las subformas del resultado
# ----------------------------------------------------------------------------
# Tras el corte hay que explodar la placa: las subformas del resultado no son
# los objetos originales, sino copias nuevas. Cada arista se clasifica por
# las coordenadas de sus vértices:
#   - apoyo  : todos los vértices con x = 0
#   - carga  : todos los vértices con x = L
#   - agujero: todos los vértices a distancia R del centro (L/2, 0)
# La comprobación de distancia al centro con tolerancia excluye por sí sola
# los bordes superior e inferior (sus vértices están a distancia
# sqrt((L/2)^2 + (H/2)^2), mucho mayor que R): por eso no se usa un
# "si no, agujero" ciego, que los metería dentro del grupo.
aristas = geompy.SubShapeAll(placa, geompy.ShapeType["EDGE"])

lista_apoyo = []
lista_carga = []
lista_agujero = []
lista_otros = []

for arista in aristas:
    vertices = geompy.SubShapeAll(arista, geompy.ShapeType["VERTEX"])
    coords = [geompy.PointCoordinates(v) for v in vertices]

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
    else:
        # Bordes superior e inferior: no llevan condición de contorno.
        lista_otros.append(arista)

# Vértice del punto fijo: p_mid pertenece a la topología del resultado (el
# corte no toca el borde izquierdo), así que basta con buscarlo entre los
# vértices de la placa por coordenadas.
punto_fijo = None
for v in geompy.SubShapeAll(placa, geompy.ShapeType["VERTEX"]):
    c = geompy.PointCoordinates(v)
    if abs(c[0]) < TOL and abs(c[1]) < TOL and abs(c[2]) < TOL:
        punto_fijo = v
        break

if punto_fijo is None:
    raise RuntimeError(
        "No se encontro el vertice (0, 0, 0) en el resultado: comprobar que "
        "el borde izquierdo esta dividido en dos aristas."
    )

# ----------------------------------------------------------------------------
# Grupos geométricos (API real de GEOM)
# ----------------------------------------------------------------------------
# CreateGroup crea el grupo sobre una forma y un tipo de subforma; UnionList
# añade al grupo la lista completa de subformas.
grupo_apoyo = geompy.CreateGroup(placa, geompy.ShapeType["EDGE"])
geompy.UnionList(grupo_apoyo, lista_apoyo)

grupo_carga = geompy.CreateGroup(placa, geompy.ShapeType["EDGE"])
geompy.UnionList(grupo_carga, lista_carga)

grupo_agujero = geompy.CreateGroup(placa, geompy.ShapeType["EDGE"])
geompy.UnionList(grupo_agujero, lista_agujero)

grupo_punto_fijo = geompy.CreateGroup(placa, geompy.ShapeType["VERTEX"])
geompy.UnionList(grupo_punto_fijo, [punto_fijo])

# ----------------------------------------------------------------------------
# Publicación en el estudio
# ----------------------------------------------------------------------------
# Los grupos se publican como hijos de la placa en el Object Browser: así los
# encuentra SMESH en el vídeo 0C para proyectarlos a la malla y exportarlos
# en el fichero .med.
geompy.addToStudy(placa, "placa")
geompy.addToStudyInFather(placa, grupo_apoyo, "apoyo")
geompy.addToStudyInFather(placa, grupo_carga, "carga")
geompy.addToStudyInFather(placa, grupo_agujero, "agujero")
geompy.addToStudyInFather(placa, grupo_punto_fijo, "punto_fijo")

# ----------------------------------------------------------------------------
# Resumen y comprobaciones
# ----------------------------------------------------------------------------
print("=" * 62)
print("Placa con agujero (GEOM clasico): L = %.3f  H = %.3f  R = %.3f" % (L, H, R))
print("  apoyo      : %d arista(s) en x = 0" % len(lista_apoyo))
print("  carga      : %d arista(s) en x = L" % len(lista_carga))
print("  agujero    : %d arista(s) circulares" % len(lista_agujero))
print("  otros      : %d aristas (bordes sup./inf., sin grupo)" % len(lista_otros))
print("  punto_fijo : vertice (0, 0, 0)")

if len(lista_apoyo) == 0 or len(lista_carga) == 0 or len(lista_agujero) == 0:
    raise RuntimeError(
        "Clasificacion incompleta de los grupos: revisar L, H, R y TOL."
    )

# Actualización del Object Browser solo si la sesión tiene escritorio.
if salome.sg.hasDesktop():
    salome.sg.updateObjBrowser()
