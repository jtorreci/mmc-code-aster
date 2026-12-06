# -*- coding: utf-8 -*-
"""Placa rectangular maciza (etapa 1A): geometría GEOM y malla SMESH.

Construye la placa de la Práctica 1, un rectángulo de longitud L y altura H
traccionado uniformemente en el borde x = L, y exporta la malla
``Mesh1_maciza.med`` para las etapas de Code_Aster. El script es
autosuficiente y se ejecuta en modo texto desde la shell de Salome-Meca:

    salome -t rectangulo_placa.py

Grupos de malla generados (mismos nombres que en ``rectangulo_agujero.py``,
para que ``lineal.comm`` valga para ambas mallas sin cambios):

- ``apoyo``      (SMESH.EDGE): aristas del borde x = 0; el .comm impone DX = 0.
- ``carga``      (SMESH.EDGE): aristas del borde x = L; el .comm aplica allí
  FORCE_CONTOUR con q_x = 100 MPa (C_PLAN de espesor unitario).
- ``punto_fijo`` (SMESH.NODE): nodo del vértice (0, 0, 0); el .comm impone
  DY = 0 únicamente en ese nodo.
"""

import salome

salome.salome_init()

import GEOM  # cabecera canónica de Salome 9.x; registra los tipos de GEOM
from pathlib import Path

import SMESH
from salome.geom import geomBuilder
from salome.smesh import smeshBuilder

geompy = geomBuilder.New()
smesh = smeshBuilder.New()

# ---------------------------------------------------------------------------
# Parámetros de la práctica, en unidades SI (metros).
# ---------------------------------------------------------------------------
L = 1.0              # longitud de la placa:   x ∈ [0, L]
H = 0.4              # altura de la placa:     y ∈ [-H/2, +H/2]
TOL_GEOM = 1.0e-6    # tolerancia de la clasificación por centroide (≈ 1 µm)

TAMANO_MALLA = 0.02  # tamaño homogéneo de la malla NETGEN [m]

# Nombres de grupo compartidos con ``rectangulo_agujero.py``: los ficheros
# .comm de Code_Aster referencian los grupos por nombre, de modo que cambiar
# de malla (maciza <-> agujero) no exige tocar ninguna línea de comandos.
GRUPO_APOYO = "apoyo"
GRUPO_CARGA = "carga"
GRUPO_PUNTO_FIJO = "punto_fijo"

FICHERO_MED = "Mesh1_maciza.med"


def construir_geometria():
    """Construye la cara de la placa y devuelve (placa, aristas).

    El contorno se compone arista a arista en lugar de recurrir a un
    primitivo rectangular porque el borde izquierdo debe quedar partido en
    dos mitades por un vértice en (0, 0, 0). Ese vértice es una subforma
    seleccionable de la cara y da lugar al grupo de nodo ``punto_fijo``: el
    .comm impone DY = 0 solo en ese nodo, con lo que se elimina el modo de
    sólido rígido vertical sin bloquear la contracción de Poisson a lo largo
    de todo el borde apoyado (bloquearla introduciría un σ_yy espurio y
    falsearía el estado homogéneo teórico que la etapa 1A quiere validar).
    """
    v_izq_inf = geompy.MakeVertex(0.0, -H / 2.0, 0.0)
    v_origen = geompy.MakeVertex(0.0, 0.0, 0.0)   # vértice del punto fijo
    v_izq_sup = geompy.MakeVertex(0.0, H / 2.0, 0.0)
    v_der_sup = geompy.MakeVertex(L, H / 2.0, 0.0)
    v_der_inf = geompy.MakeVertex(L, -H / 2.0, 0.0)

    borde_izq_inf = geompy.MakeEdge(v_izq_inf, v_origen)  # x = 0, mitad inferior
    borde_izq_sup = geompy.MakeEdge(v_origen, v_izq_sup)  # x = 0, mitad superior
    borde_sup = geompy.MakeEdge(v_izq_sup, v_der_sup)
    borde_der = geompy.MakeEdge(v_der_sup, v_der_inf)
    borde_inf = geompy.MakeEdge(v_der_inf, v_izq_inf)

    contorno = geompy.MakeWire(
        [borde_izq_inf, borde_izq_sup, borde_sup, borde_der, borde_inf]
    )
    placa = geompy.MakeFace(contorno, True)

    aristas = geompy.SubShapeAllSortedCentres(placa, geompy.ShapeType["EDGE"])
    return placa, aristas


def buscar_vertice_origen(placa):
    """Localiza el vértice (0, 0, 0) como subforma de la placa final.

    Se busca sobre la forma RESULTADO de la construcción (y no sobre el
    vértice primitivo) porque el grupo ``punto_fijo`` necesita un vértice que
    sea subforma genuina de la placa final para que ``GetSubShapeID`` devuelva
    un identificador válido; reconstruir la búsqueda sobre el resultado hace
    el script robusto ante cualquier operación que reconstruya el borde.
    """
    for vertice in geompy.SubShapeAllSortedCentres(placa, geompy.ShapeType["VERTEX"]):
        x, y, _z = geompy.PointCoordinates(vertice)
        if abs(x) <= TOL_GEOM and abs(y) <= TOL_GEOM:
            return vertice
    raise RuntimeError("No se ha encontrado el vértice (0, 0, 0) en la placa.")


def centroides_xy(aristas):
    """Coordenadas (x, y) del centro de gravedad de cada arista."""
    return [
        tuple(geompy.PointCoordinates(geompy.MakeCDG(arista))[:2])
        for arista in aristas
    ]


def clasificar_bordes(centroides):
    """Clasifica aristas por las coordenadas de su centroide.

    Devuelve (idx_apoyo, idx_carga). La decisión se toma por coordenadas del
    centroide (MakeCDG + PointCoordinates) con tolerancia TOL_GEOM y nunca por
    la posición del subshape en la lista, que depende de la ordenación interna
    de OCC y no forma parte del contrato de la API:

    - ``apoyo``: centroide con x ≈ 0 (las dos mitades del borde izquierdo).
    - ``carga``: centroide con x ≈ L.
    - Los bordes y = ±H/2 (centroide en x ≈ L/2) no entran en ningún grupo:
      son bordes libres, sin apoyo ni carga en la etapa 1A.
    - Cualquier arista que no encaje en los casos anteriores denuncia el error
      en lugar de clasificarse por un ``else`` ciego: indicaría una geometría
      inesperada en la construcción.
    """
    idx_apoyo = []
    idx_carga = []
    for indice, (x, y) in enumerate(centroides):
        if abs(x) <= TOL_GEOM:
            idx_apoyo.append(indice)
        elif abs(x - L) <= TOL_GEOM:
            idx_carga.append(indice)
        elif abs(abs(y) - H / 2.0) <= TOL_GEOM:
            pass  # borde superior o inferior: libre, fuera de los grupos
        else:
            raise RuntimeError(
                "Arista no clasificable por centroide "
                f"({x:.6f}, {y:.6f}) en la placa maciza."
            )
    return idx_apoyo, idx_carga


def crear_grupos(placa, aristas):
    """Crea los grupos geométricos ``apoyo``, ``carga`` y ``punto_fijo``.

    ``punto_fijo`` se define como grupo de VÉRTICES (y luego de NODOS en la
    malla) y no como arista: fijar DY en todo el borde izquierdo impediría la
    contracción lateral de Poisson de la placa traccionada y falsearía el
    estado homogéneo teórico; un único nodo basta para eliminar el modo de
    sólido rígido en Y y no sobrerrestringe nada más.
    """
    idx_apoyo, idx_carga = clasificar_bordes(centroides_xy(aristas))
    if not idx_apoyo or not idx_carga:
        raise RuntimeError("Clasificación incompleta: apoyo o carga sin aristas.")

    grupo_apoyo = geompy.CreateGroup(placa, geompy.ShapeType["EDGE"])
    geompy.UnionList(grupo_apoyo, [aristas[i] for i in idx_apoyo])

    grupo_carga = geompy.CreateGroup(placa, geompy.ShapeType["EDGE"])
    geompy.UnionList(grupo_carga, [aristas[i] for i in idx_carga])

    vertice_origen = buscar_vertice_origen(placa)
    grupo_fijo = geompy.CreateGroup(placa, geompy.ShapeType["VERTEX"])
    geompy.AddObject(grupo_fijo, geompy.GetSubShapeID(placa, vertice_origen))

    return {
        GRUPO_APOYO: grupo_apoyo,
        GRUPO_CARGA: grupo_carga,
        GRUPO_PUNTO_FIJO: grupo_fijo,
    }


def mallar(placa, grupos):
    """Malla la placa con NETGEN_1D2D y proyecta los grupos geométricos.

    Tamaño homogéneo de 20 mm (min = max): son 50 divisiones en x y 20 en y,
    de sobra para el campo uniforme de la placa maciza; refinar más solo
    encarecería el cálculo sin aportar información. ``GroupOnGeom`` se llama
    sobre la malla ya calculada y recibe el OBJETO geométrico del grupo, no
    su identificador: es la forma verificada de la API de Salome 9.x.
    """
    mesh1 = smesh.Mesh(placa, "Mesh1")
    netgen = mesh1.Triangle(algo=smeshBuilder.NETGEN_1D2D)
    netgen.SetMaxSize(TAMANO_MALLA)
    netgen.SetMinSize(TAMANO_MALLA)

    if not mesh1.Compute():
        raise RuntimeError("NETGEN_1D2D no ha podido mallar la placa maciza.")

    mesh1.GroupOnGeom(grupos[GRUPO_APOYO], GRUPO_APOYO, SMESH.EDGE)
    mesh1.GroupOnGeom(grupos[GRUPO_CARGA], GRUPO_CARGA, SMESH.EDGE)
    # DY = 0 se aplica a un NODO: el grupo de vértices se proyecta como grupo
    # de nodos (SMESH.NODE) para que el .comm pueda usar GROUP_NO.
    mesh1.GroupOnGeom(grupos[GRUPO_PUNTO_FIJO], GRUPO_PUNTO_FIJO, SMESH.NODE)

    return mesh1


def exportar(mesh1):
    """Exporta la malla a MED y devuelve la ruta escrita.

    La ruta se construye con pathlib a partir de la carpeta ``med/`` del
    directorio del script y es absoluta: el directorio de trabajo del proceso
    ``salome -t`` no es el del script, y ``ExportMED`` no crea carpetas.
    """
    carpeta_med = Path(__file__).resolve().parent / "med"
    carpeta_med.mkdir(parents=True, exist_ok=True)
    ruta_med = carpeta_med / FICHERO_MED
    mesh1.ExportMED(str(ruta_med))
    return ruta_med


def main():
    """Flujo completo: geometría -> grupos -> malla -> resumen -> MED."""
    placa, aristas = construir_geometria()
    grupos = crear_grupos(placa, aristas)
    mesh1 = mallar(placa, grupos)

    print(
        f"Malla Mesh1 (placa maciza): {mesh1.NbNodes()} nodos, "
        f"{mesh1.NbTriangles()} triángulos."
    )
    ruta_med = exportar(mesh1)
    print(f"Malla exportada en {ruta_med}")

    if salome.sg.hasDesktop():
        salome.sg.updateObjBrowser()


if __name__ == "__main__":
    main()
