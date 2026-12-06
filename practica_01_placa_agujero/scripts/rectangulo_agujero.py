# -*- coding: utf-8 -*-
"""Placa con agujero circular (etapa 1B): geometría GEOM y malla SMESH.

Construye la placa de la Práctica 1 con un agujero circular central de radio
R centrado en (L/2, 0) y exporta la malla ``Mesh1_agujero.med`` para las
etapas de Code_Aster. Es la malla con la que se estudia la concentración de
tensiones (K_t bruto y K_tn neto frente a Peterson). El script es
autosuficiente y se ejecuta en modo texto desde la shell de Salome-Meca:

    salome -t rectangulo_agujero.py

Grupos de malla generados (los tres primeros con los mismos nombres exactos
que en ``rectangulo_placa.py``, para que ``lineal.comm`` valga para ambas
mallas sin cambios):

- ``apoyo``      (SMESH.EDGE): aristas del borde x = 0; el .comm impone DX = 0.
- ``carga``      (SMESH.EDGE): aristas del borde x = L; el .comm aplica allí
  FORCE_CONTOUR con q_x = 100 MPa (C_PLAN de espesor unitario).
- ``punto_fijo`` (SMESH.NODE): nodo del vértice (0, 0, 0); el .comm impone
  DY = 0 únicamente en ese nodo.
- ``agujero``    (SMESH.EDGE): aristas del contorno circular; sirve de
  referencia para el postproceso y para la sub-malla 1D refinada.
"""

import math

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
R = 0.08             # radio del agujero centrado en (L/2, 0)
TOL_GEOM = 1.0e-6    # tolerancia de la clasificación por centroide (≈ 1 µm)

TAMANO_MAX = 0.025        # tamaño máximo global de NETGEN [m]
TAMANO_MIN = 0.005        # tamaño mínimo global de NETGEN [m]
SEGMENTOS_AGUJERO = 36    # divisiones 1D del contorno circular

# Nombres de grupo compartidos con ``rectangulo_placa.py``: los ficheros
# .comm de Code_Aster referencian los grupos por nombre, de modo que cambiar
# de malla (maciza <-> agujero) no exige tocar ninguna línea de comandos.
GRUPO_APOYO = "apoyo"
GRUPO_CARGA = "carga"
GRUPO_PUNTO_FIJO = "punto_fijo"
GRUPO_AGUJERO = "agujero"

FICHERO_MED = "Mesh1_agujero.med"


def construir_geometria():
    """Construye la placa con agujero y devuelve (placa, aristas).

    El rectángulo se genera igual que en ``rectangulo_placa.py``: el borde
    izquierdo partido en dos mitades por un vértice en (0, 0, 0) da la subforma
    del grupo ``punto_fijo``. El agujero se resta con ``MakeCut`` entre la cara
    y un disco construido con ``MakeDiskPntVecR`` sobre el vector normal
    OZ = ``MakeVectorDXDYDZ(0, 0, 1)``: disco y placa viven en el plano z = 0,
    de modo que la resta es una operación plana exacta.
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
    rectangulo = geompy.MakeFace(contorno, True)

    eje_z = geompy.MakeVectorDXDYDZ(0.0, 0.0, 1.0)
    centro_agujero = geompy.MakeVertex(L / 2.0, 0.0, 0.0)
    disco = geompy.MakeDiskPntVecR(centro_agujero, eje_z, R)
    placa = geompy.MakeCut(rectangulo, disco)

    aristas = geompy.SubShapeAllSortedCentres(placa, geompy.ShapeType["EDGE"])
    return placa, aristas


def buscar_vertice_origen(placa):
    """Localiza el vértice (0, 0, 0) como subforma de la placa final.

    Se busca sobre la forma RESULTADO de ``MakeCut`` (y no sobre el vértice
    primitivo) porque las operaciones booleanas pueden reconstruir el borde:
    el grupo ``punto_fijo`` necesita un vértice que sea subforma genuina de la
    placa final para que ``GetSubShapeID`` devuelva un identificador válido.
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

    Devuelve (idx_apoyo, idx_carga, idx_agujero). La decisión se toma por
    coordenadas del centroide (MakeCDG + PointCoordinates) con tolerancia
    TOL_GEOM y nunca por la posición del subshape en la lista, que depende de
    la ordenación interna de OCC. Para el contorno del agujero la regla es
    doble:

    - ``apoyo``: centroide con x ≈ 0 (las dos mitades del borde izquierdo).
    - ``carga``: centroide con x ≈ L.
    - ``agujero``: entra solo una arista cuya distancia del centroide al centro
      (L/2, 0) valga R (criterio primario) O cuyo centroide sea estrictamente
      interior al rectángulo (criterio robusto). El segundo es imprescindible:
      el CDG de un contorno circular completo es el propio centro del círculo
      (distancia 0, no R) y el de un semiarco dista 2R/π del centro; en cambio,
      todas las aristas del contorno exterior tienen su centroide SOBRE el
      borde del rectángulo. Así se captura sin falsos positivos cualquier
      división en arcos que haga OCC de la circunferencia.
    - Los bordes y = ±H/2 se EXCLUYEN siempre, antes de evaluar los criterios
      anteriores: su centroide (L/2, ±H/2) dista H/2 = 0.20 m del centro (> R)
      y no es estrictamente interior, pero la exclusión explícita documenta que
      son bordes libres (sin carga ni apoyo), blinda la clasificación frente a
      cambios de tolerancia y evita que acaben, por descuido, en ``agujero``.
    - Una arista que no encaje en nada se denuncia con error en lugar de
      clasificarse por un ``else`` ciego: indicaría aristas residuales o una
      geometría inesperada tras la operación booleana.
    """
    idx_apoyo = []
    idx_carga = []
    idx_agujero = []
    for indice, (x, y) in enumerate(centroides):
        if abs(x) <= TOL_GEOM:
            idx_apoyo.append(indice)
        elif abs(x - L) <= TOL_GEOM:
            idx_carga.append(indice)
        elif abs(abs(y) - H / 2.0) <= TOL_GEOM:
            pass  # borde superior o inferior: libre y siempre fuera de agujero
        else:
            distancia_al_centro = math.hypot(x - L / 2.0, y)
            es_circular = abs(distancia_al_centro - R) <= TOL_GEOM
            es_interior = (
                TOL_GEOM < x < L - TOL_GEOM
                and -H / 2.0 + TOL_GEOM < y < H / 2.0 - TOL_GEOM
            )
            if not (es_circular or es_interior):
                raise RuntimeError(
                    "Arista no clasificable por centroide "
                    f"({x:.6f}, {y:.6f}) en la placa con agujero."
                )
            idx_agujero.append(indice)
    return idx_apoyo, idx_carga, idx_agujero


def crear_grupos(placa, aristas):
    """Crea los grupos geométricos ``apoyo``, ``carga``, ``punto_fijo`` y
    ``agujero``.

    ``punto_fijo`` se define como grupo de VÉRTICES (y luego de NODOS en la
    malla) y no como arista: fijar DY en todo el borde izquierdo impediría la
    contracción lateral de Poisson de la placa traccionada; un único nodo
    basta para eliminar el modo de sólido rígido en Y sin sobrerrestringir
    nada más, y el mismo .comm sirve para la placa maciza y para esta.
    """
    idx_apoyo, idx_carga, idx_agujero = clasificar_bordes(centroides_xy(aristas))
    if not (idx_apoyo and idx_carga and idx_agujero):
        raise RuntimeError("Clasificación incompleta: falta alguno de los grupos.")

    grupo_apoyo = geompy.CreateGroup(placa, geompy.ShapeType["EDGE"])
    geompy.UnionList(grupo_apoyo, [aristas[i] for i in idx_apoyo])

    grupo_carga = geompy.CreateGroup(placa, geompy.ShapeType["EDGE"])
    geompy.UnionList(grupo_carga, [aristas[i] for i in idx_carga])

    grupo_agujero = geompy.CreateGroup(placa, geompy.ShapeType["EDGE"])
    geompy.UnionList(grupo_agujero, [aristas[i] for i in idx_agujero])

    vertice_origen = buscar_vertice_origen(placa)
    grupo_fijo = geompy.CreateGroup(placa, geompy.ShapeType["VERTEX"])
    geompy.AddObject(grupo_fijo, geompy.GetSubShapeID(placa, vertice_origen))

    return {
        GRUPO_APOYO: grupo_apoyo,
        GRUPO_CARGA: grupo_carga,
        GRUPO_PUNTO_FIJO: grupo_fijo,
        GRUPO_AGUJERO: grupo_agujero,
    }


def mallar(placa, grupos):
    """Malla global NETGEN_1D2D + sub-malla 1D en el contorno del agujero.

    La malla global es adaptativa (máximo 25 mm, mínimo 5 mm): el mínimo solo
    acota el refinamiento cerca del agujero, pero quien fija con exactitud la
    discretización del contorno circular es la sub-malla 1D. Sus 36 segmentos
    equivalen a 10° entre nodos y una arista de ≈ 2πR/36 ≈ 14 mm, suficientes
    para resolver el fuerte gradiente tangencial de tensión en el borde del
    agujero (donde se mide la concentración K_t) sin densificar el resto de
    la placa.
    """
    mesh1 = smesh.Mesh(placa, "Mesh1")
    netgen = mesh1.Triangle(algo=smeshBuilder.NETGEN_1D2D)
    netgen.SetMaxSize(TAMANO_MAX)
    netgen.SetMinSize(TAMANO_MIN)

    # Sub-malla 1D sobre el grupo geométrico ``agujero``; ``NumberOfSegments``
    # es la forma corta verificada de fijar el número de divisiones.
    segmento = mesh1.Segment(geom=grupos[GRUPO_AGUJERO])
    segmento.NumberOfSegments(SEGMENTOS_AGUJERO)

    if not mesh1.Compute():
        raise RuntimeError("NETGEN_1D2D no ha podido mallar la placa con agujero.")

    # GroupOnGeom recibe el OBJETO geométrico (no su identificador) y se llama
    # sobre la malla ya calculada: forma verificada de la API de Salome 9.x.
    mesh1.GroupOnGeom(grupos[GRUPO_APOYO], GRUPO_APOYO, SMESH.EDGE)
    mesh1.GroupOnGeom(grupos[GRUPO_CARGA], GRUPO_CARGA, SMESH.EDGE)
    mesh1.GroupOnGeom(grupos[GRUPO_AGUJERO], GRUPO_AGUJERO, SMESH.EDGE)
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
        f"Malla Mesh1 (placa con agujero): {mesh1.NbNodes()} nodos, "
        f"{mesh1.NbTriangles()} triángulos."
    )
    ruta_med = exportar(mesh1)
    print(f"Malla exportada en {ruta_med}")

    if salome.sg.hasDesktop():
        salome.sg.updateObjBrowser()


if __name__ == "__main__":
    main()
