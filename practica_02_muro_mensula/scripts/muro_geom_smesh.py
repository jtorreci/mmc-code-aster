# -*- coding: utf-8 -*-
"""Geometría GEOM y malla SMESH de la Práctica 2: muro en ménsula.

Construye el dominio completo de la Práctica 2 en deformación plana
(``D_PLAN``): terreno de cimentación (x en [-8.0, 16.0] m, y en [-6.0, 0.0] m),
muro de hormigón en ménsula (zapata de 4.2 x 0.8 m con puntera de 1.2 m, fuste
de 0.6 m de espesor entre x = 1.2 m y x = 1.8 m, coronación a y = 6.0 m) y
relleno del trasdós (hasta y = 6.0 m y x = 16.0 m, unido al terreno), y exporta
la malla ``Mesh1_muro.med`` con los grupos exactos que esperan los ficheros
``.comm`` de Code_Aster. El script es autosuficiente y parametrizado; se
ejecuta en modo texto desde la shell de Salome-Meca:

    salome -t muro_geom_smesh.py

Malla conforme bimaterial
-------------------------
El dominio se materializa como la partición (``geompy.MakePartition``) de dos
caras planas del plano XY: la cara del suelo (terreno de cimentación más
relleno del trasdós) y la cara del muro. La partición imprime el contorno del
muro sobre la cara del suelo y devuelve un compuesto de dos caras que
comparten las aristas de la interfaz (solera de la zapata, talón derecho,
canto del talón y trasdós). Al mallar ese compuesto con una única malla, cada
arista compartida se discretiza una sola vez y sus nodos son comunes a los
triángulos del hormigón y a los del suelo: no hay SLIT ni geometría superpuesta
en la interfaz. La conformidad es imprescindible en un problema bimaterial:

- garantiza la continuidad del campo de desplazamientos ``DEPL`` a través de
  la interfaz muro-suelo, que se transmite sin elementos de contacto;
- permite asignar los materiales con ``AFFE_MATERIAU`` sobre ``GROUP_MA``
  disjuntos (``hormigon`` y ``suelo``), sin solapes ni huecos: cada elemento
  recibe un único material y ningún nodo queda duplicado en la interfaz.

Grupos de malla generados (nombres exigidos por los ficheros ``.comm``):

- ``hormigon``   (SMESH.FACE): cara del muro (zapata más fuste).
- ``suelo``      (SMESH.FACE): cara del terreno de cimentación más relleno.
- ``base``       (SMESH.EDGE): aristas del borde y = -6.0 m; el .comm impone
  DX = DY = 0 (apoyo pleno sobre el estrato rígido).
- ``laterales``  (SMESH.EDGE): aristas de x = -8.0 m y x = 16.0 m; el .comm
  impone DX = 0 (rodillos horizontales: hipótesis de lejanía del borde).
- ``sobrecarga`` (SMESH.EDGE): arista y = 6.0 m con x >= 1.8 m (coronación del
  relleno, no la del muro); allí aplica el .comm la sobrecarga con
  ``FORCE_CONTOUR``.
- ``coronacion`` (SMESH.NODE): nodo del vértice (1.2, 6.0, 0), esquina
  superior izquierda del fuste; el .comm extrae allí ``DX`` con
  ``POST_RELEVE_T`` sobre ``GROUP_NO``.
"""

from pathlib import Path

import salome

salome.salome_init()

import GEOM  # registro canónico de los tipos GEOM en Salome 9.x
import SMESH
from salome.geom import geomBuilder
from salome.smesh import smeshBuilder

geompy = geomBuilder.New()
smesh = smeshBuilder.New()

# ---------------------------------------------------------------------------
# Parámetros geométricos, en unidades SI (metros). Reproducen la geometría
# obligatoria de la práctica: dominio, zapata (puntera, fuste y talón), fuste
# y relleno. Cambiar cualquier cota aquí se propaga a los polígonos, a la
# clasificación de aristas y a las comprobaciones de coherencia.
# ---------------------------------------------------------------------------
X_MIN = -8.0            # límite izquierdo del dominio [m]
X_MAX = 16.0            # límite derecho del dominio [m]
Y_MIN = -6.0            # base del terreno de cimentación [m]
H_CIM = 6.0             # profundidad cimentada bajo la rasante y = 0 [m]
B = 4.2                 # ancho total de la zapata [m]
E_Z = 0.8               # canto de la zapata [m]
X_PUNTERA_FIN = 1.2     # abscisa donde termina la puntera [m]
X_FUSTE_FIN = 1.8       # abscisa del trasdós, extremo derecho del fuste [m]
H_M = 6.0               # cota de coronación del muro y del relleno [m]
TOL_GEOM = 1.0e-6       # tolerancia de la clasificación geométrica [m]

# Polígonos del muro y del suelo, en sentido antihorario. El del muro reproduce
# la silueta exacta de la especificación (8 vértices y cierre); el del suelo es
# el terreno de cimentación más el relleno: la rasante sube por el trasdós
# (x = 1.8 m) hasta la coronación, recorre la cima del relleno hasta x = 16.0 m
# y baja por el lateral derecho. La franja delante del muro (x < 1.2 m) queda
# FUERA del dominio por encima de la rasante: allí no hay suelo (es el lado de
# la excavación), de modo que el frente y el canto de la puntera, y el
# paramento del fuste, son superficies libres del hormigón.
VERTICES_MURO = (
    (0.0, 0.0), (B, 0.0), (B, E_Z), (X_FUSTE_FIN, E_Z),
    (X_FUSTE_FIN, H_M), (X_PUNTERA_FIN, H_M), (X_PUNTERA_FIN, E_Z), (0.0, E_Z),
)
VERTICES_SUELO = (
    (X_MIN, Y_MIN), (X_MAX, Y_MIN), (X_MAX, H_M), (X_FUSTE_FIN, H_M),
    (X_FUSTE_FIN, E_Z), (B, E_Z), (B, 0.0), (0.0, 0.0), (X_MIN, 0.0),
)

# ---------------------------------------------------------------------------
# Parámetros de mallado. El terreno mide 24 m x 12 m de caja completa y el
# fuste solo 0.6 m de espesor: un tamaño global de 1.0 m resuelve el campo
# lejano (donde la perturbación del muro ha decaído) con una malla ligera, y
# el refinamiento local del muro y su entorno se prescribe con hipótesis 1D
# sobre grupos de aristas, la vía verificada en la hoja HS1 de Salome-Meca 9.x.
# ---------------------------------------------------------------------------
TAMANO_GLOBAL_MAX = 1.0         # tamaño máximo global de NETGEN [m]
TAMANO_GLOBAL_MIN = 0.015       # tamaño mínimo global: evita fragmentos [m]
SEGMENTOS_INTERFAZ = 40         # divisiones 1D de cada arista de la interfaz
SEGMENTOS_CONTORNO_MURO = 30    # divisiones 1D de cada arista libre del muro

# Nombres de grupo exactos que consumen los ficheros .comm de Code_Aster.
GRUPO_HORMIGON = "hormigon"
GRUPO_SUELO = "suelo"
GRUPO_BASE = "base"
GRUPO_LATERALES = "laterales"
GRUPO_SOBRECARGA = "sobrecarga"
GRUPO_CORONACION = "coronacion"

# Grupos GEOM auxiliares, solo para el mallado (no se proyectan al MED): la
# interfaz muro-suelo (conformidad y refinamiento del contacto) y el contorno
# libre del muro (refinamiento de la cara hormigon).
GRUPO_INTERFAZ = "interfaz_muro_suelo"
GRUPO_CONTORNO_MURO = "contorno_muro"

FICHERO_MED = "Mesh1_muro.med"


def _area_poligono(vertices):
    """Área de un polígono simple por la fórmula del cordón (shoelace).

    El resultado es positivo si los vértices están ordenados en sentido
    antihorario, como los dos polígonos de este script.
    """
    total = 0.0
    numero = len(vertices)
    for i in range(numero):
        x_1, y_1 = vertices[i]
        x_2, y_2 = vertices[(i + 1) % numero]
        total += x_1 * y_2 - x_2 * y_1
    return 0.5 * total


def verificar_cotas():
    """Comprueba que los parámetros reproducen las cotas de la especificación.

    Se ejecuta antes de construir ninguna geometría: si alguna cota no cuadra
    con la práctica (puntera 1.2 m, espesor del fuste 0.6 m, talón 2.4 m,
    canto de zapata 0.8 m, altura total 6.0 m), se aborta con error explícito
    en lugar de generar una malla sutilmente incorrecta. Devuelve las áreas de
    referencia: zapata 4.2 x 0.8 = 3.36 m2, fuste 0.6 x 5.2 = 3.12 m2, muro
    completo 6.48 m2, suelo (terreno más franja derecha más relleno) 227.28 m2.
    """
    dimensiones = {
        "puntera_m": X_PUNTERA_FIN,
        "espesor_fuste_m": X_FUSTE_FIN - X_PUNTERA_FIN,
        "talon_m": B - X_FUSTE_FIN,
        "canto_zapata_m": E_Z,
        "altura_total_m": H_M,
    }
    esperado = {
        "puntera_m": 1.2,
        "espesor_fuste_m": 0.6,
        "talon_m": 2.4,
        "canto_zapata_m": 0.8,
        "altura_total_m": 6.0,
    }
    for clave, valor in dimensiones.items():
        if abs(valor - esperado[clave]) > TOL_GEOM:
            raise RuntimeError(
                f"La cota {clave} = {valor} no coincide con la especificación "
                f"({esperado[clave]})."
            )

    area_zapata = B * E_Z
    area_fuste = (X_FUSTE_FIN - X_PUNTERA_FIN) * (H_M - E_Z)
    area_muro = _area_poligono(VERTICES_MURO)
    area_terreno = (X_MAX - X_MIN) * H_CIM
    area_franja = (X_MAX - B) * E_Z
    area_relleno = (X_MAX - X_FUSTE_FIN) * (H_M - E_Z)
    area_suelo = _area_poligono(VERTICES_SUELO)
    if abs(area_muro - (area_zapata + area_fuste)) > TOL_GEOM:
        raise RuntimeError("El polígono del muro no reproduce zapata más fuste.")
    if abs(area_suelo - (area_terreno + area_franja + area_relleno)) > TOL_GEOM:
        raise RuntimeError("El polígono del suelo no reproduce terreno más relleno.")
    return {
        "puntera_m": dimensiones["puntera_m"],
        "espesor_fuste_m": dimensiones["espesor_fuste_m"],
        "talon_m": dimensiones["talon_m"],
        "canto_zapata_m": dimensiones["canto_zapata_m"],
        "altura_total_m": dimensiones["altura_total_m"],
        "area_zapata_m2": area_zapata,
        "area_fuste_m2": area_fuste,
        "area_muro_m2": area_muro,
        "area_terreno_m2": area_terreno,
        "area_franja_derecha_m2": area_franja,
        "area_relleno_m2": area_relleno,
        "area_suelo_total_m2": area_suelo,
    }


def _cara_desde_poligono(vertices):
    """Cara plana a partir de la lista ordenada de vértices (z = 0).

    Forma canónica de la hoja HS1: MakeVertex + MakeEdge + MakeWire +
    MakeFace(cable, True). El orden antihorario de los vértices deja la cara
    con normal +Z, coherente con la convención de signos del .comm.
    """
    puntos = [geompy.MakeVertex(x, y, 0.0) for (x, y) in vertices]
    aristas = [
        geompy.MakeEdge(puntos[i], puntos[(i + 1) % len(puntos)])
        for i in range(len(puntos))
    ]
    contorno = geompy.MakeWire(aristas)
    return geompy.MakeFace(contorno, True)


def construir_geometria():
    """Construye las dos caras del problema y devuelve (cara_muro, cara_suelo).

    Las dos caras se definen por polígonos que comparten exactamente las
    coordenadas de la interfaz (solera, talón derecho, canto del talón y
    trasdós): la partición posterior puede así imprimir un contorno común sin
    huecos ni solapes.
    """
    verificar_cotas()
    cara_muro = _cara_desde_poligono(VERTICES_MURO)
    cara_suelo = _cara_desde_poligono(VERTICES_SUELO)
    return cara_muro, cara_suelo


def particionar(cara_muro, cara_suelo):
    """Partición bimaterial: compuesto de dos caras con interfaz compartida.

    ``MakePartition(ListShapes, ListTools, [], [], geompy.ShapeType["FACE"])``
    es la firma verificada en Salome-Meca 9.x (hoja HS1 de builder-02). El
    muro figura a la vez en ListShapes (para que su cara sobreviva en el
    resultado) y en ListTools (para que su contorno se imprima sobre la cara
    del suelo). El resultado es un compuesto con exactamente dos caras cuyas
    aristas de interfaz son subformas COMPARTIDAS: al mallarlo con una única
    malla, cada arista de interfaz se discretiza una vez y sus nodos sirven a
    los dos materiales. De ahí la conformidad: continuidad de ``DEPL`` en la
    interfaz muro-suelo sin elementos de contacto, y ``AFFE_MATERIAU`` por
    ``GROUP_MA`` (``hormigon`` y ``suelo``) sin solapes.
    """
    dominio = geompy.MakePartition(
        [cara_suelo, cara_muro], [cara_muro], [], [], geompy.ShapeType["FACE"]
    )
    numero_caras = len(
        geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["FACE"])
    )
    if numero_caras != 2:
        raise RuntimeError(
            "La partición ha devuelto "
            f"{numero_caras} caras (se esperaban exactamente 2: hormigon y suelo)."
        )
    return dominio


def mapear_caja(caja):
    """Convierte la caja de ``geompy.BoundingBox`` a (x_min, y_min, x_max, y_max).

    La API devuelve ``[Xmin, Xmax, Ymin, Ymax, Zmin, Zmax]`` (Guía de usuario de
    GEOM, herramientas de medida), NO el orden ``xmin, ymin, zmin, xmax, ymax,
    zmax`` que es el error habitual al desempaquetar. Función pura para que el
    orden sea comprobable sin Salome-Meca instalado.
    """
    x_min, x_max, y_min, y_max, _z_min, _z_max = caja
    return x_min, y_min, x_max, y_max


def caja_envolvente(forma):
    """Caja envolvente de una forma geométrica como (x_min, y_min, x_max, y_max)."""
    return mapear_caja(geompy.BoundingBox(forma))


def buscar_caras_materiales(dominio):
    """Identifica las caras hormigon y suelo por BoundingBox, nunca por índice.

    La cara del muro es la única cuya caja envolvente es [0, 0] x [4.2, 6.0];
    la del suelo es la única de caja [-8.0, -6.0] x [16.0, 6.0]. Un test por
    caja es inmune a la ordenación interna de OCC y detecta de paso cualquier
    partición con dimensiones erróneas. Una cara que no encaje en ninguna de
    las dos cajas esperadas se denuncia con error.
    """
    cara_hormigon = None
    cara_suelo = None
    for cara in geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["FACE"]):
        x_min, y_min, x_max, y_max = caja_envolvente(cara)
        es_hormigon = (
            abs(x_min) <= TOL_GEOM and abs(y_min) <= TOL_GEOM
            and abs(x_max - B) <= TOL_GEOM and abs(y_max - H_M) <= TOL_GEOM
        )
        es_suelo = (
            abs(x_min - X_MIN) <= TOL_GEOM and abs(y_min - Y_MIN) <= TOL_GEOM
            and abs(x_max - X_MAX) <= TOL_GEOM and abs(y_max - H_M) <= TOL_GEOM
        )
        if es_hormigon and cara_hormigon is None:
            cara_hormigon = cara
        elif es_suelo and cara_suelo is None:
            cara_suelo = cara
    if cara_hormigon is None or cara_suelo is None:
        raise RuntimeError(
            "No se han identificado las dos caras de material por BoundingBox."
        )
    return cara_hormigon, cara_suelo


def clasificar_aristas(candidatos):
    """Clasifica aristas por centroide y BoundingBox. Función pura y testable.

    ``candidatos`` es una lista de tuplas
    ``(x_cdg, y_cdg, x_min, y_min, x_max, y_max)``: centro de gravedad (CDG)
    y caja envolvente de cada arista del dominio particionado. Devuelve un
    diccionario con los índices por familia:

    - ``base``: borde inferior y = -6.0 m (apoyo pleno del .comm).
    - ``laterales``: bordes x = -8.0 m y x = 16.0 m (rodillos DX = 0).
    - ``sobrecarga``: cima y = 6.0 m con x_min >= X_FUSTE_FIN.
    - ``interfaz``: solera, talón derecho, canto del talón y trasdós.
    - ``contorno_muro``: superficie libre del hormigón (coronación, frente y
      canto de la puntera, paramento del fuste).
    - ``rasante_delantera``: rasante y = 0 m delante del muro (lado de la
      excavación), superficie libre del terreno.

    La regla de ``sobrecarga`` exige, además del centroide en y = H_M, que el
    extremo izquierdo del BoundingBox cumpla x_min >= X_FUSTE_FIN - TOL_GEOM:
    así la coronación del muro (x en [1.2, 1.8], centroide x = 1.5) queda
    excluida del grupo de carga, pues es superficie libre del hormigón y no
    coronación del relleno. Una arista que no encaje en familia conocida
    levanta RuntimeError, nunca se clasifica con un else ciego.
    """
    familias = {
        "base": [],
        "laterales": [],
        "sobrecarga": [],
        "interfaz": [],
        "contorno_muro": [],
        "rasante_delantera": [],
    }
    for indice, (x_cdg, y_cdg, x_0, y_0, x_1, y_1) in enumerate(candidatos):
        if (
            abs(y_cdg - Y_MIN) <= TOL_GEOM
            and abs(y_0 - Y_MIN) <= TOL_GEOM
            and abs(y_1 - Y_MIN) <= TOL_GEOM
        ):
            familias["base"].append(indice)
        elif abs(x_cdg - X_MIN) <= TOL_GEOM or abs(x_cdg - X_MAX) <= TOL_GEOM:
            familias["laterales"].append(indice)
        elif abs(y_cdg - H_M) <= TOL_GEOM:
            if min(x_0, x_1) >= X_FUSTE_FIN - TOL_GEOM:
                familias["sobrecarga"].append(indice)
            else:
                familias["contorno_muro"].append(indice)  # coronación del muro
        elif (
            abs(x_cdg - X_FUSTE_FIN) <= TOL_GEOM
            and y_0 >= E_Z - TOL_GEOM
            and y_1 <= H_M + TOL_GEOM
        ):
            familias["interfaz"].append(indice)  # trasdós del fuste
        elif (
            abs(y_cdg - E_Z) <= TOL_GEOM
            and x_0 >= X_FUSTE_FIN - TOL_GEOM
            and x_1 <= B + TOL_GEOM
        ):
            familias["interfaz"].append(indice)  # canto superior del talón
        elif (
            abs(x_cdg - B) <= TOL_GEOM
            and y_0 >= -TOL_GEOM
            and y_1 <= E_Z + TOL_GEOM
        ):
            familias["interfaz"].append(indice)  # plano derecho del talón
        elif (
            abs(y_cdg) <= TOL_GEOM
            and x_0 >= -TOL_GEOM
            and x_1 <= B + TOL_GEOM
        ):
            familias["interfaz"].append(indice)  # solera de la zapata
        elif (
            abs(y_cdg) <= TOL_GEOM
            and x_0 >= X_MIN - TOL_GEOM
            and x_1 <= X_PUNTERA_FIN + TOL_GEOM
        ):
            familias["rasante_delantera"].append(indice)  # rasante libre
        elif (
            abs(x_cdg) <= TOL_GEOM
            and y_0 >= -TOL_GEOM
            and y_1 <= E_Z + TOL_GEOM
        ):
            familias["contorno_muro"].append(indice)  # frente de la puntera
        elif (
            abs(y_cdg - E_Z) <= TOL_GEOM
            and x_0 >= -TOL_GEOM
            and x_1 <= X_PUNTERA_FIN + TOL_GEOM
        ):
            familias["contorno_muro"].append(indice)  # canto de la puntera
        elif (
            abs(x_cdg - X_PUNTERA_FIN) <= TOL_GEOM
            and y_0 >= E_Z - TOL_GEOM
            and y_1 <= H_M + TOL_GEOM
        ):
            familias["contorno_muro"].append(indice)  # paramento del fuste
        else:
            raise RuntimeError(
                "Arista no clasificable por centroide/BoundingBox: "
                f"CDG=({x_cdg:.6f}, {y_cdg:.6f}), "
                f"caja=({x_0:.6f}, {y_0:.6f}, {x_1:.6f}, {y_1:.6f})."
            )
    return familias


def crear_grupos_aristas(dominio):
    """Grupos GEOM de aristas sobre el dominio particionado.

    Las aristas se clasifican por el centro de gravedad (``MakeCDG`` más
    ``PointCoordinates``) y, para las familias de contorno, además por
    ``BoundingBox``, con tolerancia explícita TOL_GEOM y nunca por la posición
    en la lista devuelta por OCC. Los recuentos por familia son
    geométricamente fijos (13 aristas en el dominio particionado) y se
    comprueban uno a uno.

    Sobre la hipótesis de contorno: ``base`` recibe el apoyo pleno (DX = DY =
    0 en el .comm, estrato rígido bajo la cimentación). ``laterales`` son los
    rodillos horizontales (DX = 0) del dominio truncado: los planos x = -8.0 m
    y x = 16.0 m distan del muro más del doble de su altura, donde la
    perturbación del campo de desplazamientos ya es despreciable; anular solo
    DX deja libre el asentamiento DY y reproduce la lejanía del borde de un
    semiplano elástico sin sobre-restricción. ``sobrecarga`` recibe la carga
    repartida de la coronación del relleno.
    """
    aristas = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["EDGE"])
    candidatos = []
    for arista in aristas:
        x_cdg, y_cdg, _z_cdg = geompy.PointCoordinates(geompy.MakeCDG(arista))
        x_0, y_0, x_1, y_1 = caja_envolvente(arista)
        candidatos.append((x_cdg, y_cdg, x_0, y_0, x_1, y_1))
    familias = clasificar_aristas(candidatos)

    esperados = {"base": 1, "laterales": 2, "sobrecarga": 1,
                 "interfaz": 4, "contorno_muro": 4, "rasante_delantera": 1}
    for familia, cuenta in esperados.items():
        if len(familias[familia]) != cuenta:
            raise RuntimeError(
                f"La familia {familia} tiene {len(familias[familia])} aristas "
                f"(se esperaban {cuenta})."
            )
    rodillo_izquierdo = any(
        candidatos[i][0] < 0.0 for i in familias["laterales"]
    )
    rodillo_derecho = any(
        candidatos[i][0] > 0.0 for i in familias["laterales"]
    )
    if not (rodillo_izquierdo and rodillo_derecho):
        raise RuntimeError(
            "Los rodillos laterales no cubren los dos lados del dominio."
        )

    def _grupo_edge(indices):
        grupo = geompy.CreateGroup(dominio, geompy.ShapeType["EDGE"])
        geompy.UnionList(grupo, [aristas[i] for i in indices])
        return grupo

    return {
        GRUPO_BASE: _grupo_edge(familias["base"]),
        GRUPO_LATERALES: _grupo_edge(familias["laterales"]),
        GRUPO_SOBRECARGA: _grupo_edge(familias["sobrecarga"]),
        GRUPO_INTERFAZ: _grupo_edge(familias["interfaz"]),
        GRUPO_CONTORNO_MURO: _grupo_edge(familias["contorno_muro"]),
    }


def buscar_vertice_coronacion(dominio):
    """Localiza el vértice (1.2, 6.0, 0) como subforma del dominio particionado.

    La coronación se define como vértice de la esquina superior izquierda del
    fuste (no como punto medio de la coronación): el .comm mide allí DX con
    POST_RELEVE_T sobre GROUP_NO. Se busca sobre la forma RESULTADO de la
    partición para que sea una subforma genuina y ``GetSubShapeID`` devuelva
    un identificador válido.
    """
    for vertice in geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["VERTEX"]):
        x, y, _z = geompy.PointCoordinates(vertice)
        if abs(x - X_PUNTERA_FIN) <= TOL_GEOM and abs(y - H_M) <= TOL_GEOM:
            return vertice
    raise RuntimeError(
        f"No se ha encontrado el vértice de coronación ({X_PUNTERA_FIN}, {H_M}, 0)."
    )


def preparar_grupos(dominio):
    """Caras materiales, grupos de aristas y grupo del nodo de coronación.

    Toda identificación es geométrica (centroide y BoundingBox), nunca por
    índice. El grupo ``coronacion`` se crea como grupo de VÉRTICES para
    proyectarse después como grupo de NODOS (SMESH.NODE), que es lo que el
    .comm necesita con ``GROUP_NO``.
    """
    cara_hormigon, cara_suelo = buscar_caras_materiales(dominio)
    grupos_aristas = crear_grupos_aristas(dominio)
    vertice = buscar_vertice_coronacion(dominio)
    grupo_coronacion = geompy.CreateGroup(dominio, geompy.ShapeType["VERTEX"])
    geompy.AddObject(grupo_coronacion, geompy.GetSubShapeID(dominio, vertice))
    return {
        "cara_hormigon": cara_hormigon,
        "cara_suelo": cara_suelo,
        GRUPO_BASE: grupos_aristas[GRUPO_BASE],
        GRUPO_LATERALES: grupos_aristas[GRUPO_LATERALES],
        GRUPO_SOBRECARGA: grupos_aristas[GRUPO_SOBRECARGA],
        GRUPO_INTERFAZ: grupos_aristas[GRUPO_INTERFAZ],
        GRUPO_CONTORNO_MURO: grupos_aristas[GRUPO_CONTORNO_MURO],
        GRUPO_CORONACION: grupo_coronacion,
    }


def mallar(dominio, grupos):
    """Malla única NETGEN_1D2D sobre la geometría particionada, con
    refinamiento local del muro y su interfaz.

    Elección de tamaños:

    - Global máximo 1.0 m: el dominio mide 24 m x 12 m y el campo perturbado
      por el muro decae con la distancia; a varios metros del muro basta 1 m y
      la zona lejana queda representada con una malla ligera.
    - Global mínimo 0.015 m: por debajo de cualquier tamaño local prescrito;
      evita fragmentos degenerados en las esquinas de la huella del muro.
    - Interfaz, 40 segmentos por arista: solera 4.2/40 = 0.105 m, plano
      derecho del talón 0.8/40 = 0.020 m, canto del talón 2.4/40 = 0.060 m y
      trasdós 5.2/40 = 0.130 m. La interfaz transmite el empuje del relleno y
      bajo la puntera se forma el bulbo de plastificación, así que allí se
      concentra el refinamiento.
    - Contorno libre del muro, 30 segmentos por arista: paramento del fuste
      5.2/30 = 0.174 m (unas cuatro componentes en el espesor de 0.6 m al
      combinarse con el trasdós), coronación 0.6/30 = 0.020 m (donde se mide
      DX) y puntera 0.027-0.040 m.

    La hoja HS1 no verifica ninguna hipótesis de tamaño 2D por cara (no hay
    ``LocalSizeAtGroup`` documentado para NETGEN_1D2D), de modo que el tamaño
    local se prescribe por la única vía verificada: sub-mallas 1D ``Segment``
    más ``NumberOfSegments`` sobre grupos de aristas. El barrido 2D de NETGEN
    gradaciona desde ese contorno hacia el interior, con lo que densifica de
    hecho la cara ``hormigon`` y su entorno inmediato.
    """
    mesh1 = smesh.Mesh(dominio, "Mesh1")
    netgen = mesh1.Triangle(algo=smeshBuilder.NETGEN_1D2D)
    netgen.SetMaxSize(TAMANO_GLOBAL_MAX)
    netgen.SetMinSize(TAMANO_GLOBAL_MIN)

    # Refinamiento local, antes de Compute(): la sub-malla 1D fija el tamaño
    # en la interfaz muro-suelo (que además garantiza la conformidad 1D del
    # contacto) y en el contorno libre del muro.
    segmento_interfaz = mesh1.Segment(geom=grupos[GRUPO_INTERFAZ])
    segmento_interfaz.NumberOfSegments(SEGMENTOS_INTERFAZ)
    segmento_contorno = mesh1.Segment(geom=grupos[GRUPO_CONTORNO_MURO])
    segmento_contorno.NumberOfSegments(SEGMENTOS_CONTORNO_MURO)

    if not mesh1.Compute():
        raise RuntimeError("NETGEN_1D2D no ha podido mallar el dominio del muro.")

    # Proyección de todos los grupos, sobre la malla ya calculada; GroupOnGeom
    # recibe el objeto geométrico (no un índice). La coronación se proyecta
    # como grupo de NODOS: el .comm extrae DX con POST_RELEVE_T sobre
    # GROUP_NO, y la esquina (1.2, 6.0, 0) es el punto de medida del
    # desplazamiento horizontal de coronación del muro.
    mesh1.GroupOnGeom(grupos["cara_hormigon"], GRUPO_HORMIGON, SMESH.FACE)
    mesh1.GroupOnGeom(grupos["cara_suelo"], GRUPO_SUELO, SMESH.FACE)
    mesh1.GroupOnGeom(grupos[GRUPO_BASE], GRUPO_BASE, SMESH.EDGE)
    mesh1.GroupOnGeom(grupos[GRUPO_LATERALES], GRUPO_LATERALES, SMESH.EDGE)
    mesh1.GroupOnGeom(grupos[GRUPO_SOBRECARGA], GRUPO_SOBRECARGA, SMESH.EDGE)
    mesh1.GroupOnGeom(grupos[GRUPO_CORONACION], GRUPO_CORONACION, SMESH.NODE)

    return mesh1


def exportar(mesh1):
    """Exporta la malla a MED y devuelve la ruta escrita.

    La ruta se construye con pathlib a partir de la carpeta ``med/`` junto al
    script y es absoluta: el directorio de trabajo del proceso ``salome -t``
    no es el del script y ``ExportMED`` no crea carpetas. Es la unidad 20 de
    la convención de la práctica, reservada a la malla.
    """
    carpeta_med = Path(__file__).resolve().parent / "med"
    carpeta_med.mkdir(parents=True, exist_ok=True)
    ruta_med = carpeta_med / FICHERO_MED
    mesh1.ExportMED(str(ruta_med))
    return ruta_med


def main():
    """Flujo completo: cotas, geometría, partición, grupos, malla y MED."""
    verificar_cotas()
    cara_muro, cara_suelo = construir_geometria()
    dominio = particionar(cara_muro, cara_suelo)
    grupos = preparar_grupos(dominio)
    mesh1 = mallar(dominio, grupos)

    print(
        f"Malla Mesh1 (muro en ménsula): {mesh1.NbNodes()} nodos, "
        f"{mesh1.NbTriangles()} triángulos."
    )
    ruta_med = exportar(mesh1)
    print(f"Malla exportada en {ruta_med}")
    print(
        "Grupos del MED: hormigon, suelo (FACE); base, laterales, sobrecarga "
        "(EDGE); coronacion (NODE)."
    )

    if salome.sg.hasDesktop():
        salome.sg.updateObjBrowser()


if __name__ == "__main__":
    main()
