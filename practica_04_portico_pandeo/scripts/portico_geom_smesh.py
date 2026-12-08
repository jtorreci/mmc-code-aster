# -*- coding: utf-8 -*-
"""Portico metalico esbelto 2D (Practica 4): geometria GEOM y malla SMESH.

Construye el portico biempotrado de nave metalica (luz L = 8,0 m, altura
H = 6,0 m) en el plano XY (Z = 0) y genera la malla unidimensional conforme
de elementos SEG2 ``Mesh1_portico.med`` para las etapas de Code_Aster v16.5:

- Etapa 2 (``portico_lineal.comm``): estatica lineal 1D (``POU_D_T``).
- Etapa 3 (``portico_pandeo.comm``): pandeo lineal (``CALC_MODES``,
  ``MODE_FLAMB``).
- Etapa 4 (``portico_nolineal.comm``): no linealidad geometrica P-Delta con
  imperfeccion global EC3 (``POU_D_T_GD``, ``GROT_GDEP``).

Ejecucion en Salome-Meca v2023 (Python 3.6.5):

    salome -t portico_geom_smesh.py
    SALOME_OUT_DIR=/ruta/salida salome -t portico_geom_smesh.py
    salome -t portico_geom_smesh.py args:--out-dir,/ruta/salida

Verificacion geometrica y analitica en Python puro (sin Salome):

    python3 portico_geom_smesh.py --verificar-geometria

Grupos de malla exportados:
- ``pilar_izq``     (SMESH.EDGE): 24 elementos SEG2 en x = 0, y in [0, 6].
- ``pilar_der``     (SMESH.EDGE): 24 elementos SEG2 en x = 8, y in [0, 6].
- ``dintel``        (SMESH.EDGE): 32 elementos SEG2 en y = 6, x in [0, 8].
- ``base_izq``      (SMESH.NODE): vertice (0, 0, 0).
- ``base_der``      (SMESH.NODE): vertice (8, 0, 0).
- ``nudo_izq``      (SMESH.NODE): vertice (0, 6, 0).
- ``nudo_der``      (SMESH.NODE): vertice (8, 6, 0).
- ``centro_dintel`` (SMESH.NODE): vertice (4, 6, 0).
"""

import argparse
import math
import os
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Parametros geometricos y de mallado (unidades SI: metros)
# ---------------------------------------------------------------------------
LUZ_L = 8.0                # luz entre ejes de pilares [m]
ALTURA_H = 6.0             # altura libre de pilares [m]
TOL_GEOM = 1.0e-6          # tolerancia de clasificacion por coordenadas [m]

N_ELEM_PILAR = 24          # elementos SEG2 por pilar (dy = 0,25 m)
N_ELEM_DINTEL = 32         # elementos SEG2 en dintel (16 por semiluz, dx = 0,25 m)
LONGITUD_ELEM = 0.25       # longitud uniforme de segmento SEG2 [m]

# Nombres canonicos de grupos (referenciados en todos los .comm)
GRUPO_PILAR_IZQ = "pilar_izq"
GRUPO_PILAR_DER = "pilar_der"
GRUPO_DINTEL = "dintel"

GRUPO_BASE_IZQ = "base_izq"
GRUPO_BASE_DER = "base_der"
GRUPO_NUDO_IZQ = "nudo_izq"
GRUPO_NUDO_DER = "nudo_der"
GRUPO_CENTRO_DINTEL = "centro_dintel"

FICHERO_MED = "Mesh1_portico.med"

# Coordenadas exactas de los 5 vertices estructurales del portico
VERTICES_CLAVE = {
    GRUPO_BASE_IZQ: (0.0, 0.0, 0.0),
    GRUPO_BASE_DER: (LUZ_L, 0.0, 0.0),
    GRUPO_NUDO_IZQ: (0.0, ALTURA_H, 0.0),
    GRUPO_NUDO_DER: (LUZ_L, ALTURA_H, 0.0),
    GRUPO_CENTRO_DINTEL: (0.5 * LUZ_L, ALTURA_H, 0.0),
}


def clasificar_aristas_por_centroide(
    centroides: Sequence[Tuple[float, float, float]]
) -> Dict[str, List[int]]:
    """Clasifica las aristas del portico por centroide (nunca por indice fijo).

    Reglas deterministas en el plano XY (Z = 0):
    - ``pilar_izq``: x ~ 0 y 0 < y < H.
    - ``pilar_der``: x ~ L y 0 < y < H.
    - ``dintel``:    y ~ H y 0 < x < L (agrupa ambos semidinteles).
    """
    grupos = {
        GRUPO_PILAR_IZQ: [],
        GRUPO_PILAR_DER: [],
        GRUPO_DINTEL: [],
    }  # type: Dict[str, List[int]]

    for idx, (x, y, z) in enumerate(centroides):
        if abs(z) > TOL_GEOM:
            raise RuntimeError(
                "Arista fuera del plano Z=0 en centroide ({:.6f}, {:.6f}, {:.6f}).".format(
                    x, y, z
                )
            )
        if abs(x) <= TOL_GEOM and TOL_GEOM < y < ALTURA_H - TOL_GEOM:
            grupos[GRUPO_PILAR_IZQ].append(idx)
        elif abs(x - LUZ_L) <= TOL_GEOM and TOL_GEOM < y < ALTURA_H - TOL_GEOM:
            grupos[GRUPO_PILAR_DER].append(idx)
        elif abs(y - ALTURA_H) <= TOL_GEOM and TOL_GEOM < x < LUZ_L - TOL_GEOM:
            grupos[GRUPO_DINTEL].append(idx)
        else:
            raise RuntimeError(
                "Arista no clasificable por centroide ({:.6f}, {:.6f}, {:.6f}).".format(
                    x, y, z
                )
            )

    if len(grupos[GRUPO_PILAR_IZQ]) != 1:
        raise RuntimeError(
            "Se esperaba 1 arista en pilar_izq; encontradas: {}.".format(
                len(grupos[GRUPO_PILAR_IZQ])
            )
        )
    if len(grupos[GRUPO_PILAR_DER]) != 1:
        raise RuntimeError(
            "Se esperaba 1 arista en pilar_der; encontradas: {}.".format(
                len(grupos[GRUPO_PILAR_DER])
            )
        )
    if len(grupos[GRUPO_DINTEL]) != 2:
        raise RuntimeError(
            "Se esperaban 2 semiaristas en dintel; encontradas: {}.".format(
                len(grupos[GRUPO_DINTEL])
            )
        )
    return grupos


def clasificar_vertices_por_coordenada(
    coordenadas: Sequence[Tuple[float, float, float]]
) -> Dict[str, int]:
    """Asocia cada grupo nodal a su vertice por distancia euclidea."""
    encontrados = {}  # type: Dict[str, int]
    for nombre, (tx, ty, tz) in VERTICES_CLAVE.items():
        candidatos = []  # type: List[int]
        for idx, (x, y, z) in enumerate(coordenadas):
            dist = math.sqrt((x - tx) ** 2 + (y - ty) ** 2 + (z - tz) ** 2)
            if dist <= TOL_GEOM:
                candidatos.append(idx)
        if len(candidatos) != 1:
            raise RuntimeError(
                "El vertice '{}' ({:.3f}, {:.3f}, {:.3f}) ha devuelto {} coincidencias.".format(
                    nombre, tx, ty, tz, len(candidatos)
                )
            )
        encontrados[nombre] = candidatos[0]
    return encontrados


def verificar_geometria() -> Dict[str, object]:
    """Valida topologia, cotas, clasificacion determinista y conteo de malla."""
    # Centroides sinteticos de las 4 aristas construidas en GEOM
    centroides_aristas = [
        (0.0, 0.5 * ALTURA_H, 0.0),          # pilar_izq
        (0.25 * LUZ_L, ALTURA_H, 0.0),       # semidintel izquierdo
        (0.75 * LUZ_L, ALTURA_H, 0.0),       # semidintel derecho
        (LUZ_L, 0.5 * ALTURA_H, 0.0),        # pilar_der
    ]
    clasif_aristas = clasificar_aristas_por_centroide(centroides_aristas)

    lista_vertices = [
        VERTICES_CLAVE[GRUPO_BASE_IZQ],
        VERTICES_CLAVE[GRUPO_NUDO_IZQ],
        VERTICES_CLAVE[GRUPO_CENTRO_DINTEL],
        VERTICES_CLAVE[GRUPO_NUDO_DER],
        VERTICES_CLAVE[GRUPO_BASE_DER],
    ]
    clasif_vertices = clasificar_vertices_por_coordenada(lista_vertices)

    # Comprobacion exacta de discretizacion uniforme
    dx_pilar = ALTURA_H / float(N_ELEM_PILAR)
    dx_dintel = LUZ_L / float(N_ELEM_DINTEL)
    if abs(dx_pilar - LONGITUD_ELEM) > 1.0e-12:
        raise AssertionError("dx_pilar no coincide con LONGITUD_ELEM.")
    if abs(dx_dintel - LONGITUD_ELEM) > 1.0e-12:
        raise AssertionError("dx_dintel no coincide con LONGITUD_ELEM.")

    total_elementos = 2 * N_ELEM_PILAR + N_ELEM_DINTEL
    total_nodos = total_elementos + 1  # cadena abierta de barras conectadas
    longitud_total = 2.0 * ALTURA_H + LUZ_L

    return {
        "luz_L": LUZ_L,
        "altura_H": ALTURA_H,
        "longitud_total": longitud_total,
        "longitud_elem": LONGITUD_ELEM,
        "n_elem_pilar": N_ELEM_PILAR,
        "n_elem_dintel": N_ELEM_DINTEL,
        "total_elementos_seg2": total_elementos,
        "total_nodos": total_nodos,
        "grupos_aristas": clasif_aristas,
        "grupos_vertices": clasif_vertices,
        "fichero_med": FICHERO_MED,
    }


def imprimir_verificacion(datos: Dict[str, object]) -> None:
    """Imprime un resumen limpio de la verificacion geometrica."""
    print("=== Verificacion geometrica: Practica 4 (Portico metalico 2D) ===")
    print("  Luz L                 : {:.3f} m".format(datos["luz_L"]))
    print("  Altura H              : {:.3f} m".format(datos["altura_H"]))
    print("  Desarrollo total      : {:.3f} m".format(datos["longitud_total"]))
    print("  Tamano elemento SEG2  : {:.3f} m".format(datos["longitud_elem"]))
    print("  Elementos por pilar   : {}".format(datos["n_elem_pilar"]))
    print("  Elementos en dintel   : {}".format(datos["n_elem_dintel"]))
    print("  Total elementos SEG2  : {}".format(datos["total_elementos_seg2"]))
    print("  Total nodos           : {}".format(datos["total_nodos"]))
    print("  Grupos EDGE validados : {}".format(sorted(datos["grupos_aristas"].keys())))
    print("  Grupos NODE validados : {}".format(sorted(datos["grupos_vertices"].keys())))
    print("  Malla de salida       : {}".format(datos["fichero_med"]))
    print("VERIFICACION OK")


def resolver_carpeta_salida(out_dir_cli: Optional[str]) -> Path:
    """Resuelve la carpeta de salida para el fichero .med."""
    if out_dir_cli:
        return Path(out_dir_cli).expanduser().resolve()
    env_dir = os.environ.get("SALOME_OUT_DIR", "").strip()
    if env_dir:
        return Path(env_dir).expanduser().resolve()
    return (Path(__file__).resolve().parent / "med").resolve()


def ejecutar_salome(out_dir_cli: Optional[str] = None) -> Path:
    """Construye la geometria GEOM, malla con SMESH y exporta Mesh1_portico.med."""
    import salome

    salome.salome_init()

    import GEOM  # noqa: F401
    import SMESH
    from salome.geom import geomBuilder
    from salome.smesh import smeshBuilder

    geompy = geomBuilder.New()
    smesh = smeshBuilder.New()

    # 1. Vertices estructurales del portico en el plano XY (Z = 0)
    v_base_izq = geompy.MakeVertex(*VERTICES_CLAVE[GRUPO_BASE_IZQ])
    v_nudo_izq = geompy.MakeVertex(*VERTICES_CLAVE[GRUPO_NUDO_IZQ])
    v_centro = geompy.MakeVertex(*VERTICES_CLAVE[GRUPO_CENTRO_DINTEL])
    v_nudo_der = geompy.MakeVertex(*VERTICES_CLAVE[GRUPO_NUDO_DER])
    v_base_der = geompy.MakeVertex(*VERTICES_CLAVE[GRUPO_BASE_DER])

    # 2. Aristas orientadas: pilares de abajo hacia arriba (+Y), dintel (+X)
    e_pilar_izq = geompy.MakeEdge(v_base_izq, v_nudo_izq)
    e_dintel_izq = geompy.MakeEdge(v_nudo_izq, v_centro)
    e_dintel_der = geompy.MakeEdge(v_centro, v_nudo_der)
    e_pilar_der = geompy.MakeEdge(v_base_der, v_nudo_der)

    # 3. Particion 1D conforme: garantiza nodos compartidos en las esquinas
    portico = geompy.MakePartition(
        [e_pilar_izq, e_dintel_izq, e_dintel_der, e_pilar_der],
        [],
        [],
        [],
        geompy.ShapeType["EDGE"],
        0,
        [],
        0,
    )

    # 4. Seleccion determinista de subformas por centroide y coordenadas
    aristas = geompy.SubShapeAllSortedCentres(portico, geompy.ShapeType["EDGE"])
    centroides = [
        tuple(geompy.PointCoordinates(geompy.MakeCDG(arista)))
        for arista in aristas
    ]
    mapa_aristas = clasificar_aristas_por_centroide(centroides)

    grupos_edge_geom = {}
    for nombre, indices in mapa_aristas.items():
        grp = geompy.CreateGroup(portico, geompy.ShapeType["EDGE"])
        geompy.UnionList(grp, [aristas[i] for i in indices])
        grupos_edge_geom[nombre] = grp

    vertices = geompy.SubShapeAllSortedCentres(portico, geompy.ShapeType["VERTEX"])
    coords_vertices = [
        tuple(geompy.PointCoordinates(vert))
        for vert in vertices
    ]
    mapa_vertices = clasificar_vertices_por_coordenada(coords_vertices)

    grupos_vert_geom = {}
    for nombre, idx in mapa_vertices.items():
        grp = geompy.CreateGroup(portico, geompy.ShapeType["VERTEX"])
        geompy.AddObject(grp, geompy.GetSubShapeID(portico, vertices[idx]))
        grupos_vert_geom[nombre] = grp

    # 5. Mallado 1D uniforme SEG2 (dx = dy = 0,25 m -> 24 + 32 + 24 = 80 elementos)
    malla = smesh.Mesh(portico, "Mesh1_portico")
    algo_1d = malla.Segment()
    algo_1d.LocalLength(LONGITUD_ELEM, None, 1.0e-7)

    ok = malla.Compute()
    if not ok:
        raise RuntimeError("SMESH no pudo generar la malla 1D del portico.")

    n_elem_esp = 2 * N_ELEM_PILAR + N_ELEM_DINTEL
    n_nodos_esp = n_elem_esp + 1
    if malla.NbEdges() != n_elem_esp or malla.NbNodes() != n_nodos_esp:
        raise RuntimeError(
            "Conteo de malla inesperado: {} nodos, {} aristas (esperado: {}, {}).".format(
                malla.NbNodes(), malla.NbEdges(), n_nodos_esp, n_elem_esp
            )
        )

    # 6. Proyeccion de grupos GEOM a grupos SMESH (EDGE y NODE)
    for nombre, grp in grupos_edge_geom.items():
        malla.GroupOnGeom(grp, nombre, SMESH.EDGE)
    for nombre, grp in grupos_vert_geom.items():
        malla.GroupOnGeom(grp, nombre, SMESH.NODE)

    # 7. Exportacion a formato MED
    carpeta_salida = resolver_carpeta_salida(out_dir_cli)
    carpeta_salida.mkdir(parents=True, exist_ok=True)
    ruta_med = carpeta_salida / FICHERO_MED
    malla.ExportMED(str(ruta_med))

    print(
        "Malla 1D Mesh1_portico: {} nodos, {} elementos SEG2 -> {}".format(
            malla.NbNodes(), malla.NbEdges(), ruta_med
        )
    )

    if salome.sg.hasDesktop():
        geompy.addToStudy(portico, "portico_2d")
        for nombre, grp in grupos_edge_geom.items():
            geompy.addToStudyInFather(portico, grp, nombre)
        for nombre, grp in grupos_vert_geom.items():
            geompy.addToStudyInFather(portico, grp, nombre)
        salome.sg.updateObjBrowser()

    return ruta_med


def _construir_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Geometria GEOM y malla SMESH de la Practica 4 (portico metalico "
            "esbelto). Use --verificar-geometria en Python puro sin Salome-Meca."
        )
    )
    parser.add_argument(
        "--verificar-geometria",
        action="store_true",
        help="valida cotas, grupos deterministas y conteo SEG2 sin Salome-Meca",
    )
    parser.add_argument(
        "--out-dir",
        type=str,
        default=None,
        help="directorio de salida para Mesh1_portico.med (por defecto: SALOME_OUT_DIR o ./med)",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args, _desconocidos = _construir_parser().parse_known_args(argv)
    if args.verificar_geometria:
        datos = verificar_geometria()
        imprimir_verificacion(datos)
        return 0
    ejecutar_salome(out_dir_cli=args.out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
