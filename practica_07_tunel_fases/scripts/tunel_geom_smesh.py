# -*- coding: utf-8 -*-
"""Geometria GEOM y mallas SMESH de la Practica 7: tunel excavado por fases.

Construye la geometria de un tunel circular profundo en deformacion plana
(``D_PLAN``) con simetria respecto al eje vertical (x >= 0) y genera dos mallas
MED coherentes para las cuatro etapas de calculo en Code_Aster v16.5:

1. ``Mesh1_tunel_sin_rev.med``: dominio exclusivo de macizo rocoso (sin
   revestimiento) para las etapas 1 (Kirsch elastico) y 2 (curva caracteristica
   del terreno con ``MOHR_COULOMB``).
2. ``Mesh1_tunel_con_rev.med``: particion conforme ``MakePartition`` de macizo
   rocoso mas anillo de hormigon proyectado (e = 0.30 m), compartiendo nodos
   exactos sobre la interfaz de excavacion ``contorno_tunel`` (r = 4.0 m), para
   las etapas 3 (sostenimiento inmediato, lambda_0 = 0) y 4 (sostenimiento
   diferido, lambda_0 = 0.50).

Uso desde linea de comandos:
    python3 tunel_geom_smesh.py --verificar-geometria
    salome -t tunel_geom_smesh.py
    SALOME_OUT_DIR=/ruta/salida salome -t tunel_geom_smesh.py
    salome -t tunel_geom_smesh.py args:--out-dir,/ruta/salida

Compatible con Python 3.6.5 (entorno Salome-Meca v2023).
"""

import argparse
import math
import os
import sys
from pathlib import Path

# ---------------------------------------------------------------------------
# Parametros geometricos en unidades SI [m]
# ---------------------------------------------------------------------------
R_TUNEL = 4.0            # radio de excavacion del tunel [m]
ESPESOR_REV = 0.30       # espesor del anillo de hormigon proyectado [m]
R_INTRADOS = R_TUNEL - ESPESOR_REV  # radio interior del revestimiento = 3.70 m
FACTOR_DOMINIO = 8.0     # borde exterior a 8R (error de frontera finita < 2%)
L_EXT = FACTOR_DOMINIO * R_TUNEL    # 32.0 m: x en [0, 32], y en [-32, 32]
TOL_GEOM = 1.0e-5        # tolerancia geometrica para seleccion determinista [m]

# ---------------------------------------------------------------------------
# Parametros de mallado SMESH (NETGEN_1D2D + sub-mallas 1D locales)
# ---------------------------------------------------------------------------
TAMANO_GLOBAL_MAX = 2.0      # tamano maximo en campo lejano [m]
TAMANO_GLOBAL_MIN = 0.05     # tamano minimo global [m]
SEGMENTOS_CUADRANTE = 24     # 24 segmentos por cuarto de circulo -> 48 en semicirculo
SEGMENTOS_ESPESOR_REV = 3    # 3 capas de elementos en el espesor e = 0.30 m

# Nombres exactos de grupos consumidos por los ficheros .comm
GRUPO_MACIZO = "macizo"
GRUPO_REVESTIMIENTO = "revestimiento"
GRUPO_SIMETRIA = "simetria"
GRUPO_BORDE_EXT = "borde_ext"
GRUPO_CONTORNO_TUNEL = "contorno_tunel"
GRUPO_INTRADOS_REV = "intrados_rev"
GRUPO_CLAVE = "clave"
GRUPO_HASTIAL = "hastial"
GRUPO_SOLERA = "solera"

# Grupo GEOM auxiliar solo para mallado 1D del espesor del revestimiento
GRUPO_AUX_ESPESOR_REV = "aux_espesor_rev"

FICHERO_MED_SIN_REV = "Mesh1_tunel_sin_rev.med"
FICHERO_MED_CON_REV = "Mesh1_tunel_con_rev.med"


def verificar_geometria():
    """Comprueba la coherencia geometrica en Python puro (sin Salome).

    Verifica cotas, relacion borde/radio, areas analiticas de ``macizo`` y
    ``revestimiento``, longitudes de contorno y coordenadas de los nodos
    notables (``clave``, ``hastial``, ``solera``).
    """
    if abs(R_TUNEL - 4.0) > TOL_GEOM:
        raise RuntimeError("R_TUNEL debe ser 4.0 m.")
    if abs(ESPESOR_REV - 0.30) > TOL_GEOM:
        raise RuntimeError("ESPESOR_REV debe ser 0.30 m.")
    if abs(R_INTRADOS - 3.70) > TOL_GEOM:
        raise RuntimeError("R_INTRADOS debe ser 3.70 m.")
    if abs(L_EXT - 32.0) > TOL_GEOM:
        raise RuntimeError("L_EXT debe ser 32.0 m (8R).")
    if R_INTRADOS <= 0.0 or R_TUNEL >= L_EXT:
        raise RuntimeError("Radios incompatibles con el dominio exterior.")
    if 2 * SEGMENTOS_CUADRANTE != 48:
        raise RuntimeError("El semicirculo contorno_tunel debe tener 48 segmentos.")

    area_caja = L_EXT * (2.0 * L_EXT)
    area_semicirculo_exc = 0.5 * math.pi * (R_TUNEL ** 2)
    area_semicirculo_int = 0.5 * math.pi * (R_INTRADOS ** 2)
    area_macizo = area_caja - area_semicirculo_exc
    area_revestimiento = area_semicirculo_exc - area_semicirculo_int
    area_total_con_rev = area_macizo + area_revestimiento

    if abs(area_total_con_rev - (area_caja - area_semicirculo_int)) > 1.0e-9:
        raise RuntimeError("Inconsistencia en la particion de areas.")

    long_contorno = math.pi * R_TUNEL
    long_intrados = math.pi * R_INTRADOS
    paso_contorno = long_contorno / (2 * SEGMENTOS_CUADRANTE)
    paso_espesor = ESPESOR_REV / SEGMENTOS_ESPESOR_REV

    # Factor de error teorico de frontera finita en cilindro de Lame (b_eq ~ 9R)
    b_eq = L_EXT * math.sqrt(4.0 / math.pi)
    err_stress_pct = 100.0 * (R_TUNEL ** 2) / (b_eq ** 2 - R_TUNEL ** 2)

    return {
        "R_tunel_m": R_TUNEL,
        "espesor_rev_m": ESPESOR_REV,
        "R_intrados_m": R_INTRADOS,
        "L_ext_m": L_EXT,
        "relacion_L_R": L_EXT / R_TUNEL,
        "area_macizo_m2": area_macizo,
        "area_revestimiento_m2": area_revestimiento,
        "area_total_con_rev_m2": area_total_con_rev,
        "longitud_contorno_tunel_m": long_contorno,
        "longitud_intrados_rev_m": long_intrados,
        "segmentos_contorno_tunel": 2 * SEGMENTOS_CUADRANTE,
        "paso_contorno_m": paso_contorno,
        "paso_espesor_rev_m": paso_espesor,
        "error_borde_finito_est_pct": err_stress_pct,
        "nodos_notables": {
            GRUPO_CLAVE: (0.0, R_TUNEL, 0.0),
            GRUPO_HASTIAL: (R_TUNEL, 0.0, 0.0),
            GRUPO_SOLERA: (0.0, -R_TUNEL, 0.0),
        },
    }


def _inicializar_salome():
    """Importa e inicializa Salome-Meca de forma diferida."""
    import salome

    salome.salome_init()
    import GEOM
    import SMESH
    from salome.geom import geomBuilder
    from salome.smesh import smeshBuilder

    geompy = geomBuilder.New()
    smesh = smeshBuilder.New()
    return salome, GEOM, SMESH, geompy, smesh, smeshBuilder


def _construir_caras_base(geompy):
    """Construye las caras planas ``cara_macizo`` y ``cara_revestimiento``.

    Cada semicircunferencia se divide en dos arcos de cuarto de circulo que
    convergen en y = 0, de modo que ``clave`` (0, 4, 0), ``hastial`` (4, 0, 0)
    y ``solera`` (0, -4, 0) son vertices geometricos exactos y nodos garantizados
    en ambas mallas.
    """
    diag = math.sqrt(0.5)

    # Vertices del contorno exterior rectangular (x en [0, L_EXT], y en [-L_EXT, L_EXT])
    v_inf_izq = geompy.MakeVertex(0.0, -L_EXT, 0.0)
    v_inf_der = geompy.MakeVertex(L_EXT, -L_EXT, 0.0)
    v_sup_der = geompy.MakeVertex(L_EXT, L_EXT, 0.0)
    v_sup_izq = geompy.MakeVertex(0.0, L_EXT, 0.0)

    # Vertices del contorno excavado (r = R_TUNEL = 4.0 m)
    v_clave = geompy.MakeVertex(0.0, R_TUNEL, 0.0)
    v_hastial = geompy.MakeVertex(R_TUNEL, 0.0, 0.0)
    v_solera = geompy.MakeVertex(0.0, -R_TUNEL, 0.0)
    v_mid_sup = geompy.MakeVertex(R_TUNEL * diag, R_TUNEL * diag, 0.0)
    v_mid_inf = geompy.MakeVertex(R_TUNEL * diag, -R_TUNEL * diag, 0.0)

    arc_tun_sup = geompy.MakeArc(v_clave, v_mid_sup, v_hastial)
    arc_tun_inf = geompy.MakeArc(v_hastial, v_mid_inf, v_solera)

    # Cara del macizo rocoso (contorno antihorario con normal +Z)
    e_inf = geompy.MakeEdge(v_inf_izq, v_inf_der)
    e_der = geompy.MakeEdge(v_inf_der, v_sup_der)
    e_sup = geompy.MakeEdge(v_sup_der, v_sup_izq)
    e_sim_sup = geompy.MakeEdge(v_sup_izq, v_clave)
    e_sim_inf = geompy.MakeEdge(v_solera, v_inf_izq)

    wire_macizo = geompy.MakeWire(
        [e_inf, e_der, e_sup, e_sim_sup, arc_tun_sup, arc_tun_inf, e_sim_inf]
    )
    cara_macizo = geompy.MakeFace(wire_macizo, True)

    # Vertices del intrados del revestimiento (r = R_INTRADOS = 3.70 m)
    vi_clave = geompy.MakeVertex(0.0, R_INTRADOS, 0.0)
    vi_hastial = geompy.MakeVertex(R_INTRADOS, 0.0, 0.0)
    vi_solera = geompy.MakeVertex(0.0, -R_INTRADOS, 0.0)
    vi_mid_sup = geompy.MakeVertex(R_INTRADOS * diag, R_INTRADOS * diag, 0.0)
    vi_mid_inf = geompy.MakeVertex(R_INTRADOS * diag, -R_INTRADOS * diag, 0.0)

    arc_int_sup = geompy.MakeArc(vi_clave, vi_mid_sup, vi_hastial)
    arc_int_inf = geompy.MakeArc(vi_hastial, vi_mid_inf, vi_solera)

    e_rev_sup = geompy.MakeEdge(v_clave, vi_clave)
    e_rev_inf = geompy.MakeEdge(vi_solera, v_solera)

    # Contorno del anillo semicircular de hormigon proyectado
    arc_tun_sup_rev = geompy.MakeArc(v_hastial, v_mid_sup, v_clave)
    arc_tun_inf_rev = geompy.MakeArc(v_solera, v_mid_inf, v_hastial)
    wire_rev = geompy.MakeWire(
        [arc_tun_inf_rev, arc_tun_sup_rev, e_rev_sup, arc_int_sup, arc_int_inf, e_rev_inf]
    )
    cara_revestimiento = geompy.MakeFace(wire_rev, True)

    return cara_macizo, cara_revestimiento


def _seleccionar_caras(geompy, dominio, con_revestimiento, ref_geom):
    """Clasifica caras por su area analitica (nunca por indices internos)."""
    caras = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["FACE"])
    esperadas = 2 if con_revestimiento else 1
    if len(caras) != esperadas:
        raise RuntimeError(
            "Se esperaban {} caras y se han encontrado {}.".format(esperadas, len(caras))
        )

    cara_macizo = None
    cara_rev = None
    area_macizo_ref = ref_geom["area_macizo_m2"]
    area_rev_ref = ref_geom["area_revestimiento_m2"]

    for cara in caras:
        area = geompy.BasicProperties(cara)[1]
        if abs(area - area_macizo_ref) / area_macizo_ref < 1.0e-3:
            cara_macizo = cara
        elif con_revestimiento and abs(area - area_rev_ref) / area_rev_ref < 1.0e-3:
            cara_rev = cara
        else:
            raise RuntimeError("Cara no reconocida con area = {:.6f} m2.".format(area))

    if cara_macizo is None:
        raise RuntimeError("No se ha encontrado la cara del macizo rocoso.")
    if con_revestimiento and cara_rev is None:
        raise RuntimeError("No se ha encontrado la cara del revestimiento.")

    grupos = {}
    grp_mac = geompy.CreateGroup(dominio, geompy.ShapeType["FACE"])
    geompy.AddObject(grp_mac, geompy.GetSubShapeID(dominio, cara_macizo))
    grupos[GRUPO_MACIZO] = grp_mac

    if con_revestimiento:
        grp_rev = geompy.CreateGroup(dominio, geompy.ShapeType["FACE"])
        geompy.AddObject(grp_rev, geompy.GetSubShapeID(dominio, cara_rev))
        grupos[GRUPO_REVESTIMIENTO] = grp_rev

    return grupos


def _seleccionar_aristas(geompy, dominio, con_revestimiento):
    """Clasifica todas las aristas por caja envolvente y punto medio parametrico.

    Se emplea ``MakeVertexOnCurve(arista, 0.5)`` en lugar del centroide para los
    arcos circulares, ya que el punto medio parametrico yace exactamente sobre
    el circulo (r = 4.00 m o r = 3.70 m).
    """
    aristas = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["EDGE"])
    familias = {
        GRUPO_SIMETRIA: [],
        GRUPO_BORDE_EXT: [],
        GRUPO_CONTORNO_TUNEL: [],
        GRUPO_INTRADOS_REV: [],
        GRUPO_AUX_ESPESOR_REV: [],
    }

    for arista in aristas:
        xmin, xmax, ymin, ymax, _zmin, _zmax = geompy.BoundingBox(arista)
        vm = geompy.MakeVertexOnCurve(arista, 0.5)
        xm, ym, _zm = geompy.PointCoordinates(vm)
        rm = math.hypot(xm, ym)

        # 1) Aristas sobre el eje de simetria x = 0
        if abs(xmin) <= TOL_GEOM and abs(xmax) <= TOL_GEOM:
            familias[GRUPO_SIMETRIA].append(arista)
            # Identificar los dos segmentos cortos del espesor del revestimiento
            if con_revestimiento and (max(abs(ymin), abs(ymax)) <= R_TUNEL + TOL_GEOM):
                familias[GRUPO_AUX_ESPESOR_REV].append(arista)
            continue

        # 2) Aristas del borde exterior (x = L_EXT, y = +L_EXT o y = -L_EXT)
        en_der = abs(xmin - L_EXT) <= TOL_GEOM and abs(xmax - L_EXT) <= TOL_GEOM
        en_sup = abs(ymin - L_EXT) <= TOL_GEOM and abs(ymax - L_EXT) <= TOL_GEOM
        en_inf = abs(ymin + L_EXT) <= TOL_GEOM and abs(ymax + L_EXT) <= TOL_GEOM
        if en_der or en_sup or en_inf:
            familias[GRUPO_BORDE_EXT].append(arista)
            continue

        # 3) Arcos del contorno excavado (r = R_TUNEL = 4.0 m)
        if abs(rm - R_TUNEL) <= 1.0e-3:
            familias[GRUPO_CONTORNO_TUNEL].append(arista)
            continue

        # 4) Arcos del intrados del revestimiento (r = R_INTRADOS = 3.70 m)
        if con_revestimiento and abs(rm - R_INTRADOS) <= 1.0e-3:
            familias[GRUPO_INTRADOS_REV].append(arista)
            continue

        raise RuntimeError(
            "Arista no clasificada: bbox=({:.3f},{:.3f},{:.3f},{:.3f}), r_m={:.4f}".format(
                xmin, xmax, ymin, ymax, rm
            )
        )

    # Comprobaciones de cardinalidad
    if len(familias[GRUPO_BORDE_EXT]) != 3:
        raise RuntimeError("Se esperaban 3 aristas en borde_ext.")
    if len(familias[GRUPO_CONTORNO_TUNEL]) != 2:
        raise RuntimeError("Se esperaban 2 arcos en contorno_tunel.")
    sim_esperadas = 4 if con_revestimiento else 2
    if len(familias[GRUPO_SIMETRIA]) != sim_esperadas:
        raise RuntimeError(
            "Se esperaban {} aristas en simetria y hay {}.".format(
                sim_esperadas, len(familias[GRUPO_SIMETRIA])
            )
        )
    if con_revestimiento:
        if len(familias[GRUPO_INTRADOS_REV]) != 2:
            raise RuntimeError("Se esperaban 2 arcos en intrados_rev.")
        if len(familias[GRUPO_AUX_ESPESOR_REV]) != 2:
            raise RuntimeError("Se esperaban 2 aristas en aux_espesor_rev.")

    grupos = {}
    for nombre, lista in familias.items():
        if not lista:
            continue
        grp = geompy.CreateGroup(dominio, geompy.ShapeType["EDGE"])
        geompy.UnionList(grp, lista)
        grupos[nombre] = grp
    return grupos


def _seleccionar_vertices_notables(geompy, dominio):
    """Localiza ``clave``, ``hastial`` y ``solera`` por coordenadas exactas."""
    objetivos = {
        GRUPO_CLAVE: (0.0, R_TUNEL),
        GRUPO_HASTIAL: (R_TUNEL, 0.0),
        GRUPO_SOLERA: (0.0, -R_TUNEL),
    }
    vertices = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["VERTEX"])
    grupos = {}
    for nombre, (xt, yt) in objetivos.items():
        encontrado = None
        for v in vertices:
            x, y, _z = geompy.PointCoordinates(v)
            if abs(x - xt) <= TOL_GEOM and abs(y - yt) <= TOL_GEOM:
                encontrado = v
                break
        if encontrado is None:
            raise RuntimeError(
                "No se ha encontrado el vertice {} en ({}, {}, 0).".format(nombre, xt, yt)
            )
        grp = geompy.CreateGroup(dominio, geompy.ShapeType["VERTEX"])
        geompy.AddObject(grp, geompy.GetSubShapeID(dominio, encontrado))
        grupos[nombre] = grp
    return grupos


def _mallar_dominio(smesh, SMESH, smeshBuilder, dominio, grupos, nombre_malla, con_revestimiento):
    """Genera la malla 2D NETGEN_1D2D con sub-mallas 1D locales y proyecta grupos."""
    mesh = smesh.Mesh(dominio, nombre_malla)
    netgen = mesh.Triangle(algo=smeshBuilder.NETGEN_1D2D)
    netgen.SetMaxSize(TAMANO_GLOBAL_MAX)
    netgen.SetMinSize(TAMANO_GLOBAL_MIN)

    # 24 segmentos por cuarto de circulo -> 48 segmentos exactos en el semicirculo
    seg_tunel = mesh.Segment(geom=grupos[GRUPO_CONTORNO_TUNEL])
    seg_tunel.NumberOfSegments(SEGMENTOS_CUADRANTE)

    if con_revestimiento:
        seg_int = mesh.Segment(geom=grupos[GRUPO_INTRADOS_REV])
        seg_int.NumberOfSegments(SEGMENTOS_CUADRANTE)
        seg_esp = mesh.Segment(geom=grupos[GRUPO_AUX_ESPESOR_REV])
        seg_esp.NumberOfSegments(SEGMENTOS_ESPESOR_REV)

    if not mesh.Compute():
        raise RuntimeError("NETGEN_1D2D no ha podido mallar {}.".format(nombre_malla))

    # Proyeccion de grupos FACE, EDGE y NODE al archivo MED
    mesh.GroupOnGeom(grupos[GRUPO_MACIZO], GRUPO_MACIZO, SMESH.FACE)
    if con_revestimiento:
        mesh.GroupOnGeom(grupos[GRUPO_REVESTIMIENTO], GRUPO_REVESTIMIENTO, SMESH.FACE)

    mesh.GroupOnGeom(grupos[GRUPO_SIMETRIA], GRUPO_SIMETRIA, SMESH.EDGE)
    mesh.GroupOnGeom(grupos[GRUPO_BORDE_EXT], GRUPO_BORDE_EXT, SMESH.EDGE)
    mesh.GroupOnGeom(grupos[GRUPO_CONTORNO_TUNEL], GRUPO_CONTORNO_TUNEL, SMESH.EDGE)
    if con_revestimiento:
        mesh.GroupOnGeom(grupos[GRUPO_INTRADOS_REV], GRUPO_INTRADOS_REV, SMESH.EDGE)

    mesh.GroupOnGeom(grupos[GRUPO_CLAVE], GRUPO_CLAVE, SMESH.NODE)
    mesh.GroupOnGeom(grupos[GRUPO_HASTIAL], GRUPO_HASTIAL, SMESH.NODE)
    mesh.GroupOnGeom(grupos[GRUPO_SOLERA], GRUPO_SOLERA, SMESH.NODE)

    return mesh


def generar_mallas(out_dir):
    """Construye ambas geometrias y exporta las dos mallas MED en ``out_dir``."""
    ref_geom = verificar_geometria()
    salome, _GEOM, SMESH, geompy, smesh, smeshBuilder = _inicializar_salome()

    carpeta = Path(out_dir).resolve()
    carpeta.mkdir(parents=True, exist_ok=True)

    cara_macizo, cara_revestimiento = _construir_caras_base(geompy)

    # 1) Malla solo macizo (sin revestimiento)
    grupos_sin = {}
    grupos_sin.update(_seleccionar_caras(geompy, cara_macizo, False, ref_geom))
    grupos_sin.update(_seleccionar_aristas(geompy, cara_macizo, False))
    grupos_sin.update(_seleccionar_vertices_notables(geompy, cara_macizo))
    mesh_sin = _mallar_dominio(
        smesh, SMESH, smeshBuilder, cara_macizo, grupos_sin, "Mesh1_sin_rev", False
    )
    ruta_sin = carpeta / FICHERO_MED_SIN_REV
    mesh_sin.ExportMED(str(ruta_sin))
    print(
        "Exportada {}: {} nodos, {} triangulos.".format(
            ruta_sin, mesh_sin.NbNodes(), mesh_sin.NbTriangles()
        )
    )

    # 2) Malla conforme bimaterial (macizo + revestimiento) mediante MakePartition
    dominio_con = geompy.MakePartition(
        [cara_macizo, cara_revestimiento],
        [cara_revestimiento],
        [],
        [],
        geompy.ShapeType["FACE"],
    )
    grupos_con = {}
    grupos_con.update(_seleccionar_caras(geompy, dominio_con, True, ref_geom))
    grupos_con.update(_seleccionar_aristas(geompy, dominio_con, True))
    grupos_con.update(_seleccionar_vertices_notables(geompy, dominio_con))
    mesh_con = _mallar_dominio(
        smesh, SMESH, smeshBuilder, dominio_con, grupos_con, "Mesh1_con_rev", True
    )
    ruta_con = carpeta / FICHERO_MED_CON_REV
    mesh_con.ExportMED(str(ruta_con))
    print(
        "Exportada {}: {} nodos, {} triangulos.".format(
            ruta_con, mesh_con.NbNodes(), mesh_con.NbTriangles()
        )
    )

    if salome.sg.hasDesktop():
        salome.sg.updateObjBrowser()

    return ruta_sin, ruta_con


def _parse_args(argv):
    parser = argparse.ArgumentParser(
        description="Geometria y mallas MED de la Practica 7 (tunel por fases)."
    )
    parser.add_argument(
        "--verificar-geometria",
        action="store_true",
        help="Ejecuta las comprobaciones geometricas en Python puro sin Salome.",
    )
    parser.add_argument(
        "--out-dir",
        default=None,
        help="Directorio de salida para los ficheros .med (alternativa a SALOME_OUT_DIR).",
    )
    args, _unknown = parser.parse_known_args(argv)
    return args


def main(argv=None):
    args = _parse_args(sys.argv[1:] if argv is None else argv)
    if args.verificar_geometria:
        res = verificar_geometria()
        print("Verificacion geometrica Practica 7 (tunel circular profundo):")
        print("  Radio excavacion R         = {:.2f} m".format(res["R_tunel_m"]))
        print("  Espesor revestimiento e    = {:.2f} m (R_int = {:.2f} m)".format(
            res["espesor_rev_m"], res["R_intrados_m"]
        ))
        print("  Dominio exterior L_ext     = {:.2f} m ({:.1f} R)".format(
            res["L_ext_m"], res["relacion_L_R"]
        ))
        print("  Area macizo                = {:.4f} m2".format(res["area_macizo_m2"]))
        print("  Area revestimiento         = {:.4f} m2".format(res["area_revestimiento_m2"]))
        print("  Segmentos contorno_tunel   = {} (paso = {:.3f} m)".format(
            res["segmentos_contorno_tunel"], res["paso_contorno_m"]
        ))
        print("  Capas espesor revestimiento= {} (paso = {:.3f} m)".format(
            SEGMENTOS_ESPESOR_REV, res["paso_espesor_rev_m"]
        ))
        print("  Error borde finito est.    = {:.2f} %".format(res["error_borde_finito_est_pct"]))
        print("  Verificacion OK.")
        return 0

    out_dir = args.out_dir or os.environ.get("SALOME_OUT_DIR")
    if not out_dir:
        out_dir = str(Path(__file__).resolve().parent / "med")

    generar_mallas(out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
