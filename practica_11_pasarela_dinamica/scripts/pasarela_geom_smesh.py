#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Geometria GEOM y malla SMESH 3D de la Practica 11: pasarela peatonal mixta.

Construye el modelo hibrido 3D (tablero de hormigon + dos vigas armadas
metalicas laterales + elemento discreto vertical para el amortiguador de masa
sintonizada TMD) de una pasarela peatonal simplemente apoyada de luz L = 32.0 m
y anchura W = 3.0 m en el plano z = 0.

Geometria parametrica (unidades SI):
- Tablero (``tablero``, ``DKT``): losa de hormigon en x en [0, 32.0] m,
  y en [0, 3.0] m, z = 0.0 m, canto h = 0.14 m. Particionado en 4 cuadrantes
  conformes respecto a x = 16.0 m e y = 1.5 m para garantizar un vertice exacto
  en el centro del vano (16.0, 1.5, 0.0).
- Vigas principales (``vigas``, ``POU_D_T``): dos vigas armadas metalicas
  doble T (H = 1.15 m, b_f = 0.32 m, t_f = 0.025 m, t_w = 0.012 m) a lo largo
  de los bordes longitudinales y = 0.0 m e y = 3.0 m, compartiendo exactamente
  los nodos de borde con la losa ``tablero``.
- Enlace vertical del TMD (``resorte_tmd``, ``DIS_T``): segmento vertical
  ``SEG2`` desde el nodo central del tablero ``centro`` (16.0, 1.5, 0.0) hasta
  el nodo inferior ``masa_tmd`` (16.0, 1.5, -0.5). El elemento puntual ``POI1``
  asociado a ``masa_tmd`` se crea en Code_Aster mediante ``CREA_MAILLAGE``.

Malla estructurada 100 % conforme (``Mesh1_pasarela.med``):
- ``NX = 32`` divisiones en X (dx = 1.0 m) y ``NY = 6`` divisiones en Y
  (dy = 0.5 m): 192 cuadrangulos ``QUAD4`` en ``tablero`` (relacion de aspecto
  2.0), 64 segmentos ``SEG2`` en ``vigas`` (32 por viga), 1 segmento ``SEG2``
  en ``resorte_tmd`` y 232 nodos totales (33 * 7 + 1).

Grupos exportados en ``Mesh1_pasarela.med``:
- Caras (``SMESH.FACE``): ``tablero`` (192 QUAD4).
- Aristas (``SMESH.EDGE``): ``vigas`` (64 SEG2), ``resorte_tmd`` (1 SEG2).
- Nodos (``SMESH.NODE``): ``apoyo_izq`` (7 nodos en x = 0), ``apoyo_der``
  (7 nodos en x = 32.0), ``centro`` (1 nodo en (16.0, 1.5, 0.0)),
  ``masa_tmd`` (1 nodo en (16.0, 1.5, -0.5)).

Ejecucion:
- En Salome-Meca (modo texto, Python 3.6.5):
  ``salome -t pasarela_geom_smesh.py -- --out-dir ./med``
  o bien mediante la variable de entorno ``SALOME_OUT_DIR``.
- Verificacion geometrica y analitica en Python puro (sin Salome-Meca):
  ``python3 pasarela_geom_smesh.py --verificar-geometria``
"""

import argparse
import math
import os
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Parametros geometricos y de mallado (unidades SI)
# ---------------------------------------------------------------------------
L_VANO = 32.0            # luz libre entre apoyos [m]
W_TABLERO = 3.0          # anchura del tablero [m]
H_LOSA = 0.14            # espesor de la losa de hormigon [m]
Z_TABLERO = 0.0          # cota del plano medio del tablero [m]
L_TMD = 0.50             # longitud del enlace vertical del TMD [m]
Z_TMD = Z_TABLERO - L_TMD  # cota del nodo masa_tmd (-0.50 m)

X_MEDIO = 0.5 * L_VANO   # 16.0 m
Y_MEDIO = 0.5 * W_TABLERO  # 1.5 m

NX = 32                  # divisiones longitudinales (par -> nodo exacto en L/2)
NY = 6                   # divisiones transversales (par -> nodo exacto en W/2)
TOL_GEOM = 1.0e-5        # tolerancia geometrica [m]

# Parametros fisicos y de seccion (coherentes con los .comm y postproceso)
E_C = 30.0e9             # modulo de Young del hormigon [Pa]
NU_C = 0.20              # coeficiente de Poisson del hormigon [-]
RHO_C = 2500.0           # densidad del hormigon [kg/m3]

E_S = 210.0e9            # modulo de Young del acero S355 [Pa]
NU_S = 0.30              # coeficiente de Poisson del acero [-]
RHO_S = 7850.0           # densidad del acero [kg/m3]
G_GRAV = 9.81            # aceleracion de la gravedad [m/s2]

# Viga armada metalica doble T (2 vigas laterales)
H_VIGA = 1.15            # canto total [m]
B_ALA = 0.32             # anchura de ala [m]
T_ALA = 0.025            # espesor de ala [m]
T_ALMA = 0.012           # espesor de alma [m]

# Nombres exactos de grupos consumidos por los ficheros .comm
GRUPO_TABLERO = "tablero"
GRUPO_VIGAS = "vigas"
GRUPO_RESORTE_TMD = "resorte_tmd"
GRUPO_APOYO_IZQ = "apoyo_izq"
GRUPO_APOYO_DER = "apoyo_der"
GRUPO_CENTRO = "centro"
GRUPO_MASA_TMD = "masa_tmd"

FICHERO_MED = "Mesh1_pasarela.med"


# ---------------------------------------------------------------------------
# Funciones matematicas puras (ejecutables sin Salome-Meca)
# ---------------------------------------------------------------------------
def propiedades_viga_doble_t() -> Dict[str, float]:
    """Calcula las propiedades geometricas de una viga armada doble T."""
    h_alma = H_VIGA - 2.0 * T_ALA
    area = 2.0 * B_ALA * T_ALA + h_alma * T_ALMA
    d_ala = 0.5 * (H_VIGA - T_ALA)
    iy = (
        2.0 * (B_ALA * (T_ALA ** 3) / 12.0 + B_ALA * T_ALA * (d_ala ** 2))
        + T_ALMA * (h_alma ** 3) / 12.0
    )
    iz = 2.0 * (T_ALA * (B_ALA ** 3) / 12.0) + h_alma * (T_ALMA ** 3) / 12.0
    jx = (2.0 * B_ALA * (T_ALA ** 3) + h_alma * (T_ALMA ** 3)) / 3.0
    a_sz = h_alma * T_ALMA
    a_sy = (5.0 / 6.0) * (2.0 * B_ALA * T_ALA)
    return {
        "h_alma": h_alma,
        "A": area,
        "IY": iy,
        "IZ": iz,
        "JX": jx,
        "AY": area / a_sy,
        "AZ": area / a_sz,
        "A_sz": a_sz,
    }


def verificar_geometria() -> Dict[str, float]:
    """Valida cotas, conectividad esperada, masa, rigidez y frecuencia f1."""
    if NX % 2 != 0 or NY % 2 != 0:
        raise ValueError("NX y NY deben ser pares para situar un nodo en el centro.")
    if L_VANO <= 0.0 or W_TABLERO <= 0.0 or H_LOSA <= 0.0 or L_TMD <= 0.0:
        raise ValueError("Todas las dimensiones geometricas deben ser positivas.")

    sec = propiedades_viga_doble_t()
    dx = L_VANO / float(NX)
    dy = W_TABLERO / float(NY)
    ar_quad = max(dx, dy) / min(dx, dy)

    n_quad = NX * NY
    n_seg_vigas = 2 * NX
    n_seg_tmd = 1
    n_nodos_tablero = (NX + 1) * (NY + 1)
    n_nodos_tot = n_nodos_tablero + 1
    n_nodos_apoyo = NY + 1

    m_losa = RHO_C * W_TABLERO * H_LOSA
    m_viga = RHO_S * sec["A"]
    m_tot = m_losa + 2.0 * m_viga
    m1_star = 0.5 * m_tot * L_VANO

    i_losa = W_TABLERO * (H_LOSA ** 3) / 12.0
    ei_tot = 2.0 * E_S * sec["IY"] + E_C * i_losa
    g_s = E_S / (2.0 * (1.0 + NU_S))
    ga_tot = 2.0 * g_s * sec["A_sz"]

    f1_eb = (math.pi / (2.0 * (L_VANO ** 2))) * math.sqrt(ei_tot / m_tot)
    phi_s = ((math.pi / L_VANO) ** 2) * ei_tot / ga_tot
    f1_timo = f1_eb / math.sqrt(1.0 + phi_s)

    q_sc = 4000.0 * W_TABLERO
    w_sc_eb = 5.0 * q_sc * (L_VANO ** 4) / (384.0 * ei_tot)
    w_lim = L_VANO / 500.0

    # Comprobaciones de sanidad geometrica y mecanica
    assert n_quad == 192, "Se esperan 192 elementos QUAD4 en tablero."
    assert n_seg_vigas == 64, "Se esperan 64 elementos SEG2 en vigas."
    assert n_nodos_tot == 232, "Se esperan 232 nodos totales."
    assert 1.90 <= f1_timo <= 2.15, "f1 fuera de la banda critica peatonal."
    assert w_sc_eb < w_lim, "La flecha estatica de sobrecarga supera L/500."

    return {
        "L": L_VANO,
        "W": W_TABLERO,
        "h_losa": H_LOSA,
        "L_tmd": L_TMD,
        "dx": dx,
        "dy": dy,
        "aspect_ratio": ar_quad,
        "n_quad": float(n_quad),
        "n_seg_vigas": float(n_seg_vigas),
        "n_seg_tmd": float(n_seg_tmd),
        "n_nodos_tot": float(n_nodos_tot),
        "n_nodos_apoyo": float(n_nodos_apoyo),
        "A_viga": sec["A"],
        "IY_viga": sec["IY"],
        "IZ_viga": sec["IZ"],
        "JX_viga": sec["JX"],
        "AY_viga": sec["AY"],
        "AZ_viga": sec["AZ"],
        "m_losa": m_losa,
        "m_viga": m_viga,
        "m_tot": m_tot,
        "M1_star": m1_star,
        "EI_tot": ei_tot,
        "f1_eb": f1_eb,
        "f1_timo": f1_timo,
        "w_sc_mm": w_sc_eb * 1.0e3,
        "w_lim_mm": w_lim * 1.0e3,
    }


def imprimir_verificacion(datos: Dict[str, float]) -> None:
    """Muestra por consola el resumen de verificacion geometrica y analitica."""
    print("===================================================================")
    print("Verificacion geometrica y analitica - Practica 11 (Pasarela 3D)")
    print("===================================================================")
    print(
        "Geometria: L = %.2f m, W = %.2f m, h_losa = %.2f m, L_tmd = %.2f m"
        % (datos["L"], datos["W"], datos["h_losa"], datos["L_tmd"])
    )
    print(
        "Malla estructurada: NX = %d (dx = %.2f m), NY = %d (dy = %.2f m), AR = %.2f"
        % (NX, datos["dx"], NY, datos["dy"], datos["aspect_ratio"])
    )
    print(
        "Conteos esperados: %d nodos, %d QUAD4 (tablero), %d SEG2 (vigas), %d SEG2 (TMD)"
        % (
            int(datos["n_nodos_tot"]),
            int(datos["n_quad"]),
            int(datos["n_seg_vigas"]),
            int(datos["n_seg_tmd"]),
        )
    )
    print(
        "Viga doble T: A = %.2f cm2, IY = %.4e m4, IZ = %.4e m4, JX = %.4e m4"
        % (
            datos["A_viga"] * 1.0e4,
            datos["IY_viga"],
            datos["IZ_viga"],
            datos["JX_viga"],
        )
    )
    print(
        "Cortante Timoshenko: AY = %.4f, AZ = %.4f"
        % (datos["AY_viga"], datos["AZ_viga"])
    )
    print(
        "Masa lineal: m_losa = %.2f kg/m, 2*m_viga = %.2f kg/m, m_tot = %.2f kg/m"
        % (datos["m_losa"], 2.0 * datos["m_viga"], datos["m_tot"])
    )
    print(
        "Rigidez y masa modal: EI_tot = %.4f GN.m2, M1* = %.1f kg"
        % (datos["EI_tot"] * 1.0e-9, datos["M1_star"])
    )
    print(
        "Frecuencia fundamental: f1_EB = %.4f Hz, f1_Timo = %.4f Hz"
        % (datos["f1_eb"], datos["f1_timo"])
    )
    print(
        "Flecha estatica sobrecarga (4 kN/m2): w_sc = %.2f mm < L/500 = %.1f mm [OK]"
        % (datos["w_sc_mm"], datos["w_lim_mm"])
    )
    print("Estado: verificacion geometrica y analitica superada.")


# ---------------------------------------------------------------------------
# Construccion en Salome-Meca (GEOM + SMESH, compatible con Python 3.6.5)
# ---------------------------------------------------------------------------
def _resolver_out_dir(cli_out_dir: Optional[str]) -> Path:
    """Determina la carpeta de salida para el fichero MED."""
    if cli_out_dir:
        return Path(cli_out_dir).resolve()
    env_dir = os.environ.get("SALOME_OUT_DIR", "").strip()
    if env_dir:
        return Path(env_dir).resolve()
    return (Path(__file__).resolve().parent / "med").resolve()


def _crear_cara_rect(
    geompy,
    x0: float,
    x1: float,
    y0: float,
    y1: float,
    z0: float,
):
    """Construye una cara rectangular plana en el plano z = z0."""
    p1 = geompy.MakeVertex(x0, y0, z0)
    p2 = geompy.MakeVertex(x1, y0, z0)
    p3 = geompy.MakeVertex(x1, y1, z0)
    p4 = geompy.MakeVertex(x0, y1, z0)
    wire = geompy.MakePolyline([p1, p2, p3, p4], True)
    return geompy.MakeFaceWires([wire], 1)


def ejecutar_salome(out_dir: Optional[str] = None) -> Path:
    """Genera geometria GEOM, malla estructurada SMESH y exporta el MED."""
    import salome
    from salome.geom import geomBuilder
    import SMESH
    from salome.smesh import smeshBuilder

    salome.salome_init()
    geompy = geomBuilder.New()
    smesh = smeshBuilder.New()

    # 1. Cuatro cuadrantes del tablero para situar un vertice exacto en (L/2, W/2, 0)
    f_so = _crear_cara_rect(geompy, 0.0, X_MEDIO, 0.0, Y_MEDIO, Z_TABLERO)
    f_se = _crear_cara_rect(geompy, X_MEDIO, L_VANO, 0.0, Y_MEDIO, Z_TABLERO)
    f_no = _crear_cara_rect(geompy, 0.0, X_MEDIO, Y_MEDIO, W_TABLERO, Z_TABLERO)
    f_ne = _crear_cara_rect(geompy, X_MEDIO, L_VANO, Y_MEDIO, W_TABLERO, Z_TABLERO)

    # 2. Enlace vertical del TMD desde el centro del vano hasta z = -0.50 m
    p_centro = geompy.MakeVertex(X_MEDIO, Y_MEDIO, Z_TABLERO)
    p_tmd = geompy.MakeVertex(X_MEDIO, Y_MEDIO, Z_TMD)
    seg_tmd = geompy.MakeEdge(p_centro, p_tmd)

    # Particion mixta SHAPE para compartir exactamente el vertice central
    dominio = geompy.MakePartition(
        [f_so, f_se, f_no, f_ne, seg_tmd],
        [],
        [],
        [],
        geompy.ShapeType["SHAPE"],
        0,
        [],
        0,
    )

    # 3. Seleccion determinista de grupos por coordenadas y cajas envolventes
    caras = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["FACE"])
    aristas = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["EDGE"])
    vertices = geompy.SubShapeAllSortedCentres(dominio, geompy.ShapeType["VERTEX"])

    ids_tablero = []  # type: List[int]
    for cara in caras:
        bb = geompy.BoundingBox(cara)
        # bb = (xmin, xmax, ymin, ymax, zmin, zmax)
        if abs(bb[4] - Z_TABLERO) <= TOL_GEOM and abs(bb[5] - Z_TABLERO) <= TOL_GEOM:
            ids_tablero.append(geompy.GetSubShapeID(dominio, cara))
    if len(ids_tablero) != 4:
        raise RuntimeError(
            "Se esperaban 4 caras en tablero y se encontraron %d." % len(ids_tablero)
        )

    ids_vigas = []  # type: List[int]
    ids_resorte_tmd = []  # type: List[int]
    ids_apoyo_izq = []  # type: List[int]
    ids_apoyo_der = []  # type: List[int]
    ids_aristas_x = []  # type: List[int]
    ids_aristas_y = []  # type: List[int]

    for arista in aristas:
        bb = geompy.BoundingBox(arista)
        xmin, xmax, ymin, ymax, zmin, zmax = bb
        dx = xmax - xmin
        dy = ymax - ymin
        dz = zmax - zmin
        aid = geompy.GetSubShapeID(dominio, arista)

        # Aristas longitudinales paralelas a X (longitud L/2 = 16.0 m)
        if abs(dx - X_MEDIO) <= TOL_GEOM and dy <= TOL_GEOM and dz <= TOL_GEOM:
            ids_aristas_x.append(aid)
            if abs(ymin) <= TOL_GEOM or abs(ymin - W_TABLERO) <= TOL_GEOM:
                ids_vigas.append(aid)
        # Aristas transversales paralelas a Y (longitud W/2 = 1.5 m)
        elif dx <= TOL_GEOM and abs(dy - Y_MEDIO) <= TOL_GEOM and dz <= TOL_GEOM:
            ids_aristas_y.append(aid)
            if abs(xmin) <= TOL_GEOM:
                ids_apoyo_izq.append(aid)
            elif abs(xmin - L_VANO) <= TOL_GEOM:
                ids_apoyo_der.append(aid)
        # Arista vertical del TMD (longitud 0.50 m en (16.0, 1.5, [-0.5, 0]))
        elif (
            dx <= TOL_GEOM
            and dy <= TOL_GEOM
            and abs(dz - L_TMD) <= TOL_GEOM
            and abs(xmin - X_MEDIO) <= TOL_GEOM
            and abs(ymin - Y_MEDIO) <= TOL_GEOM
        ):
            ids_resorte_tmd.append(aid)

    if len(ids_vigas) != 4:
        raise RuntimeError("Se esperaban 4 aristas en vigas, halladas: %d." % len(ids_vigas))
    if len(ids_resorte_tmd) != 1:
        raise RuntimeError(
            "Se esperaba 1 arista en resorte_tmd, halladas: %d." % len(ids_resorte_tmd)
        )
    if len(ids_apoyo_izq) != 2 or len(ids_apoyo_der) != 2:
        raise RuntimeError("No se localizaron correctamente las aristas de apoyo.")
    if len(ids_aristas_x) != 6 or len(ids_aristas_y) != 6:
        raise RuntimeError(
            "Conteo inesperado de aristas X/Y (%d, %d)."
            % (len(ids_aristas_x), len(ids_aristas_y))
        )

    id_centro = None  # type: Optional[int]
    id_masa_tmd = None  # type: Optional[int]
    for vtx in vertices:
        vx, vy, vz = geompy.PointCoordinates(vtx)
        if abs(vx - X_MEDIO) <= TOL_GEOM and abs(vy - Y_MEDIO) <= TOL_GEOM:
            if abs(vz - Z_TABLERO) <= TOL_GEOM:
                id_centro = geompy.GetSubShapeID(dominio, vtx)
            elif abs(vz - Z_TMD) <= TOL_GEOM:
                id_masa_tmd = geompy.GetSubShapeID(dominio, vtx)

    if id_centro is None or id_masa_tmd is None:
        raise RuntimeError("No se localizaron los vertices centro y masa_tmd.")

    def _crear_grupo(tipo: str, ids: Sequence[int], nombre: str):
        grp = geompy.CreateGroup(dominio, geompy.ShapeType[tipo])
        geompy.UnionIDs(grp, list(ids))
        grp.SetName(nombre)
        return grp

    grp_tablero = _crear_grupo("FACE", ids_tablero, GRUPO_TABLERO)
    grp_vigas = _crear_grupo("EDGE", ids_vigas, GRUPO_VIGAS)
    grp_resorte_tmd = _crear_grupo("EDGE", ids_resorte_tmd, GRUPO_RESORTE_TMD)
    grp_apoyo_izq = _crear_grupo("EDGE", ids_apoyo_izq, GRUPO_APOYO_IZQ)
    grp_apoyo_der = _crear_grupo("EDGE", ids_apoyo_der, GRUPO_APOYO_DER)
    grp_aristas_x = _crear_grupo("EDGE", ids_aristas_x, "aristas_x")
    grp_aristas_y = _crear_grupo("EDGE", ids_aristas_y, "aristas_y")
    grp_centro = _crear_grupo("VERTEX", [id_centro], GRUPO_CENTRO)
    grp_masa_tmd = _crear_grupo("VERTEX", [id_masa_tmd], GRUPO_MASA_TMD)

    # 4. Mallado estructurado SMESH (QUAD4 en tablero + SEG2 conformes)
    mesh1 = smesh.Mesh(dominio, "Mesh1_pasarela")
    algo_1d_glob = mesh1.Segment()
    algo_1d_glob.NumberOfSegments(1)

    algo_1d_x = mesh1.Segment(geom=grp_aristas_x)
    algo_1d_x.NumberOfSegments(NX // 2)

    algo_1d_y = mesh1.Segment(geom=grp_aristas_y)
    algo_1d_y.NumberOfSegments(NY // 2)

    algo_1d_tmd = mesh1.Segment(geom=grp_resorte_tmd)
    algo_1d_tmd.NumberOfSegments(1)

    mesh1.Quadrangle(algo=smeshBuilder.QUADRANGLE, geom=grp_tablero)

    if not mesh1.Compute():
        raise RuntimeError("SMESH no pudo calcular la malla estructurada.")

    coinc = mesh1.FindCoincidentNodes(TOL_GEOM)
    if coinc:
        mesh1.MergeNodes(coinc)

    # 5. Proyeccion de grupos a SMESH
    g_tab = mesh1.GroupOnGeom(grp_tablero, GRUPO_TABLERO, SMESH.FACE)
    g_vig = mesh1.GroupOnGeom(grp_vigas, GRUPO_VIGAS, SMESH.EDGE)
    g_tmd = mesh1.GroupOnGeom(grp_resorte_tmd, GRUPO_RESORTE_TMD, SMESH.EDGE)
    g_izq = mesh1.GroupOnGeom(grp_apoyo_izq, GRUPO_APOYO_IZQ, SMESH.NODE)
    g_der = mesh1.GroupOnGeom(grp_apoyo_der, GRUPO_APOYO_DER, SMESH.NODE)
    g_cen = mesh1.GroupOnGeom(grp_centro, GRUPO_CENTRO, SMESH.NODE)
    g_mas = mesh1.GroupOnGeom(grp_masa_tmd, GRUPO_MASA_TMD, SMESH.NODE)

    # Verificacion de conteos exactos en la malla resultante
    n_nodos = mesh1.NbNodes()
    n_quads = mesh1.NbQuadrangles()
    if n_nodos != (NX + 1) * (NY + 1) + 1:
        raise RuntimeError(
            "Numero de nodos inesperado: %d (esperado %d)."
            % (n_nodos, (NX + 1) * (NY + 1) + 1)
        )
    if n_quads != NX * NY:
        raise RuntimeError(
            "Numero de QUAD4 inesperado: %d (esperado %d)." % (n_quads, NX * NY)
        )
    if len(g_tab.GetIDs()) != NX * NY:
        raise RuntimeError("Grupo tablero con conteo inesperado.")
    if len(g_vig.GetIDs()) != 2 * NX:
        raise RuntimeError("Grupo vigas con conteo inesperado.")
    if len(g_tmd.GetIDs()) != 1:
        raise RuntimeError("Grupo resorte_tmd debe contener exactamente 1 SEG2.")
    if len(g_izq.GetIDs()) != NY + 1 or len(g_der.GetIDs()) != NY + 1:
        raise RuntimeError("Grupos de apoyo con conteo de nodos inesperado.")
    if len(g_cen.GetIDs()) != 1 or len(g_mas.GetIDs()) != 1:
        raise RuntimeError("Grupos centro y masa_tmd deben contener 1 nodo cada uno.")

    # 6. Exportacion del fichero MED
    carpeta_med = _resolver_out_dir(out_dir)
    carpeta_med.mkdir(parents=True, exist_ok=True)
    ruta_med = carpeta_med / FICHERO_MED
    mesh1.ExportMED(str(ruta_med))

    print(
        "Malla Mesh1_pasarela: %d nodos, %d QUAD4 (tablero), %d SEG2 (vigas), "
        "%d SEG2 (resorte_tmd) -> %s"
        % (n_nodos, n_quads, len(g_vig.GetIDs()), len(g_tmd.GetIDs()), ruta_med)
    )

    if salome.sg.hasDesktop():
        geompy.addToStudy(dominio, "dominio_pasarela")
        geompy.addToStudyInFather(dominio, grp_tablero, GRUPO_TABLERO)
        geompy.addToStudyInFather(dominio, grp_vigas, GRUPO_VIGAS)
        geompy.addToStudyInFather(dominio, grp_resorte_tmd, GRUPO_RESORTE_TMD)
        geompy.addToStudyInFather(dominio, grp_centro, GRUPO_CENTRO)
        geompy.addToStudyInFather(dominio, grp_masa_tmd, GRUPO_MASA_TMD)
        salome.sg.updateObjBrowser()

    return ruta_med


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Geometria y malla 3D de la Practica 11 (pasarela peatonal mixta "
            "con TMD). Use --verificar-geometria para validar parametros en "
            "Python puro sin Salome-Meca."
        )
    )
    parser.add_argument(
        "--verificar-geometria",
        action="store_true",
        help="verifica cotas, seccion, masa, rigidez y f1 sin requerir Salome-Meca",
    )
    parser.add_argument(
        "--out-dir",
        default=None,
        help="carpeta de salida para Mesh1_pasarela.med (tambien SALOME_OUT_DIR)",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args, _desconocidos = _parser().parse_known_args(argv)
    if args.verificar_geometria:
        datos = verificar_geometria()
        imprimir_verificacion(datos)
        return 0
    ejecutar_salome(out_dir=args.out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
