#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Postproceso y análisis del efecto arco 3D de la Práctica 3.

Muro de contención en ménsula 3D (semimodelo simétrico en z = 0, longitud
total L_z = 24.0 m -> z en [0.0, 12.0] m, altura constante de muro H = 6.0 m)
con relleno de altura variable parabólica en el trasdós:

    h(z) = 6.0 - 3.5 * (z / 12.0)^2

comprobado en las tres secciones transversales de control z = 0.0 m
(h = 6.000 m), z = 6.0 m (h = 5.125 m) y z = 11.5 m (h = 2.786 m), junto con
los desplazamientos de coronación en el centro (z = 0) y en el extremo
(z = 12 m).

El script es Python 3 puro (librería estándar, sin dependencias externas) y:
- Recalcula las referencias por franjas 2D independientes en cada sección z
  (E_a,gran(z), E_0(z), E_el(z), E_a,coh(z)) y los totales exactos integrados
  en el semimuro (12 m) y en el muro completo (24 m).
- Lee los cortes verticales MACR_LIGN_COUPE (multibloque o tabla única) en
  z = 0.0, z = 6.0 y z = 11.5 m, integra E_h(z) = int_0^h(z) (-SIXX) dy y el
  centro de empujes y_E(z), y evalúa el efecto arco 3D (descarga relativa en
  la sección central profunda z = 0 y transferencia de empuje hacia las zonas
  más rígidas con menor relleno hacia z = 11.5 m).
- Extrae los desplazamientos de coronacion_centro (z = 0) y coronacion_extremo
  (z = 12 m) para calcular la relación u_x(z=0) / u_x(z=12) en régimen elástico
  y en Mohr-Coulomb, así como los extremos de V1, V2 y VMIS.

Uso:

    python3 postproceso_p03_3d.py --demo
    python3 postproceso_p03_3d.py \\
        --lineal resultados_muro_3d_lineal.csv \\
        --mc resultados_muro_3d_mc.csv \\
        --cortes-mc perfil_trasdos_3d_mc_z0.csv perfil_trasdos_3d_mc_z6.csv perfil_trasdos_3d_mc_z115.csv

Códigos de salida: 0 en éxito; 2 en error de fichero o formato (sin traceback).
"""

import argparse
import math
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# ----------------------------------------------------------------------------
# Parámetros geométricos y físicos SI (contrato numérico verificado)
# ----------------------------------------------------------------------------
H_MURO = 6.0       # m, altura constante del muro
H_MAX = 6.0        # m, altura máxima del relleno en z = 0
H_MIN = 2.5        # m, altura mínima del relleno en z = 12 m
L_Z_TOTAL = 24.0   # m, longitud total del muro
L_SEMI = 12.0      # m, semilongitud del modelo simétrico (z en [0, 12])

RHO_S = 1900.0     # kg/m3, densidad del suelo
E_S = 50.0e6       # Pa, módulo de Young del suelo
NU_S = 0.30        # -, coeficiente de Poisson del suelo
COH = 15.0e3       # Pa, cohesión c del suelo
PHI = 30.0         # grados, ángulo de rozamiento
PSI = 10.0         # grados, ángulo de dilatancia
G = 9.81           # m/s2, gravedad
Q_SUP = 20.0e3     # Pa, sobrecarga vertical uniforme sobre sobrecarga_3d

SECCIONES_Z = (0.0, 6.0, 11.5)
TOL_REL_AUTO = 1.0e-3
TOL_ABS_CERO = 1.0e-12

# Referencias teóricas por franjas 2D independientes (verificadas)
REF_H_BAR = 4.833333333333333
REF_SEMI_EA_GRAN = 1298.11   # kN (semimuro 12 m)
REF_SEMI_E0 = 1947.17        # kN (semimuro 12 m)
REF_SEMI_EA_COH = 403.14     # kN (semimuro 12 m)


class TablaError(Exception):
    """Error controlado al leer una tabla CSV de Code_Aster."""


# ----------------------------------------------------------------------------
# Funciones analíticas de referencia (franjas 2D independientes)
# ----------------------------------------------------------------------------
def altura_relleno(z: float) -> float:
    """Altura parabólica del relleno: h(z) = 6.0 - 3.5 * (z / 12.0)^2."""
    return H_MAX - (H_MAX - H_MIN) * (z / L_SEMI) ** 2


def altura_media_relleno() -> float:
    """Altura media exacta del relleno en [0, 12] m: 4.8333 m."""
    return H_MAX - (H_MAX - H_MIN) / 3.0


def gamma_suelo() -> float:
    return RHO_S * G


def ka_rankine() -> float:
    return math.tan(math.radians(45.0 - PHI / 2.0)) ** 2


def k_elastico() -> float:
    return NU_S / (1.0 - NU_S)


def k0_jaky() -> float:
    return 1.0 - math.sin(math.radians(PHI))


def z0_grieta_con_q() -> float:
    ka = ka_rankine()
    return (2.0 * COH / math.sqrt(ka) - Q_SUP) / gamma_suelo()


@dataclass
class ReferenciaFranja2D:
    """Referencias de empuje 2D independiente en una abscisa z dada."""

    z_m: float
    h_m: float
    e_vertical_kn_m: float
    ea_gran_kn_m: float
    e_el_kn_m: float
    e0_kn_m: float
    ea_coh_kn_m: float


@dataclass
class TotalesFranjas2D:
    """Empujes totales integrados exactamente sobre z en [0, 12] y [-12, 12]."""

    h_media_m: float
    semi_ea_gran_kn: float
    semi_e_el_kn: float
    semi_e0_kn: float
    semi_ea_coh_kn: float
    full_ea_gran_kn: float
    full_e_el_kn: float
    full_e0_kn: float
    full_ea_coh_kn: float


def referencia_franja_2d(z: float) -> ReferenciaFranja2D:
    """Empujes clásicos 2D (por metro de muro) para la altura local h(z)."""
    h = altura_relleno(z)
    gam = gamma_suelo()
    ka = ka_rankine()
    kel = k_elastico()
    k0 = k0_jaky()
    z0 = z0_grieta_con_q()

    e_vert = (0.5 * gam * h ** 2 + Q_SUP * h) / 1.0e3
    ea_gran = ka * e_vert
    e_el = kel * e_vert
    e0 = k0 * e_vert
    h_comp = max(0.0, h - max(0.0, z0))
    ea_coh = (0.5 * ka * gam * h_comp ** 2) / 1.0e3
    return ReferenciaFranja2D(
        z_m=z,
        h_m=h,
        e_vertical_kn_m=e_vert,
        ea_gran_kn_m=ea_gran,
        e_el_kn_m=e_el,
        e0_kn_m=e0,
        ea_coh_kn_m=ea_coh,
    )


def totales_franjas_2d() -> TotalesFranjas2D:
    """Integración analítica exacta de las franjas 2D en 12 m y 24 m."""
    gam = gamma_suelo()
    ka = ka_rankine()
    kel = k_elastico()
    k0 = k0_jaky()
    z0 = z0_grieta_con_q()
    dh = H_MAX - H_MIN

    int_h = L_SEMI * (H_MAX - dh / 3.0)
    int_h2 = L_SEMI * (H_MAX ** 2 - (2.0 / 3.0) * H_MAX * dh + (1.0 / 5.0) * dh ** 2)
    hc0 = H_MAX - z0
    int_hc2 = L_SEMI * (hc0 ** 2 - (2.0 / 3.0) * hc0 * dh + (1.0 / 5.0) * dh ** 2)

    int_ev = (0.5 * gam * int_h2 + Q_SUP * int_h) / 1.0e3
    semi_gran = ka * int_ev
    semi_el = kel * int_ev
    semi_e0 = k0 * int_ev
    semi_coh = (0.5 * ka * gam * int_hc2) / 1.0e3

    return TotalesFranjas2D(
        h_media_m=altura_media_relleno(),
        semi_ea_gran_kn=semi_gran,
        semi_e_el_kn=semi_el,
        semi_e0_kn=semi_e0,
        semi_ea_coh_kn=semi_coh,
        full_ea_gran_kn=2.0 * semi_gran,
        full_e_el_kn=2.0 * semi_el,
        full_e0_kn=2.0 * semi_e0,
        full_ea_coh_kn=2.0 * semi_coh,
    )


def _integrar_trapecios(xs: Sequence[float], ys: Sequence[float]) -> float:
    if len(xs) != len(ys) or len(xs) < 2:
        raise TablaError("se necesitan al menos dos puntos para integrar")
    pares = sorted(zip(xs, ys), key=lambda p: p[0])
    total = 0.0
    for (x0, y0), (x1, y1) in zip(pares[:-1], pares[1:]):
        total += 0.5 * (y0 + y1) * (x1 - x0)
    return total


def _es_numero(texto: str) -> bool:
    try:
        float(texto)
        return True
    except ValueError:
        return False


# ----------------------------------------------------------------------------
# Lectura de cortes verticales multi-sección y tablas globales 3D
# ----------------------------------------------------------------------------
@dataclass
class PuntoCorte3D:
    y: float
    z: float
    sixx: float
    siyy: Optional[float] = None
    sizz: Optional[float] = None
    sixz: Optional[float] = None
    v1: Optional[float] = None
    v2: Optional[float] = None


@dataclass
class ResultSeccion3D:
    """Empuje integrado e indicadores de efecto arco en una sección z."""

    origen: str
    z_m: float
    h_corte_m: float
    n_puntos: int
    eh_comp_kn_m: float
    eh_neto_kn_m: float
    ye_m: float
    k_eq: float
    ref_2d: ReferenciaFranja2D
    razon_vs_gran: float       # E_h,3D(z) / E_a,gran(z)
    razon_vs_e0: float         # E_h,3D(z) / E_0(z)
    razon_vs_coh: float        # E_h,3D(z) / E_a,coh(z)
    v2_max: Optional[float] = None
    v1_max: Optional[float] = None


@dataclass
class ResultGlobal3D:
    """Desplazamientos en centro/extremo y extremos globales en suelo 3D."""

    origen: str
    dx_centro: Optional[float]
    dy_centro: Optional[float]
    dx_extremo: Optional[float]
    dy_extremo: Optional[float]
    relacion_ux: Optional[float]  # |DX(z=0)| / |DX(z=12)|
    vmis_max: Optional[float]
    v1_max: Optional[float]
    v2_max: Optional[float]


def _es_cabecera_corte_3d(campos: List[str]) -> bool:
    no_vacios = [c for c in campos if c]
    if len(no_vacios) < 2 or any(" " in c for c in no_vacios):
        return False
    if any(_es_numero(c) for c in no_vacios):
        return False
    may = [c.upper() for c in no_vacios]
    tiene_y = any("COOR_Y" in c or "ABSC_CURV" in c for c in may)
    tiene_cmp = any(
        clave in c for c in may for clave in ("SIXX", "SIYY", "SIZZ", "V1", "V2")
    )
    return tiene_y and tiene_cmp


def leer_corte_3d(ruta: str, z_por_defecto: Optional[float] = None) -> List[PuntoCorte3D]:
    """Lee un CSV de corte vertical 3D (multibloque MACR_LIGN_COUPE o único)."""
    path = Path(ruta)
    if not path.is_file():
        raise TablaError(f"no existe el fichero de corte 3D: {path}")

    acumulado: Dict[int, Dict[str, float]] = {}
    col_map: Dict[str, int] = {}
    hay_cabecera = False
    z_detectado: Optional[float] = None

    with path.open("r", encoding="utf-8", errors="replace") as fichero:
        for linea in fichero:
            campos = [c.strip() for c in linea.rstrip("\r\n").split(",")]
            if not any(campos) or campos[0].startswith("#"):
                continue
            if _es_cabecera_corte_3d(campos):
                may = [c.upper() for c in campos]
                col_map = {}
                for idx, nombre in enumerate(may):
                    for clave in (
                        "COOR_Y",
                        "COOR_Z",
                        "ABSC_CURV",
                        "SIXX",
                        "SIYY",
                        "SIZZ",
                        "SIXZ",
                        "V1",
                        "V2",
                    ):
                        if clave in nombre and clave not in col_map:
                            if clave in ("V1", "V2") and "VMIS" in nombre:
                                continue
                            col_map[clave] = idx
                hay_cabecera = True
                continue
            if not col_map:
                continue
            while campos and campos[-1] == "":
                campos.pop()
            if "COOR_Y" in col_map and col_map["COOR_Y"] < len(campos):
                if not _es_numero(campos[col_map["COOR_Y"]]):
                    continue
                y_val = float(campos[col_map["COOR_Y"]])
            elif "ABSC_CURV" in col_map and col_map["ABSC_CURV"] < len(campos):
                if not _es_numero(campos[col_map["ABSC_CURV"]]):
                    continue
                y_val = float(campos[col_map["ABSC_CURV"]])
            else:
                continue

            if "COOR_Z" in col_map and col_map["COOR_Z"] < len(campos) and _es_numero(
                campos[col_map["COOR_Z"]]
            ):
                z_val = float(campos[col_map["COOR_Z"]])
                z_detectado = z_val
            elif z_por_defecto is not None:
                z_val = z_por_defecto
            elif z_detectado is not None:
                z_val = z_detectado
            else:
                z_val = 0.0

            clave_y = round(y_val * 1.0e6)
            entrada = acumulado.setdefault(clave_y, {"y": y_val, "z": z_val})
            for cmp_nom in ("SIXX", "SIYY", "SIZZ", "SIXZ", "V1", "V2"):
                idx_c = col_map.get(cmp_nom)
                if idx_c is not None and idx_c < len(campos) and _es_numero(campos[idx_c]):
                    entrada[cmp_nom] = float(campos[idx_c])

    if not hay_cabecera:
        raise TablaError(
            f"no se ha reconocido una cabecera de corte 3D (COOR_Y + SIXX) en {path}"
        )
    puntos = [
        PuntoCorte3D(
            y=d["y"],
            z=d["z"],
            sixx=d["SIXX"],
            siyy=d.get("SIYY"),
            sizz=d.get("SIZZ"),
            sixz=d.get("SIXZ"),
            v1=d.get("V1"),
            v2=d.get("V2"),
        )
        for d in (acumulado[k] for k in sorted(acumulado))
        if "SIXX" in d
    ]
    if len(puntos) < 2:
        raise TablaError(f"el corte 3D {path} contiene menos de dos puntos con SIXX")
    return puntos


def analizar_seccion_3d(ruta: str, z_explicito: Optional[float] = None) -> ResultSeccion3D:
    """Integra el empuje en una sección vertical y lo contrasta con la franja 2D."""
    puntos = leer_corte_3d(ruta, z_por_defecto=z_explicito)
    pts = sorted(puntos, key=lambda p: p.y)
    z_m = z_explicito if z_explicito is not None else pts[0].z
    ys = [p.y for p in pts]
    p_net = [-p.sixx for p in pts]
    p_comp = [max(0.0, -p.sixx) for p in pts]
    eh_net = _integrar_trapecios(ys, p_net) / 1.0e3
    eh_comp = _integrar_trapecios(ys, p_comp) / 1.0e3
    mom = _integrar_trapecios(ys, [(y - ys[0]) * pc for y, pc in zip(ys, p_comp)]) / 1.0e3
    ye = mom / eh_comp if eh_comp > TOL_ABS_CERO else 0.0

    ref = referencia_franja_2d(z_m)
    k_eq = eh_comp / ref.e_vertical_kn_m if ref.e_vertical_kn_m > 0.0 else 0.0
    v1s = [p.v1 for p in pts if p.v1 is not None]
    v2s = [p.v2 for p in pts if p.v2 is not None]

    return ResultSeccion3D(
        origen=str(ruta),
        z_m=z_m,
        h_corte_m=ys[-1] - ys[0],
        n_puntos=len(pts),
        eh_comp_kn_m=eh_comp,
        eh_neto_kn_m=eh_net,
        ye_m=ye,
        k_eq=k_eq,
        ref_2d=ref,
        razon_vs_gran=eh_comp / ref.ea_gran_kn_m if ref.ea_gran_kn_m > 0.0 else 0.0,
        razon_vs_e0=eh_comp / ref.e0_kn_m if ref.e0_kn_m > 0.0 else 0.0,
        razon_vs_coh=eh_comp / ref.ea_coh_kn_m if ref.ea_coh_kn_m > 0.0 else 0.0,
        v2_max=max(v2s) if v2s else None,
        v1_max=max(v1s) if v1s else None,
    )


def integrar_empuje_total_3d(secciones: Sequence[ResultSeccion3D]) -> Tuple[float, float]:
    """Estima el empuje total en el semimuro (12 m) y muro completo (24 m).

    Integra por trapecios sobre las secciones muestreadas ordenadas en z; si
    la última estación es z < 12 m (p. ej. z = 11.5 m), extrapola hasta
    z = 12.0 m escalando con la razón de franjas 2D E_a,gran(12)/E_a,gran(z_ult).
    """
    ord_sec = sorted(secciones, key=lambda s: s.z_m)
    zs = [s.z_m for s in ord_sec]
    ehs = [s.eh_comp_kn_m for s in ord_sec]
    if zs[-1] < L_SEMI - 1.0e-3:
        ref_ult = referencia_franja_2d(zs[-1])
        ref_ext = referencia_franja_2d(L_SEMI)
        escala = ref_ext.ea_gran_kn_m / ref_ult.ea_gran_kn_m
        zs.append(L_SEMI)
        ehs.append(ehs[-1] * escala)
    semi_kn = _integrar_trapecios(zs, ehs)
    return semi_kn, 2.0 * semi_kn


def leer_global_3d(ruta: str) -> ResultGlobal3D:
    """Lee resultados_muro_3d_*.csv (bloques EXTREMA + EXTRACTION centro/extremo)."""
    path = Path(ruta)
    if not path.is_file():
        raise TablaError(f"no existe el fichero global 3D: {path}")

    dx_centro: Optional[float] = None
    dy_centro: Optional[float] = None
    dx_extremo: Optional[float] = None
    dy_extremo: Optional[float] = None
    vmis_vals: List[float] = []
    v1_vals: List[float] = []
    v2_vals: List[float] = []

    modo: Optional[str] = None  # 'tidy' o 'extraccion'
    cols: Dict[str, int] = {}
    hay_datos = False

    with path.open("r", encoding="utf-8", errors="replace") as fichero:
        for linea in fichero:
            campos = [c.strip() for c in linea.rstrip("\r\n").split(",")]
            if not any(campos) or campos[0].startswith("#"):
                continue
            no_vacios = [c for c in campos if c]
            es_cab = (
                len(no_vacios) >= 2
                and not any(" " in c for c in no_vacios)
                and not any(_es_numero(c) for c in no_vacios)
            )
            if es_cab:
                may = [c.upper() for c in campos]
                if any("INTITULE" in c for c in may) and any("VALE" in c for c in may):
                    modo = "tidy"
                    cols = {
                        "INTITULE": next(i for i, c in enumerate(may) if "INTITULE" in c),
                        "VALE": next(i for i, c in enumerate(may) if "VALE" in c),
                        "EXTREMA": next(
                            (i for i, c in enumerate(may) if "EXTREMA" in c), -1
                        ),
                    }
                    continue
                if any("DX" in c for c in may):
                    modo = "extraccion"
                    cols = {
                        "INTITULE": next(
                            (i for i, c in enumerate(may) if "INTITULE" in c), -1
                        ),
                        "DX": next(i for i, c in enumerate(may) if "DX" in c),
                        "DY": next((i for i, c in enumerate(may) if "DY" in c), -1),
                        "COOR_Z": next(
                            (i for i, c in enumerate(may) if "COOR_Z" in c), -1
                        ),
                    }
                    continue

            if modo == "tidy":
                i_int, i_val, i_ext = cols["INTITULE"], cols["VALE"], cols["EXTREMA"]
                if len(campos) <= max(i_int, i_val) or not _es_numero(campos[i_val]):
                    continue
                if i_ext >= 0 and i_ext < len(campos) and campos[i_ext].upper().startswith("MIN"):
                    continue
                tag = campos[i_int].upper()
                val = float(campos[i_val])
                hay_datos = True
                if "VMIS" in tag:
                    vmis_vals.append(val)
                elif "V1" in tag:
                    v1_vals.append(val)
                elif "V2" in tag:
                    v2_vals.append(val)
            elif modo == "extraccion":
                i_dx = cols["DX"]
                if len(campos) <= i_dx or not _es_numero(campos[i_dx]):
                    continue
                dx_val = float(campos[i_dx])
                i_dy = cols["DY"]
                dy_val = (
                    float(campos[i_dy])
                    if i_dy >= 0 and i_dy < len(campos) and _es_numero(campos[i_dy])
                    else None
                )
                i_int = cols["INTITULE"]
                tag = campos[i_int].lower() if i_int >= 0 and i_int < len(campos) else ""
                i_z = cols["COOR_Z"]
                z_val = (
                    float(campos[i_z])
                    if i_z >= 0 and i_z < len(campos) and _es_numero(campos[i_z])
                    else None
                )
                hay_datos = True
                if "centro" in tag or (z_val is not None and abs(z_val) < 1.0):
                    dx_centro, dy_centro = dx_val, dy_val
                elif "extremo" in tag or (z_val is not None and abs(z_val - L_SEMI) < 1.0):
                    dx_extremo, dy_extremo = dx_val, dy_val

    if not hay_datos:
        raise TablaError(f"no se encontraron datos 3D legibles en {path}")

    relacion_ux: Optional[float] = None
    if dx_centro is not None and dx_extremo is not None and abs(dx_extremo) > TOL_ABS_CERO:
        relacion_ux = abs(dx_centro) / abs(dx_extremo)

    return ResultGlobal3D(
        origen=str(path),
        dx_centro=dx_centro,
        dy_centro=dy_centro,
        dx_extremo=dx_extremo,
        dy_extremo=dy_extremo,
        relacion_ux=relacion_ux,
        vmis_max=max(vmis_vals) if vmis_vals else None,
        v1_max=max(v1_vals) if v1_vals else None,
        v2_max=max(v2_vals) if v2_vals else None,
    )


# ----------------------------------------------------------------------------
# Informe 3D
# ----------------------------------------------------------------------------
def construir_informe_3d(
    etiqueta: str,
    secciones_el: Optional[Sequence[ResultSeccion3D]] = None,
    secciones_mc: Optional[Sequence[ResultSeccion3D]] = None,
    global_el: Optional[ResultGlobal3D] = None,
    global_mc: Optional[ResultGlobal3D] = None,
) -> str:
    """Construye el informe comparativo 3D vs. franjas 2D y efecto arco."""
    tot = totales_franjas_2d()
    sep = "-" * 78
    lineas: List[str] = [
        sep,
        "  Práctica 3 (3D): muro en ménsula con relleno parabólico — efecto arco 3D",
        f"  Origen de los datos: {etiqueta}",
        sep,
        f"  Geometría 3D: L_z = {L_Z_TOTAL:.1f} m (semimodelo z en [0, {L_SEMI:.1f}] m) ; "
        f"H_muro = {H_MURO:.1f} m constante",
        f"  Relleno h(z): 6.0 - 3.5*(z/12)^2 -> h(0)=6.000 m ; h(6)=5.125 m ; "
        f"h(11.5)={altura_relleno(11.5):.4f} m ; h(12)=2.500 m ; h_bar={tot.h_media_m:.4f} m",
        "",
        "  Referencias por franjas 2D independientes (sin efecto arco):",
        "    {:<18s}{:>8s}{:>13s}{:>13s}{:>13s}".format(
            "Sección / total", "h [m]", "Ea,gran", "E0", "Ea,coh"
        ),
    ]
    for z in (0.0, 6.0, 11.5, 12.0):
        r = referencia_franja_2d(z)
        lineas.append(
            f"    z = {z:<5.1f} m       {r.h_m:8.3f}"
            f"{r.ea_gran_kn_m:10.2f} kN/m"
            f"{r.e0_kn_m:10.2f} kN/m"
            f"{r.ea_coh_kn_m:10.2f} kN/m"
        )
    lineas.append(
        f"    {'Semimuro (12 m)':<18s}{'—':>8s}"
        f"{tot.semi_ea_gran_kn:10.2f} kN  "
        f"{tot.semi_e0_kn:10.2f} kN  "
        f"{tot.semi_ea_coh_kn:10.2f} kN"
    )
    lineas.append(
        f"    {'Muro total (24 m)':<18s}{'—':>8s}"
        f"{tot.full_ea_gran_kn:10.2f} kN  "
        f"{tot.full_e0_kn:10.2f} kN  "
        f"{tot.full_ea_coh_kn:10.2f} kN"
    )

    for titulo, lista in (
        ("Empujes 3D — Etapa elástica lineal", secciones_el),
        ("Empujes 3D — Etapa Mohr-Coulomb", secciones_mc),
    ):
        if not lista:
            continue
        ord_s = sorted(lista, key=lambda s: s.z_m)
        semi_3d, full_3d = integrar_empuje_total_3d(ord_s)
        lineas.append("")
        lineas.append(f"  {titulo}:")
        lineas.append(
            "    {:<10s}{:>11s}{:>9s}{:>10s}{:>11s}{:>11s}{:>11s}".format(
                "z [m]", "Eh,3D", "yE [m]", "K_eq", "3D/Ea,gr", "3D/E0", "V2_max"
            )
        )
        for s in ord_s:
            v2_txt = f"{s.v2_max:.2e}" if s.v2_max is not None else "—"
            lineas.append(
                f"    {s.z_m:<10.1f}{s.eh_comp_kn_m:8.2f} kN/m"
                f"{s.ye_m:8.3f}{s.k_eq:10.4f}{s.razon_vs_gran:11.3f}"
                f"{s.razon_vs_e0:11.3f}{v2_txt:>11s}"
            )
        lineas.append(
            f"    Total 3D integrado: semimuro = {semi_3d:.1f} kN ; "
            f"muro completo (24 m) = {full_3d:.1f} kN "
            f"({semi_3d / tot.semi_ea_gran_kn:.3f} x Ea,gran ; "
            f"{semi_3d / tot.semi_e0_kn:.3f} x E0)"
        )
        if len(ord_s) >= 2:
            indice_arco = ord_s[0].razon_vs_gran / ord_s[-1].razon_vs_gran
            lineas.append(
                f"    Índice de efecto arco 3D [ (3D/2D)_z=0 / (3D/2D)_z={ord_s[-1].z_m:g} ] "
                f"= {indice_arco:.3f}"
                + (
                    " (< 1: descarga del centro hacia los flancos más rígidos)"
                    if indice_arco < 1.0
                    else " (>= 1: sin descarga central apreciable)"
                )
            )

    if global_el is not None or global_mc is not None:
        lineas.append("")
        lineas.append("  Desplazamientos de coronación (centro z = 0 vs. extremo z = 12 m):")
        for nombre, g in (("Elástico lineal", global_el), ("Mohr-Coulomb   ", global_mc)):
            if g is None:
                continue
            ux_c = f"{g.dx_centro * 1.0e3:+.3f} mm" if g.dx_centro is not None else "s.d."
            ux_e = f"{g.dx_extremo * 1.0e3:+.3f} mm" if g.dx_extremo is not None else "s.d."
            rat = f"{g.relacion_ux:.3f}" if g.relacion_ux is not None else "s.d."
            extra = ""
            if g.v2_max is not None:
                extra = f" ; V2_max = {g.v2_max:.3e}"
            if g.v1_max is not None:
                extra += f" ; V1_max = {g.v1_max:.3e}"
            lineas.append(
                f"    {nombre}: u_x(z=0) = {ux_c} ; u_x(z=12) = {ux_e} ; "
                f"u_x(0)/u_x(12) = {rat}{extra}"
            )
    lineas.append(sep)
    return "\n".join(lineas)


# ----------------------------------------------------------------------------
# Modo --demo: generación sintética coherente con el efecto arco 3D
# ----------------------------------------------------------------------------
def _csv_corte_sintetico_3d(z: float, es_mc: bool, n_pts: int) -> str:
    """Genera un CSV multibloque realista de corte vertical en la sección z."""
    h = altura_relleno(z)
    h_corte = 2.785 if abs(z - 11.5) < 0.05 else h
    gam = gamma_suelo()
    kel = k_elastico()
    ka = ka_rankine()
    et = "mc" if es_mc else "el"
    z_tag = f"z{str(z).replace('.', '')}"

    # Factor de efecto arco 3D: alivio en el centro (z=0) y recarga relativa en flancos
    xi_z = z / L_SEMI
    f_arco = (0.86 + 0.24 * xi_z ** 1.5) if not es_mc else (0.82 + 0.28 * xi_z ** 1.5)

    ys = [h_corte * i / (n_pts - 1) for i in range(n_pts)]
    lineas = ["INTITULE,ABSC_CURV,COOR_X,COOR_Y,COOR_Z,SIXX,SIYY,SIZZ,SIXY,SIXZ"]
    vari_rows: List[Tuple[float, float, float, float]] = []
    for y in ys:
        prof = max(0.0, h - y)
        sv = -(gam * prof + Q_SUP)
        if not es_mc:
            sh = f_arco * kel * sv
        else:
            p_raw = f_arco * (ka * 1.18) * (gam * prof + Q_SUP) - 0.50 * 2.0 * COH * math.sqrt(ka)
            sh = -max(0.0, p_raw)
        sz = NU_S * (sv + sh)
        tau_xy = 0.07 * sh
        tau_xz = -0.10 * xi_z * sh
        lineas.append(
            f"trasdos_{et}_{z_tag}_sigm,{y:.6f},1.850000,{y:.6f},{z:.6f},"
            f"{sh:.6e},{sv:.6e},{sz:.6e},{tau_xy:.6e},{tau_xz:.6e}"
        )
        if es_mc:
            # Cuña plástica máxima en el centro z=0 y atenuada hacia z=11.5
            v2 = 2.6e-3 * (1.0 - 0.72 * xi_z ** 1.6) * max(0.0, 1.0 - abs(y - 0.35 * h) / (0.65 * h))
            v1 = math.sin(math.radians(PSI)) * v2
            v3 = 1.0 if v2 > 1.0e-5 else 0.0
            vari_rows.append((y, v1, v2, v3))
    if es_mc:
        lineas.append("INTITULE,ABSC_CURV,COOR_X,COOR_Y,COOR_Z,V1,V2,V3")
        for y, v1, v2, v3 in vari_rows:
            lineas.append(
                f"trasdos_mc_{z_tag}_vari,{y:.6f},1.850000,{y:.6f},{z:.6f},"
                f"{v1:.6e},{v2:.6e},{v3:.1f}"
            )
    return "\n".join(lineas) + "\n"


def _csv_global_sintetico_3d(es_mc: bool) -> str:
    """Genera resultados_muro_3d_*.csv sintético con centro/extremo y extremos."""
    lineas = ["INTITULE,NUME_ORDRE,EXTREMA,VALE"]
    if not es_mc:
        lineas.append("vmis_max,1,MAX,1.420000e+06")
        lineas.append("vmis_max,1,MIN,1.200000e+04")
        dx_c, dy_c = -1.48e-2, -3.10e-3
        dx_e, dy_e = -7.60e-3, -1.65e-3
    else:
        lineas.append("vmis_max,21,MAX,1.950000e+06")
        lineas.append("vmis_max,21,MIN,1.000000e+04")
        lineas.append("v1_max,21,MAX,4.850000e-04")
        lineas.append("v1_max,21,MIN,0.000000e+00")
        lineas.append("v2_max,21,MAX,2.790000e-03")
        lineas.append("v2_max,21,MIN,0.000000e+00")
        dx_c, dy_c = -2.18e-2, -4.40e-3
        dx_e, dy_e = -9.90e-3, -2.05e-3

    lineas.append(
        "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,INST,COOR_X,COOR_Y,COOR_Z,DX,DY,DZ"
    )
    lineas.append(
        f"coronacion_centro,N10,resu,DEPL,21,1.00000,1.2,6.0,0.0,{dx_c:.6e},{dy_c:.6e},0.0"
    )
    lineas.append(
        "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,INST,COOR_X,COOR_Y,COOR_Z,DX,DY,DZ"
    )
    lineas.append(
        f"coronacion_extremo,N20,resu,DEPL,21,1.00000,1.2,6.0,12.0,{dx_e:.6e},{dy_e:.6e},0.0"
    )
    return "\n".join(lineas) + "\n"


def autochequeo_3d(
    secciones_el: Sequence[ResultSeccion3D],
    secciones_mc: Sequence[ResultSeccion3D],
    global_el: ResultGlobal3D,
    global_mc: ResultGlobal3D,
) -> List[str]:
    """Comprueba todas las referencias 3D y consistencia del efecto arco."""
    tot = totales_franjas_2d()
    r0 = referencia_franja_2d(0.0)
    r6 = referencia_franja_2d(6.0)
    r115 = referencia_franja_2d(11.5)
    comprobaciones = [
        ("h_bar (m)", tot.h_media_m, REF_H_BAR),
        ("Ea,gran(z=0) (kN/m)", r0.ea_gran_kn_m, 151.834),
        ("E0(z=0) (kN/m)", r0.e0_kn_m, 227.751),
        ("Ea,coh(z=0) (kN/m)", r0.ea_coh_kn_m, 57.045),
        ("Ea,gran(z=6) (kN/m)", r6.ea_gran_kn_m, 115.761),
        ("E0(z=6) (kN/m)", r6.e0_kn_m, 173.641),
        ("Ea,coh(z=6) (kN/m)", r6.ea_coh_kn_m, 36.128),
        ("Ea,gran(z=11.5) (kN/m)", r115.ea_gran_kn_m, 42.676),
        ("E0(z=11.5) (kN/m)", r115.e0_kn_m, 64.013),
        ("Ea,coh(z=11.5) (kN/m)", r115.ea_coh_kn_m, 3.562),
        ("Total semimuro Ea,gran (kN)", tot.semi_ea_gran_kn, REF_SEMI_EA_GRAN),
        ("Total semimuro E0 (kN)", tot.semi_e0_kn, REF_SEMI_E0),
        ("Total semimuro Ea,coh (kN)", tot.semi_ea_coh_kn, REF_SEMI_EA_COH),
    ]
    problemas: List[str] = []
    for nombre, obt, ref in comprobaciones:
        desv = abs(obt - ref) / abs(ref)
        if desv > TOL_REL_AUTO:
            problemas.append(f"{nombre}: obtenido {obt:.4f}, referencia {ref:.4f}")
    if secciones_el[0].razon_vs_gran >= secciones_el[-1].razon_vs_gran:
        problemas.append("efecto arco elástico: se esperaba descarga relativa en z=0")
    if secciones_mc[0].razon_vs_gran >= secciones_mc[-1].razon_vs_gran:
        problemas.append("efecto arco MC: se esperaba descarga relativa en z=0")
    if global_el.relacion_ux is None or global_el.relacion_ux <= 1.2:
        problemas.append("u_x(z=0)/u_x(z=12) elástico demasiado próximo a 1")
    if global_mc.relacion_ux is None or global_mc.relacion_ux <= global_el.relacion_ux:
        problemas.append("u_x(z=0)/u_x(z=12) en MC debería amplificarse respecto al elástico")
    return problemas


def modo_demo() -> int:
    """Ejecuta una demostración completa 3D con CSV sintéticos temporales."""
    with tempfile.TemporaryDirectory(prefix="postproceso_p03_demo_") as tmp:
        d = Path(tmp)
        r_gel = d / "resultados_muro_3d_lineal.csv"
        r_gmc = d / "resultados_muro_3d_mc.csv"
        r_gel.write_text(_csv_global_sintetico_3d(False), encoding="utf-8")
        r_gmc.write_text(_csv_global_sintetico_3d(True), encoding="utf-8")

        secciones_el: List[ResultSeccion3D] = []
        secciones_mc: List[ResultSeccion3D] = []
        for z, npts in ((0.0, 31), (6.0, 26), (11.5, 16)):
            tag = str(z).replace(".", "")
            p_el = d / f"perfil_el_z{tag}.csv"
            p_mc = d / f"perfil_mc_z{tag}.csv"
            p_el.write_text(_csv_corte_sintetico_3d(z, False, npts), encoding="utf-8")
            p_mc.write_text(_csv_corte_sintetico_3d(z, True, npts), encoding="utf-8")
            secciones_el.append(analizar_seccion_3d(str(p_el)))
            secciones_mc.append(analizar_seccion_3d(str(p_mc)))

        global_el = leer_global_3d(str(r_gel))
        global_mc = leer_global_3d(str(r_gmc))

    print(
        construir_informe_3d(
            etiqueta="datos sintéticos 3D (modo demo, no numéricos)",
            secciones_el=secciones_el,
            secciones_mc=secciones_mc,
            global_el=global_el,
            global_mc=global_mc,
        )
    )
    problemas = autochequeo_3d(secciones_el, secciones_mc, global_el, global_mc)
    if problemas:
        for p in problemas:
            print(f"postproceso_p03_3d: ERROR de auto-comprobación: {p}", file=sys.stderr)
        return 1
    print(
        "  Auto-comprobación interna 3D (tolerancia relativa "
        f"{TOL_REL_AUTO:.0e}): 13/13 referencias de franjas 2D, efecto arco "
        "y relación u_x(0)/u_x(12) verificados."
    )
    return 0


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Postproceso de la Práctica 3 (muro en ménsula 3D con relleno "
            "parabólico): contraste frente a franjas 2D independientes, "
            "efecto arco 3D y relación u_x(z=0)/u_x(z=12)."
        )
    )
    parser.add_argument("--lineal", metavar="FICHERO", help="resultados_muro_3d_lineal.csv")
    parser.add_argument("--mc", metavar="FICHERO", help="resultados_muro_3d_mc.csv")
    parser.add_argument(
        "--cortes-lineal",
        nargs="+",
        metavar="FICHERO",
        help="CSV de cortes verticales elásticos (z=0, z=6, z=11.5 m)",
    )
    parser.add_argument(
        "--cortes-mc",
        nargs="+",
        metavar="FICHERO",
        help="CSV de cortes verticales Mohr-Coulomb (z=0, z=6, z=11.5 m)",
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        help="demostración completa con datos 3D sintéticos (código 0)",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _parser().parse_args(argv)
    try:
        if args.demo:
            return modo_demo()
        if not any((args.lineal, args.mc, args.cortes_lineal, args.cortes_mc)):
            print(
                "postproceso_p03_3d: no se ha indicado ninguna entrada; use "
                "--demo, --lineal, --mc, --cortes-lineal o --cortes-mc.",
                file=sys.stderr,
            )
            return 2
        g_el = leer_global_3d(args.lineal) if args.lineal else None
        g_mc = leer_global_3d(args.mc) if args.mc else None
        s_el = (
            [analizar_seccion_3d(r) for r in args.cortes_lineal]
            if args.cortes_lineal
            else None
        )
        s_mc = (
            [analizar_seccion_3d(r) for r in args.cortes_mc]
            if args.cortes_mc
            else None
        )
    except (TablaError, OSError) as exc:
        print(f"postproceso_p03_3d: ERROR: {exc}", file=sys.stderr)
        return 2
    etiquetas: List[str] = []
    for item in (args.lineal, args.mc):
        if item:
            etiquetas.append(item)
    for lista in (args.cortes_lineal, args.cortes_mc):
        if lista:
            etiquetas.extend(lista)
    print(
        construir_informe_3d(
            etiqueta=" + ".join(etiquetas),
            secciones_el=s_el,
            secciones_mc=s_mc,
            global_el=g_el,
            global_mc=g_mc,
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
