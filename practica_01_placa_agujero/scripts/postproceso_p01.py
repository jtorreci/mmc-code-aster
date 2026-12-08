#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Postproceso y verificación analítica de la Práctica 1.

Placa rectangular con agujero circular central (L = 1.0 m, H = 0.4 m,
R = 0.08 m, d/H = 0.40) en tensión plana (t = 1 m) sometida a tracción
remota q_x = sigma_0 = 120.0 MPa: contraste del resultado numérico de
Code_Aster con la solución analítica de Peterson, con el inicio de
plastificación de Von Mises y con el equilibrio integral y redistribución
de tensiones en el ligamento neto (x = L/2, y en [R, H/2]).

Fórmula de Peterson para placa de ancho finito con agujero circular:

    Ktn = 3.00 - 3.13 (d/H) + 3.66 (d/H)^2 - 1.53 (d/H)^3
    Kt  = Ktn / (1 - d/H)

Con d/H = 0.40 y sigma_0 = 120.0 MPa:
- Placa sin agujero: sigma = 120.0 MPa (48.0 % de sigma_y = 250 MPa),
  eps_xx = 571.4 ue, u_x(L) = 0.5714 mm.
- Placa con agujero (elástico lineal): Ktn = 2.23568, Kt = 3.72613,
  sigma_net = 200.00 MPa, sigma_pico,el = 447.14 MPa (1.789*sigma_y).
- Placa con agujero (elastoplástico Von Mises): carga de colapso neto
  sigma_col = sigma_y*(H - 2R)/H = 150.0 MPa (sigma_0 = 120 MPa equivale al
  80.0 % del colapso neto), inicio de plastificación en
  t_crit = 250.0 / 447.14 = 0.5591 y resultante sobre el semiligamento
  F_semi = sigma_0 * H / 2 = 24.00 MN/m.

Lectura de tablas (contrato A1):
- Tablas globales de extremos (resultados_lineal.csv / resultados_plastico.csv):
  se detectan automáticamente los formatos ancho y tidy (INTITULE/VALE) de
  IMPR_TABLE(FORMAT='TABLEAU', SEPARATEUR=','). En tablas tidy de
  OPERATION='EXTREMA' (Code_Aster 16.5 escribe cuatro filas por instante:
  MAX, MIN, MAXI_ABS y MINI_ABS), N se deriva de los NUME_ORDRE distintos
  (nunca del conteo de filas). Si la tabla trae columna INST, t se lee en
  ella; si solo trae NUME_ORDRE, t = (NUME_ORDRE - NUME_ORDRE_0)/(N - 1),
  con NUME_ORDRE_0 el primer orden (0 en las tablas reales, porque el
  estado inicial también se archiva). Si aparece dx_carga, se extrae el
  desplazamiento horizontal del borde cargado (MAX, MIN y valor medio).
- Tablas de perfil en el ligamento neto (perfil_ligamento_lineal.csv /
  perfil_ligamento_plastico.csv): se aceptan tanto la exportación multibloque
  de MACR_LIGN_COUPE + IMPR_TABLE (un bloque por campo SIGM_NOEU, EPSI_NOEU,
  SIEQ_NOEU, VARI_NOEU) como una tabla ancha única con COOR_Y, SIXX, EPXX,
  VMIS y V1.

Uso:

    python3 postproceso_p01.py --demo
    python3 postproceso_p01.py --lineal resultados_lineal.csv
    python3 postproceso_p01.py --lineal resultados_lineal.csv \
        --plastico resultados_plastico.csv \
        --perfil-lineal perfil_ligamento_lineal.csv \
        --perfil-plastico perfil_ligamento_plastico.csv

Códigos de salida: 0 en éxito; 2 en error de fichero o de columnas
(mensaje claro por stderr, nunca traceback).
"""

import argparse
import math
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# ----------------------------------------------------------------------------
# Parámetros SI de la práctica (contrato numérico verificado)
# ----------------------------------------------------------------------------
L = 1.0            # m, longitud de la placa en X
H = 0.4            # m, ancho de la placa en Y
R = 0.08           # m, radio del agujero
D = 2.0 * R        # m, diámetro del agujero (d = 0.16 m)
D_H = D / H        # relación d/H = 0.40
E = 210.0e9        # Pa, módulo de Young
NU = 0.30          # coeficiente de Poisson
SY = 250.0e6       # Pa, límite elástico
ET = 2.0e9         # Pa, pendiente tangente (D_SIGM_EPSI en ECRO_LINE)
HP = E * ET / (E - ET)  # Pa, módulo de endurecimiento plástico (2.01923 GPa)
QP = 120.0e6       # N/m, carga de tracción; en C_PLAN (t = 1 m) -> 120 MPa

UMBRAL_V1 = 1.0e-8       # umbral de detección del inicio de plastificación
UMBRAL_V1_PLAST = 1.0e-6  # umbral de zona plastificada en el ligamento neto

# Valores de referencia teóricos para la auto-comprobación del modo --demo
# (tolerancia relativa 1e-3).
REF_KTN = 2.23568
REF_KT = 3.72613
REF_SIGMA_MAX = 4.47136e8   # Pa (447.14 MPa = 1.789*sigma_y)
REF_T_CRIT_TEO = 0.55911    # 250.0 / 447.136
REF_SIGMA_NET = 2.00000e8   # Pa (200.00 MPa)
REF_SIGMA_COL = 1.50000e8   # Pa (150.00 MPa = sigma_y*(H - 2R)/H)
REF_F_SEMI = 24.0e6         # N/m (24.00 MN/m = sigma_0*H/2)
TOL_REL_AUTO = 1.0e-3

# Subcadenas reconocibles en la cabecera de una tabla ancha de IMPR_TABLE (A1)
_PALABRAS_CABECERA = ("SIXX", "VMIS", "V1", "DX", "NUME_ORDRE", "REPS", "INST")

# Subcadenas reconocibles en tablas de perfil de MACR_LIGN_COUPE
_PALABRAS_PERFIL = ("COOR_Y", "ABSC_CURV", "SIXX", "EPXX", "VMIS", "V1")


class TablaError(Exception):
    """Error de lectura o de columnas en una tabla exportada por IMPR_TABLE."""


# ----------------------------------------------------------------------------
# Magnitudes teóricas
# ----------------------------------------------------------------------------
def peterson(d_h: float) -> Tuple[float, float]:
    """Coeficientes de Peterson (Ktn neto, Kt bruto) para d/H dado."""
    ktn = 3.00 - 3.13 * d_h + 3.66 * d_h ** 2 - 1.53 * d_h ** 3
    kt = ktn / (1.0 - d_h)
    return ktn, kt


def sigma_neta() -> float:
    """Tensión media en la sección neta: sigma_net = q_x * H / (H - d)."""
    return QP * H / (H - D)


def sigma_colapso_neto() -> float:
    """Carga remota de colapso plástico del ligamento neto: sigma_y*(H-2R)/H."""
    return SY * (H - D) / H


def fuerza_semiligamento() -> float:
    """Resultante teórica de tracción en el semiligamento: sigma_0 * H / 2."""
    return QP * H / 2.0


def deformacion_sin_agujero() -> float:
    """Deformación longitudinal elástica sin agujero: eps_xx = sigma_0 / E."""
    return QP / E


def desplazamiento_sin_agujero() -> float:
    """Alargamiento longitudinal elástico sin agujero: u_x = sigma_0 * L / E."""
    return QP * L / E


def t_crit_teorico(sigma_max: float) -> float:
    """Instante teórico de plastificación en la rampa: t = sigma_y / sigma_max."""
    return SY / sigma_max


def integrar_trapecios(xs: Sequence[float], ys: Sequence[float]) -> float:
    """Integral numérica por regla compuesta del trapecio sobre pares (x, y)."""
    if len(xs) != len(ys) or len(xs) < 2:
        raise TablaError("se necesitan al menos dos puntos para integrar el perfil")
    pares = sorted(zip(xs, ys), key=lambda p: p[0])
    total = 0.0
    for (x0, y0), (x1, y1) in zip(pares[:-1], pares[1:]):
        total += 0.5 * (y0 + y1) * (x1 - x0)
    return total


# ----------------------------------------------------------------------------
# Lectura tolerante de tablas (contrato A1)
# ----------------------------------------------------------------------------
@dataclass
class Tabla:
    cabecera: List[str]
    filas: List[List[float]]
    origen: str


def _es_numero(texto: str) -> bool:
    try:
        float(texto)
        return True
    except ValueError:
        return False


def _es_candidata_cabecera(campos: List[str]) -> bool:
    """Reconoce una fila de cabecera de IMPR_TABLE (contrato A1)."""
    no_vacios = [c for c in campos if c]
    if len(no_vacios) < 2:
        return False
    if any(" " in c for c in no_vacios):
        return False
    if any(_es_numero(c) for c in no_vacios):
        return False
    return any(
        clave in campo.upper() for campo in no_vacios for clave in _PALABRAS_CABECERA
    )


def leer_tabla(ruta: str) -> Tabla:
    """Lee un fichero CSV ancho de IMPR_TABLE y devuelve cabecera y filas."""
    path = Path(ruta)
    if not path.is_file():
        raise TablaError(f"no existe el fichero de tabla: {path}")
    cabecera: Optional[List[str]] = None
    filas: List[List[float]] = []
    descartadas = 0
    with path.open("r", encoding="utf-8", errors="replace") as fichero:
        for linea in fichero:
            campos = [c.strip() for c in linea.rstrip("\r\n").split(",")]
            if not any(campos) or campos[0].startswith("#"):
                continue
            if cabecera is None:
                if _es_candidata_cabecera(campos):
                    cabecera = campos
                continue
            while campos and campos[-1] == "":
                campos.pop()
            try:
                valores = [float(c) for c in campos]
            except ValueError:
                descartadas += 1
                continue
            if len(valores) != len(cabecera):
                descartadas += 1
                continue
            filas.append(valores)
    if cabecera is None:
        raise TablaError(
            f"no se ha encontrado una fila de cabecera reconocible en {path}; "
            "se buscan columnas cuyo nombre contenga: "
            + ", ".join(_PALABRAS_CABECERA)
        )
    if not filas:
        raise TablaError(
            f"la cabecera de {path} no va acompañada de ninguna fila de datos "
            f"legible (filas descartadas: {descartadas})"
        )
    return Tabla(cabecera=cabecera, filas=filas, origen=str(path))


def indice_columna(
    tabla: Tabla,
    claves: Sequence[str],
    descripcion: str,
    obligatoria: bool = True,
) -> Optional[int]:
    """Índice de la primera columna cuyo nombre contiene alguna clave (A1)."""
    for idx, nombre in enumerate(tabla.cabecera):
        nombre_up = nombre.upper()
        for clave in claves:
            if clave in nombre_up:
                return idx
    if obligatoria:
        raise TablaError(
            f"en {tabla.origen} no se ha encontrado ninguna columna de "
            f"{descripcion}; se buscan nombres que contengan: "
            + ", ".join(claves)
            + f". Cabecera leída: {', '.join(tabla.cabecera)}"
        )
    return None


# ----------------------------------------------------------------------------
# Formato tidy de POST_RELEVE_T + IMPR_TABLE (contrato A1, hoja HS2)
# ----------------------------------------------------------------------------
# Las claves son mutuamente no contenidas: V1 no aparece en VMIS_MAX/SIXX_MAX/
# DX_CARGA y DX no aparece en SIXX_MAX/VMIS_MAX/V1_MAX.
_CLAVES_TIDY = ("SIXX", "VMIS", "V1", "DX")
_PALABRAS_CABECERA_TIDY = ("INTITULE", "VALE")


@dataclass
class RegistroTidy:
    """Una fila de tabla tidy: INTITULE, instante, VALE y EXTREMA opcional."""

    intitule: str
    instante: Optional[float]
    vale: float
    extrema: Optional[str] = None
    orden: Optional[float] = None


@dataclass
class TablaTidy:
    """Contenido de un fichero tidy: filas y nombre de la columna de instante."""

    registros: List[RegistroTidy]
    columna_instante: Optional[str]


def _es_candidata_cabecera_tidy(campos: List[str]) -> bool:
    """Reconoce una cabecera tidy: contiene INTITULE y VALE (contrato A1)."""
    no_vacios = [c for c in campos if c]
    if len(no_vacios) < 2:
        return False
    if any(" " in c for c in no_vacios):
        return False
    if any(_es_numero(c) for c in no_vacios):
        return False
    mayusculas = [c.upper() for c in no_vacios]
    return all(
        any(clave in campo for campo in mayusculas)
        for clave in _PALABRAS_CABECERA_TIDY
    )


def detectar_formato(ruta: str) -> str:
    """Decide si el fichero es 'tidy' (INTITULE/VALE) o 'ancho'."""
    path = Path(ruta)
    if not path.is_file():
        raise TablaError(f"no existe el fichero de tabla: {path}")
    with path.open("r", encoding="utf-8", errors="replace") as fichero:
        for linea in fichero:
            campos = [c.strip() for c in linea.rstrip("\r\n").split(",")]
            if not any(campos) or campos[0].startswith("#"):
                continue
            if _es_candidata_cabecera_tidy(campos):
                return "tidy"
            if _es_candidata_cabecera(campos):
                return "ancho"
    raise TablaError(
        f"no se ha reconocido el formato de {path}; se espera una cabecera "
        "tidy (columnas INTITULE y VALE) o ancha, con columnas cuyo nombre "
        "contenga: " + ", ".join(_PALABRAS_CABECERA)
    )


def leer_tabla_tidy(ruta: str) -> TablaTidy:
    """Lee un CSV tidy de IMPR_TABLE sobre POST_RELEVE_T (contrato A1)."""
    path = Path(ruta)
    if not path.is_file():
        raise TablaError(f"no existe el fichero de tabla: {path}")
    indices: Optional[Tuple[int, int, Optional[int], Optional[int]]] = None
    registros: List[RegistroTidy] = []
    columna_instante: Optional[str] = None
    descartadas = 0
    with path.open("r", encoding="utf-8", errors="replace") as fichero:
        for linea in fichero:
            campos = [c.strip() for c in linea.rstrip("\r\n").split(",")]
            if not any(campos) or campos[0].startswith("#"):
                continue
            if _es_candidata_cabecera_tidy(campos):
                mayusculas = [c.upper() for c in campos]
                i_intitule = next(
                    i for i, c in enumerate(mayusculas) if "INTITULE" in c
                )
                i_vale = next(i for i, c in enumerate(mayusculas) if "VALE" in c)
                # Code_Aster 16.5 escribe NUME_ORDRE (desde 0) e INST; si hay
                # INST se toma como instante de la rampa y NUME_ORDRE se guarda
                # aparte para el informe.
                i_orden = next(
                    (i for i, c in enumerate(mayusculas) if "NUME_ORDRE" in c),
                    None,
                )
                i_inst = next(
                    (
                        i
                        for i, c in enumerate(mayusculas)
                        if "INST" in c and "NUME_ORDRE" not in c
                    ),
                    None,
                )
                i_instante = i_inst if i_inst is not None else i_orden
                col_inst = (
                    mayusculas[i_instante] if i_instante is not None else None
                )
                if columna_instante is None:
                    columna_instante = col_inst
                i_extrema = next(
                    (i for i, c in enumerate(mayusculas) if "EXTREMA" in c),
                    None,
                )
                indices = (i_intitule, i_vale, i_instante, i_extrema, i_orden)
                continue
            if indices is None:
                continue
            i_intitule, i_vale, i_instante, i_extrema, i_orden = indices
            if len(campos) <= max(i_intitule, i_vale):
                descartadas += 1
                continue
            intitule = campos[i_intitule]
            if not intitule:
                descartadas += 1
                continue
            try:
                vale = float(campos[i_vale])
            except ValueError:
                descartadas += 1
                continue
            instante: Optional[float] = None
            if i_instante is not None:
                if len(campos) <= i_instante:
                    descartadas += 1
                    continue
                try:
                    instante = float(campos[i_instante])
                except ValueError:
                    descartadas += 1
                    continue
            extrema: Optional[str] = None
            if i_extrema is not None and len(campos) > i_extrema:
                extrema = campos[i_extrema].strip().upper() or None
            orden: Optional[float] = None
            if i_orden is not None and len(campos) > i_orden:
                try:
                    orden = float(campos[i_orden])
                except ValueError:
                    orden = None
            registros.append(
                RegistroTidy(
                    intitule=intitule,
                    instante=instante,
                    vale=vale,
                    extrema=extrema,
                    orden=orden,
                )
            )
    if indices is None:
        raise TablaError(
            f"no se ha encontrado una cabecera tidy en {path}; se buscan "
            "columnas INTITULE y VALE"
        )
    if not registros:
        raise TablaError(
            f"la cabecera tidy de {path} no va acompañada de ninguna fila de "
            f"datos legible (filas descartadas: {descartadas})"
        )
    return TablaTidy(registros=registros, columna_instante=columna_instante)


def _magnitud_tidy(intitule: str) -> Optional[str]:
    """Clave de magnitud (SIXX/VMIS/V1/DX) contenida en un INTITULE, o None."""
    nombre = intitule.strip().upper()
    for clave in _CLAVES_TIDY:
        if clave in nombre:
            return clave
    return None


def _serie_pide_minimo(intitule: str) -> bool:
    """True si el INTITULE nombra un mínimo (sufijo «_min», p. ej. v1_min)."""
    return intitule.strip().upper().endswith("_MIN")


def _serie_extrema(
    filas: List[RegistroTidy], pedir_minimo: bool
) -> List[RegistroTidy]:
    """Selecciona las filas del extremo pedido en la columna EXTREMA (D2)."""
    con_extrema = [r for r in filas if r.extrema is not None]
    if not con_extrema:
        return filas
    buscado = "MIN" if pedir_minimo else "MAX"
    seleccion = [r for r in con_extrema if r.extrema.startswith(buscado)]
    if not seleccion:
        vistas = sorted({r.extrema for r in con_extrema})
        raise TablaError(
            f"la serie «{filas[0].intitule}» pide extremos {buscado}, pero la "
            f"tabla solo trae EXTREMA = {', '.join(vistas)}"
        )
    return seleccion


# ----------------------------------------------------------------------------
# Lectura y análisis del perfil del ligamento neto (MACR_LIGN_COUPE)
# ----------------------------------------------------------------------------
@dataclass
class PuntoLigamento:
    """Un punto sobre el corte vertical x = L/2 del ligamento neto."""

    y: float
    sixx: float
    epxx: Optional[float] = None
    vmis: Optional[float] = None
    v1: Optional[float] = None


@dataclass
class PerfilLigamento:
    """Serie de puntos ordenada por y sobre el semiligamento [R, H/2]."""

    origen: str
    puntos: List[PuntoLigamento]


@dataclass
class ResultPerfilLigamento:
    """Resumen cuantitativo de un perfil de tensiones/deformaciones en x = L/2."""

    origen: str
    n_puntos: int
    y_min: float
    y_max: float
    fuerza_integral: float           # N/m, int_R^(H/2) sigma_xx dy
    error_equilibrio_pct: float      # %, desvío frente a F_semi = 24.00 MN/m
    sixx_borde: float                # Pa, sigma_xx en y = R
    sixx_exterior: float             # Pa, sigma_xx en y = H/2
    sixx_max: float                  # Pa, máximo de sigma_xx en el perfil
    epxx_borde: Optional[float]      # -, eps_xx en y = R
    epxx_exterior: Optional[float]   # -, eps_xx en y = H/2
    vmis_max: Optional[float]        # Pa
    v1_max: Optional[float]          # -
    fraccion_plastificada: Optional[float]  # fracción de longitud con V1 > 1e-6
    n_puntos_plastificados: Optional[int]


@dataclass
class ComparacionLigamento:
    """Contraste elástico frente a elastoplástico sobre el ligamento neto."""

    recorte_pico_pa: float           # sixx_el(R) - sixx_pl(R)
    recorte_pico_pct: float          # (sixx_el(R) - sixx_pl(R))/sixx_el(R)*100
    elevacion_ext_pa: float          # sixx_pl(H/2) - sixx_el(H/2)
    elevacion_ext_pct: float         # (sixx_pl(H/2) - sixx_el(H/2))/sixx_el(H/2)*100
    factor_epxx_borde: Optional[float]      # epxx_pl(R) / epxx_el(R)
    factor_dx_carga: Optional[float]        # dx_pl / dx_el
    fraccion_plastificada: Optional[float]  # fracción de ligamento con V1 > 1e-6


def _es_cabecera_perfil(campos: List[str]) -> bool:
    no_vacios = [c for c in campos if c]
    if len(no_vacios) < 2:
        return False
    if any(" " in c for c in no_vacios):
        return False
    if any(_es_numero(c) for c in no_vacios):
        return False
    mayusculas = [c.upper() for c in no_vacios]
    tiene_coord = any("COOR_Y" in c or "ABSC_CURV" in c for c in mayusculas)
    tiene_campo = any(
        clave in c for c in mayusculas for clave in ("SIXX", "EPXX", "VMIS", "V1")
    )
    return tiene_coord and tiene_campo


def leer_perfil_ligamento(ruta: str) -> PerfilLigamento:
    """Lee un CSV de perfil de ligamento neto (multibloque o tabla única).

    En Code_Aster, ``MACR_LIGN_COUPE`` + ``IMPR_TABLE`` escribe un bloque por
    campo (SIGM_NOEU, EPSI_NOEU, SIEQ_NOEU, VARI_NOEU) con su propia cabecera
    ``INTITULE,ABSC_CURV,COOR_X,COOR_Y,<CMP>``. El lector fusiona los bloques
    emparejando los puntos por ``COOR_Y`` (o ``R + ABSC_CURV`` si falta
    ``COOR_Y``) con tolerancia de redondeo 1e-6 m. También admite un CSV ancho
    único con todas las columnas juntas.
    """
    path = Path(ruta)
    if not path.is_file():
        raise TablaError(f"no existe el fichero de perfil de ligamento: {path}")

    acumulado: Dict[int, Dict[str, float]] = {}
    cab_actual: Optional[List[str]] = None
    col_map: Dict[str, int] = {}
    hay_cabecera = False

    with path.open("r", encoding="utf-8", errors="replace") as fichero:
        for linea in fichero:
            campos = [c.strip() for c in linea.rstrip("\r\n").split(",")]
            if not any(campos) or campos[0].startswith("#"):
                continue
            if _es_cabecera_perfil(campos):
                cab_actual = [c.upper() for c in campos]
                col_map = {}
                for idx, nombre in enumerate(cab_actual):
                    if "COOR_Y" in nombre and "COOR_Y" not in col_map:
                        col_map["COOR_Y"] = idx
                    elif "ABSC_CURV" in nombre and "ABSC_CURV" not in col_map:
                        col_map["ABSC_CURV"] = idx
                    elif "SIXX" in nombre and "SIXX" not in col_map:
                        col_map["SIXX"] = idx
                    elif "EPXX" in nombre and "EPXX" not in col_map:
                        col_map["EPXX"] = idx
                    elif "VMIS" in nombre and "VMIS" not in col_map:
                        col_map["VMIS"] = idx
                    elif "V1" in nombre and "VMIS" not in nombre and "V1" not in col_map:
                        col_map["V1"] = idx
                hay_cabecera = True
                continue
            if cab_actual is None:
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
                y_val = R + float(campos[col_map["ABSC_CURV"]])
            else:
                continue
            clave_y = round(y_val * 1.0e6)
            entrada = acumulado.setdefault(clave_y, {"y": y_val})
            for campo_nom in ("SIXX", "EPXX", "VMIS", "V1"):
                idx_c = col_map.get(campo_nom)
                if idx_c is not None and idx_c < len(campos) and _es_numero(campos[idx_c]):
                    entrada[campo_nom] = float(campos[idx_c])

    if not hay_cabecera:
        raise TablaError(
            f"no se ha encontrado una cabecera de perfil (COOR_Y/ABSC_CURV + "
            f"SIXX/EPXX/VMIS/V1) en {path}"
        )
    puntos: List[PuntoLigamento] = []
    for clave in sorted(acumulado):
        d = acumulado[clave]
        if "SIXX" not in d:
            continue
        puntos.append(
            PuntoLigamento(
                y=d["y"],
                sixx=d["SIXX"],
                epxx=d.get("EPXX"),
                vmis=d.get("VMIS"),
                v1=d.get("V1"),
            )
        )
    if len(puntos) < 2:
        raise TablaError(
            f"el perfil de ligamento en {path} contiene menos de dos puntos "
            "válidos con columna SIXX"
        )
    return PerfilLigamento(origen=str(path), puntos=puntos)


def _fraccion_longitud_plastificada(puntos: Sequence[PuntoLigamento]) -> Tuple[float, int]:
    """Fracción de la longitud del ligamento neto con V1 > UMBRAL_V1_PLAST.

    Interpola linealmente el cruce del umbral dentro del intervalo de
    transición para obtener una fracción de longitud continua y robusta frente
    a la discretización de puntos del corte.
    """
    ys = [p.y for p in puntos]
    v1s = [p.v1 if p.v1 is not None else 0.0 for p in puntos]
    longitud_total = ys[-1] - ys[0]
    n_plast = sum(1 for v in v1s if v > UMBRAL_V1_PLAST)
    if longitud_total <= 0.0:
        return 0.0, n_plast
    long_plast = 0.0
    for (y0, v0), (y1, v1) in zip(zip(ys[:-1], v1s[:-1]), zip(ys[1:], v1s[1:])):
        dy = y1 - y0
        p0 = v0 > UMBRAL_V1_PLAST
        p1 = v1 > UMBRAL_V1_PLAST
        if p0 and p1:
            long_plast += dy
        elif p0 != p1:
            # Interpolación lineal del punto de cruce V1 = UMBRAL_V1_PLAST
            frac = abs(UMBRAL_V1_PLAST - v0) / abs(v1 - v0)
            long_plast += dy * (frac if p0 else (1.0 - frac))
    return long_plast / longitud_total, n_plast


def analizar_perfil_ligamento(perfil: PerfilLigamento) -> ResultPerfilLigamento:
    """Calcula equilibrio integral, tensiones en extremos y fracción plástica."""
    pts = sorted(perfil.puntos, key=lambda p: p.y)
    ys = [p.y for p in pts]
    sixx = [p.sixx for p in pts]
    f_int = integrar_trapecios(ys, sixx)
    f_ref = fuerza_semiligamento()
    err_eq = abs(f_int - f_ref) / f_ref * 100.0

    vmis_vals = [p.vmis for p in pts if p.vmis is not None]
    v1_vals = [p.v1 for p in pts if p.v1 is not None]
    frac_plast: Optional[float] = None
    n_plast: Optional[int] = None
    if v1_vals:
        frac_plast, n_plast = _fraccion_longitud_plastificada(pts)

    return ResultPerfilLigamento(
        origen=perfil.origen,
        n_puntos=len(pts),
        y_min=ys[0],
        y_max=ys[-1],
        fuerza_integral=f_int,
        error_equilibrio_pct=err_eq,
        sixx_borde=pts[0].sixx,
        sixx_exterior=pts[-1].sixx,
        sixx_max=max(sixx),
        epxx_borde=pts[0].epxx,
        epxx_exterior=pts[-1].epxx,
        vmis_max=max(vmis_vals) if vmis_vals else None,
        v1_max=max(v1_vals) if v1_vals else None,
        fraccion_plastificada=frac_plast,
        n_puntos_plastificados=n_plast,
    )


# ----------------------------------------------------------------------------
# Análisis de cada tabla global
# ----------------------------------------------------------------------------
@dataclass
class ResultLineal:
    origen: str
    sigma_max: float
    sigma_min: float
    vmis_max: Optional[float]
    filas: int
    dx_carga_max: Optional[float] = None
    dx_carga_min: Optional[float] = None
    dx_carga_medio: Optional[float] = None


@dataclass
class ResultPlastico:
    origen: str
    instante_critico: Optional[float]
    v1_max: float
    vmis_max: Optional[float]
    n_instantes: int
    numero_orden_critico: Optional[float] = None
    n_orden_instantes: Optional[int] = None
    filas_serie: Optional[int] = None
    serie_extrema: bool = False
    orden_inicial: Optional[float] = None
    t_desde_inst: bool = False
    extremas: Tuple[str, ...] = ()
    dx_carga_max: Optional[float] = None
    dx_carga_min: Optional[float] = None
    dx_carga_medio: Optional[float] = None


def _orden_a_t(
    orden: float, n_instantes: int, orden_inicial: float = 1.0
) -> Optional[float]:
    """Convierte un NUME_ORDRE en instante adimensional de la rampa (A2).

    t = (NUME_ORDRE - NUME_ORDRE_0)/(N - 1), con NUME_ORDRE_0 el primer orden
    de la tabla (0 en Code_Aster 16.5, que archiva el estado inicial).
    """
    if n_instantes < 2:
        return None
    return (orden - orden_inicial) / (n_instantes - 1.0)


def _resumen_dx_tidy(
    filas_dx: List[RegistroTidy], solo_ultimo_instante: bool = False
) -> Tuple[Optional[float], Optional[float], Optional[float]]:
    """Devuelve (dx_max, dx_min, dx_medio) a partir de filas tidy de dx_carga."""
    if not filas_dx:
        return None, None, None
    seleccion = filas_dx
    if solo_ultimo_instante and all(r.instante is not None for r in filas_dx):
        t_final = max(r.instante for r in filas_dx if r.instante is not None)
        seleccion = [r for r in filas_dx if r.instante == t_final]
    vals = [r.vale for r in seleccion]
    dx_max = max(vals)
    dx_min = min(vals)
    return dx_max, dx_min, 0.5 * (dx_max + dx_min)


def analizar_lineal(tabla: Tabla) -> ResultLineal:
    """Extremos de sigma_xx, Von Mises y DX en borde carga (tabla ancha)."""
    i_sixx = indice_columna(tabla, ("SIXX",), "sigma_xx (SIXX)")
    i_vmis = indice_columna(tabla, ("VMIS",), "Von Mises (VMIS)", obligatoria=False)
    i_dx = indice_columna(tabla, ("DX",), "desplazamiento DX", obligatoria=False)
    sixx = [fila[i_sixx] for fila in tabla.filas]
    vmis = max(fila[i_vmis] for fila in tabla.filas) if i_vmis is not None else None
    dx_max = dx_min = dx_med = None
    if i_dx is not None:
        dxs = [fila[i_dx] for fila in tabla.filas]
        dx_max, dx_min = max(dxs), min(dxs)
        dx_med = sum(dxs) / len(dxs)
    return ResultLineal(
        origen=tabla.origen,
        sigma_max=max(sixx),
        sigma_min=min(sixx),
        vmis_max=vmis,
        filas=len(tabla.filas),
        dx_carga_max=dx_max,
        dx_carga_min=dx_min,
        dx_carga_medio=dx_med,
    )


def analizar_plastico(tabla: Tabla) -> ResultPlastico:
    """Primer instante con V1 por encima del umbral y extremos (tabla ancha)."""
    i_t = indice_columna(
        tabla, ("NUME_ORDRE", "REPS", "INST"), "instante (NUME_ORDRE/REPS/INST)"
    )
    i_v1 = indice_columna(tabla, ("V1",), "variable interna V1")
    i_vmis = indice_columna(tabla, ("VMIS",), "Von Mises (VMIS)", obligatoria=False)
    i_dx = indice_columna(tabla, ("DX",), "desplazamiento DX", obligatoria=False)
    es_orden = "NUME_ORDRE" in tabla.cabecera[i_t].upper()
    n_ordenes_distintos = len({fila[i_t] for fila in tabla.filas})
    fila_critica: Optional[List[float]] = None
    v1_max = -math.inf
    filas_ord = sorted(tabla.filas, key=lambda fila: fila[i_t])
    for fila in filas_ord:
        v1 = fila[i_v1]
        if v1 > v1_max:
            v1_max = v1
        if fila_critica is None and v1 > UMBRAL_V1:
            fila_critica = fila
    instante_critico: Optional[float] = None
    numero_orden_critico: Optional[float] = None
    n_orden_instantes: Optional[int] = None
    orden_inicial: Optional[float] = None
    if fila_critica is not None:
        valor = fila_critica[i_t]
        if es_orden:
            numero_orden_critico = valor
            n_orden_instantes = n_ordenes_distintos
            orden_inicial = filas_ord[0][i_t]
            instante_critico = _orden_a_t(valor, n_orden_instantes, orden_inicial)
        else:
            instante_critico = valor
    vmis = max(fila[i_vmis] for fila in tabla.filas) if i_vmis is not None else None
    dx_max = dx_min = dx_med = None
    if i_dx is not None:
        t_final = filas_ord[-1][i_t]
        dxs_fin = [fila[i_dx] for fila in filas_ord if fila[i_t] == t_final]
        dx_max, dx_min = max(dxs_fin), min(dxs_fin)
        dx_med = sum(dxs_fin) / len(dxs_fin)
    return ResultPlastico(
        origen=tabla.origen,
        instante_critico=instante_critico,
        v1_max=v1_max,
        vmis_max=vmis,
        n_instantes=n_ordenes_distintos,
        numero_orden_critico=numero_orden_critico,
        n_orden_instantes=n_orden_instantes,
        orden_inicial=orden_inicial,
        dx_carga_max=dx_max,
        dx_carga_min=dx_min,
        dx_carga_medio=dx_med,
    )


# ----------------------------------------------------------------------------
# Análisis del formato tidy (contrato A1)
# ----------------------------------------------------------------------------
def analizar_lineal_tidy(registros: List[RegistroTidy], origen: str) -> ResultLineal:
    """Extremos de sigma_xx, Von Mises y DX en borde carga (tabla tidy)."""
    sixx = [r.vale for r in registros if _magnitud_tidy(r.intitule) == "SIXX"]
    if not sixx:
        raise TablaError(
            f"en {origen} no hay ninguna entrada con INTITULE que contenga "
            "«sixx»; se esperaban sixx_max y sixx_min. Entradas leídas: "
            + ", ".join(sorted({r.intitule for r in registros}))
        )
    vmis = [r.vale for r in registros if _magnitud_tidy(r.intitule) == "VMIS"]
    filas_dx = [r for r in registros if _magnitud_tidy(r.intitule) == "DX"]
    dx_max, dx_min, dx_med = _resumen_dx_tidy(filas_dx, solo_ultimo_instante=False)
    return ResultLineal(
        origen=origen,
        sigma_max=max(sixx),
        sigma_min=min(sixx),
        vmis_max=max(vmis) if vmis else None,
        filas=len(registros),
        dx_carga_max=dx_max,
        dx_carga_min=dx_min,
        dx_carga_medio=dx_med,
    )


def analizar_plastico_tidy(tabla: TablaTidy, origen: str) -> ResultPlastico:
    """Inicio de plastificación, extremos y DX final (tabla tidy)."""
    registros = tabla.registros
    if registros[0].instante is None:
        raise TablaError(
            f"en {origen} la tabla tidy no tiene columna NUME_ORDRE o INST; "
            "sin instante no se puede determinar t_crit_num"
        )
    filas_v1 = [r for r in registros if _magnitud_tidy(r.intitule) == "V1"]
    if not filas_v1:
        raise TablaError(
            f"en {origen} no hay ninguna entrada con INTITULE que contenga "
            "«v1»; se esperaba v1_max. Entradas leídas: "
            + ", ".join(sorted({r.intitule for r in registros}))
        )
    filas_serie = len(filas_v1)
    extremas = tuple(sorted({r.extrema for r in filas_v1 if r.extrema is not None}))
    pedir_minimo = any(_serie_pide_minimo(r.intitule) for r in filas_v1)
    filas_v1 = _serie_extrema(filas_v1, pedir_minimo)
    serie_extrema = any(r.extrema is not None for r in filas_v1)
    es_orden = (
        tabla.columna_instante is not None
        and "NUME_ORDRE" in tabla.columna_instante
    )
    fila_critica = next(
        (r for r in sorted(filas_v1, key=lambda r: r.instante) if r.vale > UMBRAL_V1),
        None,
    )
    instante_critico: Optional[float] = None
    numero_orden_critico: Optional[float] = None
    n_orden_instantes: Optional[int] = None
    orden_inicial: Optional[float] = None
    if fila_critica is not None:
        if es_orden:
            numero_orden_critico = fila_critica.instante
            n_orden_instantes = len({r.instante for r in filas_v1})
            orden_inicial = min(r.instante for r in filas_v1)
            instante_critico = _orden_a_t(
                numero_orden_critico, n_orden_instantes, orden_inicial
            )
        else:
            instante_critico = fila_critica.instante
            if fila_critica.orden is not None:
                ordenes = [r.orden for r in filas_v1 if r.orden is not None]
                numero_orden_critico = fila_critica.orden
                n_orden_instantes = len(set(ordenes))
                orden_inicial = min(ordenes)
    vmis = [r.vale for r in registros if _magnitud_tidy(r.intitule) == "VMIS"]
    filas_dx = [r for r in registros if _magnitud_tidy(r.intitule) == "DX"]
    dx_max, dx_min, dx_med = _resumen_dx_tidy(filas_dx, solo_ultimo_instante=True)
    return ResultPlastico(
        origen=origen,
        instante_critico=instante_critico,
        v1_max=max(r.vale for r in filas_v1),
        vmis_max=max(vmis) if vmis else None,
        n_instantes=len({r.instante for r in registros}),
        numero_orden_critico=numero_orden_critico,
        n_orden_instantes=n_orden_instantes,
        filas_serie=filas_serie,
        serie_extrema=serie_extrema,
        orden_inicial=orden_inicial,
        t_desde_inst=not es_orden,
        extremas=extremas,
        dx_carga_max=dx_max,
        dx_carga_min=dx_min,
        dx_carga_medio=dx_med,
    )


def analizar_fichero_lineal(ruta: str) -> ResultLineal:
    """Lee y analiza la tabla lineal en formato ancho o tidy (contrato A1)."""
    if detectar_formato(ruta) == "tidy":
        return analizar_lineal_tidy(leer_tabla_tidy(ruta).registros, ruta)
    return analizar_lineal(leer_tabla(ruta))


def analizar_fichero_plastico(ruta: str) -> ResultPlastico:
    """Lee y analiza la tabla plástica en formato ancho o tidy (contrato A1)."""
    if detectar_formato(ruta) == "tidy":
        return analizar_plastico_tidy(leer_tabla_tidy(ruta), ruta)
    return analizar_plastico(leer_tabla(ruta))


def comparar_perfiles_ligamento(
    perfil_el: ResultPerfilLigamento,
    perfil_pl: ResultPerfilLigamento,
    lineal: Optional[ResultLineal] = None,
    plastico: Optional[ResultPlastico] = None,
) -> ComparacionLigamento:
    """Cuantifica redistribución de tensiones y amplificación de deformaciones."""
    recorte_pa = perfil_el.sixx_borde - perfil_pl.sixx_borde
    recorte_pct = recorte_pa / perfil_el.sixx_borde * 100.0
    elev_pa = perfil_pl.sixx_exterior - perfil_el.sixx_exterior
    elev_pct = elev_pa / perfil_el.sixx_exterior * 100.0

    factor_epxx: Optional[float] = None
    if (
        perfil_el.epxx_borde is not None
        and perfil_pl.epxx_borde is not None
        and abs(perfil_el.epxx_borde) > 0.0
    ):
        factor_epxx = perfil_pl.epxx_borde / perfil_el.epxx_borde

    factor_dx: Optional[float] = None
    if (
        lineal is not None
        and plastico is not None
        and lineal.dx_carga_medio is not None
        and plastico.dx_carga_medio is not None
        and abs(lineal.dx_carga_medio) > 0.0
    ):
        factor_dx = plastico.dx_carga_medio / lineal.dx_carga_medio

    return ComparacionLigamento(
        recorte_pico_pa=recorte_pa,
        recorte_pico_pct=recorte_pct,
        elevacion_ext_pa=elev_pa,
        elevacion_ext_pct=elev_pct,
        factor_epxx_borde=factor_epxx,
        factor_dx_carga=factor_dx,
        fraccion_plastificada=perfil_pl.fraccion_plastificada,
    )


# ----------------------------------------------------------------------------
# Informe
# ----------------------------------------------------------------------------
def _fmt_pa(valor: float) -> str:
    return f"{valor:.4e} Pa ({valor / 1.0e6:.2f} MPa)"


def _fmt_err(num: float, teo: float) -> str:
    return f"{abs(num - teo) / abs(teo) * 100.0:.2f} %"


def _celda(valor: Optional[float], formato: str = "{:.5f}") -> str:
    return "s.d." if valor is None else formato.format(valor)


def construir_informe(
    lineal: Optional[ResultLineal],
    plastico: Optional[ResultPlastico],
    etiqueta: str,
    perfil_el: Optional[ResultPerfilLigamento] = None,
    perfil_pl: Optional[ResultPerfilLigamento] = None,
) -> str:
    """Informe legible con contraste analítico, plasticidad y ligamento neto."""
    ktn_teo, kt_teo = peterson(D_H)
    s_net = sigma_neta()
    s_col = sigma_colapso_neto()
    f_semi = fuerza_semiligamento()
    sigma_max_teo = kt_teo * QP

    if lineal is not None:
        sigma_max_num = lineal.sigma_max
        kt_num = sigma_max_num / QP
        ktn_num = sigma_max_num / s_net
        t_teo = t_crit_teorico(sigma_max_num)
    else:
        sigma_max_num = None
        ktn_num = None
        kt_num = None
        t_teo = t_crit_teorico(sigma_max_teo)

    sep = "-" * 78
    lineas: List[str] = []
    lineas.append(sep)
    lineas.append("  Práctica 1: placa con agujero circular — contraste analítico")
    lineas.append(f"  Origen de los datos: {etiqueta}")
    lineas.append(sep)
    lineas.append(
        "  Parámetros SI: L = {:.3f} m ; H = {:.3f} m ; R = {:.3f} m ; "
        "d = {:.3f} m ; d/H = {:.3f}".format(L, H, R, D, D_H)
    )
    lineas.append(
        "                 E = {:.6e} Pa ; nu = {:.2f} ; sigma_y = {:.6e} Pa ; "
        "E_T = {:.2e} Pa (H_p = {:.5f} GPa)".format(E, NU, SY, ET, HP / 1.0e9)
    )
    lineas.append(
        "                 q_x = {:.6e} N/m (C_PLAN, t = 1 m) -> "
        "sigma_0 = {:.2f} MPa ({:.1f} % de sigma_y; {:.1f} % de sigma_col)".format(
            QP, QP / 1.0e6, QP / SY * 100.0, QP / s_col * 100.0
        )
    )
    lineas.append(
        "                 sin agujero: u_x = {:.4f} mm ; eps_xx = {:.1f} ue ; "
        "sigma_col = {:.2f} MPa ; F_semi = {:.2f} MN/m".format(
            desplazamiento_sin_agujero() * 1.0e3,
            deformacion_sin_agujero() * 1.0e6,
            s_col / 1.0e6,
            f_semi / 1.0e6,
        )
    )
    lineas.append("")
    lineas.append(
        "  Concentración de tensiones (Peterson, placa de ancho finito, "
        "d/H = {:.3f}):".format(D_H)
    )
    lineas.append(
        "    {:<36s}{:>14s}{:>14s}{:>12s}".format(
            "Magnitud", "Teórico", "Numérico", "Error rel."
        )
    )
    linea_fila = "    {:<36s}{:>14s}{:>14s}{:>12s}"
    lineas.append(
        linea_fila.format(
            "Ktn (adimensional)",
            f"{ktn_teo:.5f}",
            _celda(ktn_num),
            "s.d." if ktn_num is None else _fmt_err(ktn_num, ktn_teo),
        )
    )
    lineas.append(
        linea_fila.format(
            "Kt (adimensional)",
            f"{kt_teo:.5f}",
            _celda(kt_num),
            "s.d." if kt_num is None else _fmt_err(kt_num, kt_teo),
        )
    )
    lineas.append(
        linea_fila.format(
            "sigma_max (Pa)",
            f"{sigma_max_teo:.4e}",
            "s.d." if sigma_max_num is None else f"{sigma_max_num:.4e}",
            "s.d."
            if sigma_max_num is None
            else _fmt_err(sigma_max_num, sigma_max_teo),
        )
    )
    lineas.append(
        linea_fila.format(
            "  en MPa",
            f"{sigma_max_teo / 1.0e6:.2f}",
            "s.d." if sigma_max_num is None else f"{sigma_max_num / 1.0e6:.2f}",
            "",
        )
    )
    lineas.append(f"    sigma_net = q_x*H/(H-d) = {_fmt_pa(s_net)}")
    lineas.append("")
    lineas.append("  Inicio de plastificación (rampa de carga, t adimensional en [0, 1]):")
    lineas.append(f"    t_crit_teo = sigma_y / sigma_max          = {t_teo:.5f}")
    if plastico is not None and plastico.instante_critico is not None:
        t_num = plastico.instante_critico
        lineas.append(
            "    t_crit_num (primer instante con V1 > {:.1e}) = {:.5f}".format(
                UMBRAL_V1, t_num
            )
        )
        if plastico.numero_orden_critico is not None:
            if plastico.t_desde_inst:
                origen_t = "t leído en la columna INST"
            else:
                origen_t = "t = (NUME_ORDRE - {:.0f})/(N - 1)".format(
                    plastico.orden_inicial if plastico.orden_inicial is not None else 1.0
                )
            lineas.append(
                "      (NUME_ORDRE = {:.0f} de N = {} instantes, primer orden {:.0f}; "
                "{})".format(
                    plastico.numero_orden_critico,
                    plastico.n_orden_instantes,
                    plastico.orden_inicial if plastico.orden_inicial is not None else 1.0,
                    origen_t,
                )
            )
            if (
                plastico.serie_extrema
                and plastico.filas_serie is not None
                and plastico.n_orden_instantes
                and plastico.filas_serie != plastico.n_orden_instantes
            ):
                por_instante = plastico.filas_serie / plastico.n_orden_instantes
                lineas.append(
                    "      (tabla EXTREMA: {} filas de la serie, {:g} por instante "
                    "({}); N = {} contado sobre los NUME_ORDRE distintos)".format(
                        plastico.filas_serie,
                        por_instante,
                        ", ".join(plastico.extremas),
                        plastico.n_orden_instantes,
                    )
                )
        lineas.append(
            f"    error relativo (numérico frente a teórico)  = {_fmt_err(t_num, t_teo)}"
        )
    elif plastico is not None and plastico.numero_orden_critico is not None:
        lineas.append(
            "    t_crit_num: no evaluable en t (una sola fila de la tabla; "
            "NUME_ORDRE = {:.0f})".format(plastico.numero_orden_critico)
        )
    elif plastico is not None:
        lineas.append(
            "    t_crit_num: ningún instante de la tabla supera "
            f"V1 > {UMBRAL_V1:.1e}; no se detecta plastificación"
        )
    else:
        lineas.append("    t_crit_num: s.d. (no se ha facilitado tabla plástica)")

    if perfil_el is not None or perfil_pl is not None:
        lineas.append("")
        lineas.append(
            "  Perfil en el ligamento neto (x = L/2 = 0.50 m, y en [0.08, 0.20] m):"
        )
        lineas.append(
            f"    Equilibrio teórico del semiligamento: F_semi = sigma_0*H/2 = "
            f"{f_semi / 1.0e6:.2f} MN/m"
        )
        if perfil_el is not None:
            lineas.append(
                f"    Elástico ({perfil_el.n_puntos} pts): "
                f"int sigma_xx dy = {perfil_el.fuerza_integral / 1.0e6:.4f} MN/m "
                f"(error {perfil_el.error_equilibrio_pct:.2f} %)"
            )
            lineas.append(
                f"      sigma_xx(y=R) = {perfil_el.sixx_borde / 1.0e6:.2f} MPa ; "
                f"sigma_xx(y=H/2) = {perfil_el.sixx_exterior / 1.0e6:.2f} MPa"
                + (
                    f" ; eps_xx(y=R) = {perfil_el.epxx_borde * 1.0e6:.1f} ue"
                    if perfil_el.epxx_borde is not None
                    else ""
                )
            )
        if perfil_pl is not None:
            lineas.append(
                f"    Plástico ({perfil_pl.n_puntos} pts): "
                f"int sigma_xx dy = {perfil_pl.fuerza_integral / 1.0e6:.4f} MN/m "
                f"(error {perfil_pl.error_equilibrio_pct:.2f} %)"
            )
            lineas.append(
                f"      sigma_xx(y=R) = {perfil_pl.sixx_borde / 1.0e6:.2f} MPa ; "
                f"sigma_xx(y=H/2) = {perfil_pl.sixx_exterior / 1.0e6:.2f} MPa"
                + (
                    f" ; eps_xx(y=R) = {perfil_pl.epxx_borde * 1.0e6:.1f} ue"
                    if perfil_pl.epxx_borde is not None
                    else ""
                )
            )
            if perfil_pl.fraccion_plastificada is not None:
                lineas.append(
                    "      Fracción de ligamento plastificado (V1 > {:.0e}): "
                    "{:.1f} % ({}/{} puntos ; V1_max = {:.4e})".format(
                        UMBRAL_V1_PLAST,
                        perfil_pl.fraccion_plastificada * 100.0,
                        perfil_pl.n_puntos_plastificados,
                        perfil_pl.n_puntos,
                        perfil_pl.v1_max if perfil_pl.v1_max is not None else 0.0,
                    )
                )
        if perfil_el is not None and perfil_pl is not None:
            comp = comparar_perfiles_ligamento(perfil_el, perfil_pl, lineal, plastico)
            lineas.append("    Redistribución de tensiones y amplificación:")
            lineas.append(
                f"      Recorte del pico en y = R:     -{comp.recorte_pico_pa / 1.0e6:.2f} MPa "
                f"(-{comp.recorte_pico_pct:.1f} %, hacia ~sigma_y = {SY / 1.0e6:.0f} MPa)"
            )
            lineas.append(
                f"      Elevación en el borde y = H/2: {comp.elevacion_ext_pa / 1.0e6:+.2f} MPa "
                f"({comp.elevacion_ext_pct:+.1f} %, conservando F_semi = {f_semi / 1.0e6:.2f} MN/m)"
            )
            if comp.factor_epxx_borde is not None:
                lineas.append(
                    f"      Amplificación de eps_xx en y = R:  "
                    f"eps_pl / eps_el = {comp.factor_epxx_borde:.2f}x"
                )
            if comp.factor_dx_carga is not None:
                lineas.append(
                    f"      Amplificación de DX en borde carga: "
                    f"DX_pl / DX_el = {comp.factor_dx_carga:.3f}x"
                )

    lineas.append("")
    lineas.append("  Extremos leídos en las tablas:")
    if lineal is not None:
        lineas.append(f"    lineal  ({lineal.origen}): {lineal.filas} filas")
        lineas.append(f"      SIXX: max = {_fmt_pa(lineal.sigma_max)}")
        lineas.append(f"            min = {_fmt_pa(lineal.sigma_min)}")
        if lineal.vmis_max is not None:
            lineas.append(f"      VMIS: max = {_fmt_pa(lineal.vmis_max)}")
        if lineal.dx_carga_medio is not None:
            lineas.append(
                f"      DX carga: medio = {lineal.dx_carga_medio * 1.0e3:.4f} mm "
                f"(min = {lineal.dx_carga_min * 1.0e3:.4f} mm, "
                f"max = {lineal.dx_carga_max * 1.0e3:.4f} mm)"
            )
    else:
        lineas.append("    lineal: s.d.")
    if plastico is not None:
        lineas.append(
            f"    plástico ({plastico.origen}): {plastico.n_instantes} instantes"
        )
        lineas.append(f"      V1:   max = {plastico.v1_max:.6e} (adimensional)")
        if plastico.vmis_max is not None:
            lineas.append(f"      VMIS: max = {_fmt_pa(plastico.vmis_max)}")
        if plastico.dx_carga_medio is not None:
            lineas.append(
                f"      DX carga (t=1): medio = {plastico.dx_carga_medio * 1.0e3:.4f} mm "
                f"(min = {plastico.dx_carga_min * 1.0e3:.4f} mm, "
                f"max = {plastico.dx_carga_max * 1.0e3:.4f} mm)"
            )
    else:
        lineas.append("    plástico: s.d.")
    lineas.append(sep)
    return "\n".join(lineas)


# ----------------------------------------------------------------------------
# Modo demo: tablas y perfiles sintéticos coherentes con el equilibrio integral
# ----------------------------------------------------------------------------
def tablas_sinteticas() -> Tuple[Tabla, Tabla]:
    """Construye una tabla elástica y una plástica sintéticas (sin ficheros)."""
    _, kt = peterson(D_H)
    sigma_max = kt * QP
    s_net = sigma_neta()
    t_crit = t_crit_teorico(sigma_max)

    # Desplazamiento horizontal medio del borde cargado (placa con agujero):
    # algo superior al de placa maciza (0.5714 mm) por pérdida de rigidez.
    dx_el = desplazamiento_sin_agujero() * 1.12
    dx_pl_final = dx_el * 1.16

    cab_lin = ["SIXX", "VMIS", "DX"]
    sixx_seccion = [
        sigma_max,
        sigma_max * 0.86,
        sigma_max * 0.72,
        sigma_max * 0.55,
        s_net,
    ]
    filas_lin = [[s, abs(s), dx_el] for s in sixx_seccion]
    filas_lin.append([-QP, QP, dx_el])

    cab_pla = ["INST", "V1", "VMIS", "DX"]
    filas_pla = []
    for i in range(21):
        t = i * 0.05
        v1 = max(0.0, t - t_crit) * 1.2e-2
        vmis = min(t * sigma_max, SY + ET * v1)
        dx_t = dx_el * t + (dx_pl_final - dx_el) * max(0.0, (t - t_crit) / (1.0 - t_crit))
        filas_pla.append([t, v1, vmis, dx_t])
    return (
        Tabla(cabecera=cab_lin, filas=filas_lin, origen="demo_sintetico_lineal"),
        Tabla(cabecera=cab_pla, filas=filas_pla, origen="demo_sintetico_plastico"),
    )


def perfiles_sinteticos(n_puntos: int = 25) -> Tuple[PerfilLigamento, PerfilLigamento]:
    """Perfiles sintéticos elástico y plástico en x = L/2 con F_semi exacto.

    Ambos perfiles se evalúan en ``n_puntos`` equidistantes en [R, H/2] =
    [0.08, 0.20] m y verifican exactamente la integral de equilibrio
    ``int_R^(H/2) sigma_xx dy = 24.00 MN/m`` con la regla del trapecio:
    - Elástico: pico exactamente igual a Kt*sigma_0 = 447.14 MPa en y = R y
      caída tipo Kirsch hacia el borde libre y = H/2.
    - Elastoplástico: pico recortado cerca de sigma_y = 250 MPa (con ligero
      endurecimiento E_T = 2 GPa) en el ~40 % interior del ligamento y tensión
      elevada en el ligamento exterior para mantener exactamente los 24.00 MN/m.
    """
    _, kt = peterson(D_H)
    sigma_pico = kt * QP
    f_obj = fuerza_semiligamento()
    ys = [R + (H / 2.0 - R) * i / (n_puntos - 1) for i in range(n_puntos)]

    # --- Perfil elástico: base Kirsch f(y) = 0.5*(R/y)^2 + 1.5*(R/y)^4 ---
    # Forma sigma(y) = sigma_pico - alfa * (1 - g(y)), con g(R) = 1.
    g_el = [0.5 * (R / y) ** 2 + 1.5 * (R / y) ** 4 for y in ys]
    g_norm = [v / g_el[0] for v in g_el]  # vale 1 en y = R
    uno_menos_g = [1.0 - v for v in g_norm]
    int_const = sigma_pico * (ys[-1] - ys[0])
    int_umg = integrar_trapecios(ys, uno_menos_g)
    alfa = (int_const - f_obj) / int_umg
    sixx_el = [sigma_pico - alfa * u for u in uno_menos_g]

    pts_el = [
        PuntoLigamento(y=y, sixx=s, epxx=s / E)
        for y, s in zip(ys, sixx_el)
    ]

    # --- Perfil plástico: zona plastificada hasta y_p = 0.116 m (~30 % lig.) ---
    # En la zona plastificada (y <= y_p) la tensión queda limitada por sigma_y
    # más el ligero endurecimiento E_T*V1; en la zona elástica exterior (y > y_p)
    # la tensión decae de forma convexa tipo Kirsch desde sigma_y hasta un valor
    # en el borde exterior y = H/2 superior al elástico, conservando exactamente
    # la resultante integral F_semi = 24.00 MN/m.
    y_plast = R + 0.30 * (H / 2.0 - R)
    v1_max_borde = 5.4e-3
    v1_pl = [
        v1_max_borde * ((y_plast - y) / (y_plast - R)) ** 1.6 if y < y_plast else 0.0
        for y in ys
    ]
    base_pl = []
    peso_ext = []
    for y, v1 in zip(ys, v1_pl):
        if y <= y_plast:
            base_pl.append(SY + ET * v1)
            peso_ext.append(0.0)
        else:
            # Caída cóncava hacia arriba desde SY en y_plast hasta ~150 MPa en H/2
            xi = (y - y_plast) / (ys[-1] - y_plast)
            dec = (1.0 - xi) ** 2.2
            base_pl.append(150.0e6 + (SY - 150.0e6) * dec)
            peso_ext.append(1.0 - dec)
    int_base = integrar_trapecios(ys, base_pl)
    int_peso = integrar_trapecios(ys, peso_ext)
    beta = (f_obj - int_base) / int_peso
    sixx_pl = [b + beta * w for b, w in zip(base_pl, peso_ext)]

    pts_pl = []
    for y, s, v1 in zip(ys, sixx_pl, v1_pl):
        vmis = min(s, SY + ET * v1) if v1 > 0.0 else s
        epxx = s / E + v1
        pts_pl.append(PuntoLigamento(y=y, sixx=s, epxx=epxx, vmis=vmis, v1=v1))

    return (
        PerfilLigamento(origen="demo_perfil_ligamento_lineal", puntos=pts_el),
        PerfilLigamento(origen="demo_perfil_ligamento_plastico", puntos=pts_pl),
    )


def _csv_perfil_multibloque(perfil: PerfilLigamento, es_plastico: bool) -> str:
    """Serializa un PerfilLigamento imitando la salida multibloque de Code_Aster."""
    lineas: List[str] = []
    et = "pl" if es_plastico else "el"
    lineas.append("INTITULE,ABSC_CURV,COOR_X,COOR_Y,SIXX")
    for p in perfil.puntos:
        lineas.append(f"ligamento_sigm_{et},{p.y - R:.6f},0.500000,{p.y:.6f},{p.sixx:.6e}")
    lineas.append("INTITULE,ABSC_CURV,COOR_X,COOR_Y,EPXX")
    for p in perfil.puntos:
        ep = p.epxx if p.epxx is not None else p.sixx / E
        lineas.append(f"ligamento_epsi_{et},{p.y - R:.6f},0.500000,{p.y:.6f},{ep:.6e}")
    if es_plastico:
        lineas.append("INTITULE,ABSC_CURV,COOR_X,COOR_Y,VMIS")
        for p in perfil.puntos:
            vm = p.vmis if p.vmis is not None else p.sixx
            lineas.append(f"ligamento_sieq_{et},{p.y - R:.6f},0.500000,{p.y:.6f},{vm:.6e}")
        lineas.append("INTITULE,ABSC_CURV,COOR_X,COOR_Y,V1")
        for p in perfil.puntos:
            v1 = p.v1 if p.v1 is not None else 0.0
            lineas.append(f"ligamento_vari_{et},{p.y - R:.6f},0.500000,{p.y:.6f},{v1:.6e}")
    return "\n".join(lineas) + "\n"


def autochequeo(
    lineal: ResultLineal,
    plastico: ResultPlastico,
    perfil_el: Optional[ResultPerfilLigamento] = None,
    perfil_pl: Optional[ResultPerfilLigamento] = None,
) -> List[str]:
    """Compara las magnitudes de referencia con las obtenidas en la demo."""
    ktn_teo, kt_teo = peterson(D_H)
    s_net = sigma_neta()
    s_col = sigma_colapso_neto()
    f_semi = fuerza_semiligamento()
    t_teo = t_crit_teorico(lineal.sigma_max)
    comprobaciones = [
        ("Ktn de Peterson", ktn_teo, REF_KTN),
        ("Kt de Peterson", kt_teo, REF_KT),
        ("sigma_max = Kt*q_x", lineal.sigma_max, REF_SIGMA_MAX),
        ("t_crit_teo = sigma_y/sigma_max", t_teo, REF_T_CRIT_TEO),
        ("sigma_net = q_x*H/(H-d)", s_net, REF_SIGMA_NET),
        ("sigma_col = sigma_y*(H-2R)/H", s_col, REF_SIGMA_COL),
        ("F_semi = sigma_0*H/2", f_semi, REF_F_SEMI),
    ]
    if perfil_el is not None:
        comprobaciones.append(
            ("F_semi integral elástica", perfil_el.fuerza_integral, REF_F_SEMI)
        )
    if perfil_pl is not None:
        comprobaciones.append(
            ("F_semi integral plástica", perfil_pl.fuerza_integral, REF_F_SEMI)
        )
    problemas: List[str] = []
    for nombre, obtenido, referencia in comprobaciones:
        desvio = abs(obtenido - referencia) / abs(referencia)
        if desvio > TOL_REL_AUTO:
            problemas.append(
                f"{nombre}: obtenido {obtenido:.6e}, referencia {referencia:.6e} "
                f"(desvío relativo {desvio:.2e} > {TOL_REL_AUTO:.0e})"
            )
    if perfil_el is not None and perfil_pl is not None:
        if perfil_pl.sixx_borde >= perfil_el.sixx_borde:
            problemas.append("redistribución: no se observa recorte del pico en y = R")
        if perfil_pl.sixx_exterior <= perfil_el.sixx_exterior:
            problemas.append("redistribución: no se observa elevación en y = H/2")
        if (
            perfil_pl.fraccion_plastificada is None
            or not (0.10 <= perfil_pl.fraccion_plastificada <= 0.85)
        ):
            problemas.append("fracción de ligamento plastificado fuera de rango físico")
    return problemas


def modo_demo() -> int:
    """Demostración completa con datos y perfiles sintéticos; devuelve 0."""
    tabla_lin, tabla_pla = tablas_sinteticas()
    lineal = analizar_lineal(tabla_lin)
    plastico = analizar_plastico(tabla_pla)
    p_el_raw, p_pl_raw = perfiles_sinteticos()
    with tempfile.TemporaryDirectory(prefix="postproceso_p01_demo_") as tmp:
        r_el = Path(tmp) / "perfil_ligamento_lineal.csv"
        r_pl = Path(tmp) / "perfil_ligamento_plastico.csv"
        r_el.write_text(_csv_perfil_multibloque(p_el_raw, False), encoding="utf-8")
        r_pl.write_text(_csv_perfil_multibloque(p_pl_raw, True), encoding="utf-8")
        res_pel = analizar_perfil_ligamento(leer_perfil_ligamento(str(r_el)))
        res_ppl = analizar_perfil_ligamento(leer_perfil_ligamento(str(r_pl)))
    res_pel.origen = "demo_perfil_ligamento_lineal"
    res_ppl.origen = "demo_perfil_ligamento_plastico"

    print(
        construir_informe(
            lineal,
            plastico,
            etiqueta="datos sintéticos (modo demo)",
            perfil_el=res_pel,
            perfil_pl=res_ppl,
        )
    )
    problemas = autochequeo(lineal, plastico, res_pel, res_ppl)
    if problemas:
        for problema in problemas:
            print(f"postproceso_p01: ERROR de auto-comprobación: {problema}", file=sys.stderr)
        return 1
    print(
        "  Auto-comprobación interna (tolerancia relativa "
        f"{TOL_REL_AUTO:.0e}): 9/9 magnitudes de referencia y equilibrio "
        "integral (24.00 MN/m) verificados."
    )
    return 0


# ----------------------------------------------------------------------------
# Interfaz de línea de comandos
# ----------------------------------------------------------------------------
def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Postproceso de la Práctica 1 (placa con agujero, sigma_0 = 120 MPa): "
            "contraste con Peterson, inicio de plastificación de Von Mises y "
            "equilibrio/redistribución en el ligamento neto. Librería estándar "
            "de Python 3, sin dependencias externas."
        )
    )
    parser.add_argument(
        "--lineal",
        metavar="FICHERO",
        help="tabla CSV de IMPR_TABLE generada por lineal.comm (formato "
        "ancho o tidy, detectado automáticamente)",
    )
    parser.add_argument(
        "--plastico",
        metavar="FICHERO",
        help="tabla CSV de IMPR_TABLE generada por plastico_vmis.comm "
        "(formato ancho o tidy, detectado automáticamente)",
    )
    parser.add_argument(
        "--perfil-lineal",
        metavar="FICHERO",
        help="tabla CSV de MACR_LIGN_COUPE (perfil_ligamento_lineal.csv) "
        "sobre el semiligamento x = 0.5 m, y en [0.08, 0.20] m",
    )
    parser.add_argument(
        "--perfil-plastico",
        metavar="FICHERO",
        help="tabla CSV de MACR_LIGN_COUPE (perfil_ligamento_plastico.csv) "
        "sobre el semiligamento en el instante final INST=1.0",
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        help="ejecuta una demostración completa con datos y perfiles sintéticos "
        "físicamente consistentes, sin leer ficheros, y devuelve el código 0",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _parser().parse_args(argv)
    if args.demo:
        return modo_demo()
    if not any((args.lineal, args.plastico, args.perfil_lineal, args.perfil_plastico)):
        print(
            "postproceso_p01: no se ha indicado ninguna acción; use "
            "--lineal FICHERO, --plastico FICHERO, --perfil-lineal FICHERO, "
            "--perfil-plastico FICHERO o --demo (véase --help).",
            file=sys.stderr,
        )
        return 2
    try:
        lineal = analizar_fichero_lineal(args.lineal) if args.lineal else None
        plastico = (
            analizar_fichero_plastico(args.plastico) if args.plastico else None
        )
        perfil_el = (
            analizar_perfil_ligamento(leer_perfil_ligamento(args.perfil_lineal))
            if args.perfil_lineal
            else None
        )
        perfil_pl = (
            analizar_perfil_ligamento(leer_perfil_ligamento(args.perfil_plastico))
            if args.perfil_plastico
            else None
        )
    except (TablaError, OSError) as exc:
        print(f"postproceso_p01: ERROR: {exc}", file=sys.stderr)
        return 2
    origen = " + ".join(
        ruta
        for ruta in (args.lineal, args.plastico, args.perfil_lineal, args.perfil_plastico)
        if ruta
    )
    print(construir_informe(lineal, plastico, etiqueta=origen,
                            perfil_el=perfil_el, perfil_pl=perfil_pl))
    return 0


if __name__ == "__main__":
    sys.exit(main())
