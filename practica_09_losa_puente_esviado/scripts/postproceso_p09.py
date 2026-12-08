#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Postproceso y contraste analítico de la Práctica 9 (losa de puente esviado).

Python 3 puro (solo librería estándar, sin dependencias externas). Calcula las
magnitudes analíticas de referencia ("número gordo"), lee las tablas CSV
exportadas por Code_Aster v16.5 (``IMPR_TABLE`` con ``FORMAT='TABLEAU'`` y
``SEPARATEUR=','``) de las cinco etapas del cálculo y los perfiles
``MACR_LIGN_COUPE`` a lo largo de la diagonal obtusa, y genera un informe
comparativo completo:

- Equilibrio vertical global: suma de las 6 reacciones frente a Q_tot = 4950.6 kN.
- Diagnóstico de singularidad puntual: divergencia del momento flector pico
  al pasar de ``Mesh1_losa_gruesa`` a ``Mesh1_losa_fina`` con apoyos puntuales
  y efecto del capitel: el parche rígido ``LIAISON_SOLIDE`` traslada la
  singularidad a sus esquinas, y el capitel elástico (muelles ``DIS_T`` con la
  rigidez axil de la pila repartida en el parche) la suaviza.
- Diagnóstico de levantamiento: detección de reacciones negativas en cálculo
  lineal bilateral (``ap_i2`` y ``ap_d2``) y comprobación en el cálculo
  unilateral ``LIAISON_UNIL`` de reacción no negativa, despegue real ``DZ > 0``
  y redistribución de compresiones entre los 4 apoyos activos.

Uso:
    python3 postproceso_p09.py --demo
    python3 postproceso_p09.py --gruesa r_g.csv --fina r_f.csv \\
        --capitel r_c.csv --capitel-elastico r_ce.csv --unilateral r_u.csv \\
        --perfil-capitel p_c.csv --perfil-capitel-elastico p_ce.csv \\
        --perfil-unilateral p_u.csv

Códigos de salida: 0 en éxito; 2 en error de uso, fichero o formato (sin traceback).
"""

import argparse
import csv
import math
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Parámetros físicos y geométricos SI de la Práctica 9
# ---------------------------------------------------------------------------
L_VANO = 16.0          # m, luz longitudinal según X
W_ANCHO = 10.0         # m, anchura transversal según Y
ALPHA_DEG = 40.0       # grados, ángulo de esviaje
H_LOSA = 0.65          # m, espesor constante de la losa
U_INSET = 0.40         # m, retranqueo de la línea de apoyos respecto al borde
PAD_LADO = 0.80        # m, lado del parche rígido de capitel
Y_APOYOS = (2.5, 5.0, 7.5)

E_HORM = 32.0e9        # Pa, hormigón C30/37
NU_HORM = 0.20         # coeficiente de Poisson
RHO_HORM = 2500.0      # kg/m3, densidad
G_GRAV = 9.81          # m/s2, gravedad
Q_TRAF = 15.0e3        # N/m2, magnitud de la sobrecarga uniforme de tráfico

CLAVES_APOYOS = ("i1", "i2", "i3", "d1", "d2", "d3")
NOMBRES_APOYOS = ("ap_i1", "ap_i2", "ap_i3", "ap_d1", "ap_d2", "ap_d3")
TOL_REAC_CERO_KN = 1.0e-2     # kN, tolerancia de reacción nula en apoyo despegado
TOL_REL_AUTO = 1.0e-3         # tolerancia relativa de auto-comprobación --demo


class PostprocesoError(Exception):
    """Error controlado de lectura o validación de tablas CSV de Code_Aster."""


# ---------------------------------------------------------------------------
# Estructuras de datos
# ---------------------------------------------------------------------------
@dataclass
class ReferenciasAnaliticas:
    """Resultados del cálculo manual ("número gordo") de la losa esviada."""

    area_m2: float
    dx_esviaje_m: float
    gamma_kn_m3: float
    g_propio_kn_m2: float
    q_trafico_kn_m2: float
    p_total_kn_m2: float
    q_total_kn: float
    reaccion_media_kn: float
    rigidez_d_mnm: float
    l_apoyos_m: float
    l_perp_m: float
    l_diag_obtusa_m: float
    l_diag_aguda_m: float
    m0_orto_knm_m: float
    w0_orto_mm: float
    m0_apoyos_knm_m: float
    w0_apoyos_mm: float
    m0_perp_knm_m: float
    w0_perp_mm: float


@dataclass
class ResultadoEtapa:
    """Resumen numérico parseado desde UNITE=26 de una corrida Code_Aster."""

    etiqueta: str
    reacciones_kn: Dict[str, float]        # claves: i1..d3 [kN]
    dz_centro_mm: float                    # flecha en centro [mm] (negativa = descenso)
    dz_apoyos_mm: Dict[str, float]         # claves: i1..d3 [mm] (positiva = despegue)
    mxx_max_knm_m: float
    mxx_min_knm_m: float
    myy_max_knm_m: float
    myy_min_knm_m: float
    mxy_max_knm_m: float
    mxy_min_knm_m: float
    mxx_centro_knm_m: Optional[float] = None
    myy_centro_knm_m: Optional[float] = None
    mxy_centro_knm_m: Optional[float] = None
    mxx_ap_i3_knm_m: Optional[float] = None
    myy_ap_i3_knm_m: Optional[float] = None
    mxy_ap_i3_knm_m: Optional[float] = None

    @property
    def suma_reacciones_kn(self) -> float:
        return sum(self.reacciones_kn[k] for k in CLAVES_APOYOS)

    @property
    def pico_momento_abs_knm_m(self) -> float:
        return max(
            abs(self.mxx_max_knm_m),
            abs(self.mxx_min_knm_m),
            abs(self.myy_max_knm_m),
            abs(self.myy_min_knm_m),
        )

    @property
    def apoyos_negativos(self) -> List[str]:
        return [
            "ap_{0}".format(k)
            for k in CLAVES_APOYOS
            if self.reacciones_kn[k] < -TOL_REAC_CERO_KN
        ]

    @property
    def apoyos_levantados(self) -> List[str]:
        return [
            "ap_{0}".format(k)
            for k in CLAVES_APOYOS
            if self.dz_apoyos_mm.get(k, 0.0) > 1.0e-3
        ]


@dataclass
class ResultadoPerfilDiagonal:
    """Resumen del corte MACR_LIGN_COUPE a lo largo de la diagonal obtusa."""

    etiqueta: str
    n_puntos: int
    longitud_m: float
    mxx_max_knm_m: float
    mxx_min_knm_m: float
    myy_max_knm_m: float
    myy_min_knm_m: float
    mxy_abs_max_knm_m: float
    mxx_centro_knm_m: float
    myy_centro_knm_m: float


# ---------------------------------------------------------------------------
# Cálculo analítico ("número gordo")
# ---------------------------------------------------------------------------
def calcular_referencias() -> ReferenciasAnaliticas:
    """Calcula todas las magnitudes analíticas de referencia en unidades ingenieriles."""
    alpha_rad = math.radians(ALPHA_DEG)
    tana = math.tan(alpha_rad)
    cosa = math.cos(alpha_rad)

    area = L_VANO * W_ANCHO
    dx_esviaje = W_ANCHO * tana

    gamma_n_m3 = RHO_HORM * G_GRAV
    g_propio_n_m2 = gamma_n_m3 * H_LOSA
    p_total_n_m2 = g_propio_n_m2 + Q_TRAF
    q_total_n = p_total_n_m2 * area
    reac_med_n = q_total_n / 6.0

    rigidez_d = E_HORM * (H_LOSA ** 3) / (12.0 * (1.0 - NU_HORM ** 2))

    l_apoyos = L_VANO - 2.0 * U_INSET
    l_perp = L_VANO * cosa

    # Coordenadas de los apoyos extremos para diagonales
    xi3, yi3 = U_INSET + Y_APOYOS[2] * tana, Y_APOYOS[2]
    xd1, yd1 = (L_VANO - U_INSET) + Y_APOYOS[0] * tana, Y_APOYOS[0]
    xi1, yi1 = U_INSET + Y_APOYOS[0] * tana, Y_APOYOS[0]
    xd3, yd3 = (L_VANO - U_INSET) + Y_APOYOS[2] * tana, Y_APOYOS[2]
    l_diag_obt = math.hypot(xd1 - xi3, yd1 - yi3)
    l_diag_acu = math.hypot(xd3 - xi1, yd3 - yi1)

    def _banda(luz: float) -> Tuple[float, float]:
        m0_nm = p_total_n_m2 * (luz ** 2) / 8.0
        w0_m = 5.0 * p_total_n_m2 * (luz ** 4) / (384.0 * rigidez_d)
        return m0_nm / 1.0e3, w0_m * 1.0e3

    m0_orto, w0_orto = _banda(L_VANO)
    m0_ap, w0_ap = _banda(l_apoyos)
    m0_perp, w0_perp = _banda(l_perp)

    return ReferenciasAnaliticas(
        area_m2=area,
        dx_esviaje_m=dx_esviaje,
        gamma_kn_m3=gamma_n_m3 / 1.0e3,
        g_propio_kn_m2=g_propio_n_m2 / 1.0e3,
        q_trafico_kn_m2=Q_TRAF / 1.0e3,
        p_total_kn_m2=p_total_n_m2 / 1.0e3,
        q_total_kn=q_total_n / 1.0e3,
        reaccion_media_kn=reac_med_n / 1.0e3,
        rigidez_d_mnm=rigidez_d / 1.0e6,
        l_apoyos_m=l_apoyos,
        l_perp_m=l_perp,
        l_diag_obtusa_m=l_diag_obt,
        l_diag_aguda_m=l_diag_acu,
        m0_orto_knm_m=m0_orto,
        w0_orto_mm=w0_orto,
        m0_apoyos_knm_m=m0_ap,
        w0_apoyos_mm=w0_ap,
        m0_perp_knm_m=m0_perp,
        w0_perp_mm=w0_perp,
    )


# ---------------------------------------------------------------------------
# Lectura tolerante de bloques CSV de Code_Aster (IMPR_TABLE)
# ---------------------------------------------------------------------------
def _parse_float(valor: str, contexto: str) -> float:
    try:
        return float(valor.strip().replace("D", "E").replace("d", "e"))
    except ValueError as exc:
        raise PostprocesoError(
            "Valor numérico inválido '{0}' en {1}.".format(valor, contexto)
        ) from exc


def _leer_bloques_csv(ruta: Path) -> List[Tuple[List[str], List[Dict[str, str]]]]:
    """Separa un fichero IMPR_TABLE concatenado en bloques (cabecera, filas).

    Ignora líneas vacías y comentarios ``#`` generados por Code_Aster, limpia
    espacios en torno a las comas y abre un bloque nuevo cada vez que aparece
    una cabecera que comienza por ``INTITULE`` o ``ABSC_CURV`` o ``COOR_X``.
    """
    if not ruta.is_file():
        raise PostprocesoError("Fichero no encontrado: {0}".format(ruta))

    texto = ruta.read_text(encoding="utf-8", errors="replace")
    bloques: List[Tuple[List[str], List[Dict[str, str]]]] = []
    cabecera_actual: Optional[List[str]] = None
    filas_actuales: List[Dict[str, str]] = []

    lector = csv.reader(texto.splitlines())
    for num_linea, cruda in enumerate(lector, 1):
        if not cruda:
            continue
        celdas = [c.strip() for c in cruda]
        if not any(celdas):
            continue
        if celdas[0].startswith("#"):
            continue

        primera = celdas[0].upper()
        es_cabecera = primera in ("INTITULE", "ABSC_CURV", "COOR_X", "NOEUD") and (
            len(celdas) >= 2
        )
        # Evitar falsos positivos si una fila de datos tiene INTITULE='INTITULE'
        if es_cabecera and all(
            c.replace("_", "").replace("-", "").isalnum() for c in celdas if c
        ):
            if cabecera_actual is not None:
                bloques.append((cabecera_actual, filas_actuales))
            cabecera_actual = [c.upper() for c in celdas]
            filas_actuales = []
            continue

        if cabecera_actual is None:
            raise PostprocesoError(
                "{0}:{1}: datos encontrados antes de una cabecera válida.".format(
                    ruta, num_linea
                )
            )
        fila = {}
        for idx, col in enumerate(cabecera_actual):
            fila[col] = celdas[idx] if idx < len(celdas) else ""
        filas_actuales.append(fila)

    if cabecera_actual is not None:
        bloques.append((cabecera_actual, filas_actuales))

    if not bloques:
        raise PostprocesoError(
            "No se encontraron tablas válidas en {0}.".format(ruta)
        )
    return bloques


def leer_resultado_etapa(ruta_str: str, etiqueta: str) -> ResultadoEtapa:
    """Lee el CSV concatenado de UNITE=26 de cualquiera de las 5 etapas."""
    ruta = Path(ruta_str)
    bloques = _leer_bloques_csv(ruta)

    reacciones_kn: Dict[str, float] = {}
    dz_apoyos_mm: Dict[str, float] = {}
    dz_centro_mm: Optional[float] = None
    extremos: Dict[str, Dict[str, float]] = {
        "MXX": {},
        "MYY": {},
        "MXY": {},
    }
    mom_centro: Dict[str, float] = {}
    mom_ap_i3: Dict[str, float] = {}

    for cabecera, filas in bloques:
        es_tidy_ext = "EXTREMA" in cabecera and "VALE" in cabecera
        for fila in filas:
            intitule = fila.get("INTITULE", "").strip().lower()
            nom_cham = fila.get("NOM_CHAM", "").strip().upper()

            if es_tidy_ext:
                tipo_ext = fila.get("EXTREMA", "").strip().upper()
                if tipo_ext not in ("MAX", "MIN"):
                    continue
                val_knm = _parse_float(fila.get("VALE", ""), "{0}:{1}".format(ruta, intitule)) / 1.0e3
                cmp_col = fila.get("CMP", "").strip().upper()
                clave_m = None
                if cmp_col in ("MXX", "MYY", "MXY"):
                    clave_m = cmp_col
                elif "mxx" in intitule:
                    clave_m = "MXX"
                elif "myy" in intitule:
                    clave_m = "MYY"
                elif "mxy" in intitule:
                    clave_m = "MXY"
                if clave_m is not None:
                    extremos[clave_m][tipo_ext] = val_knm
                continue

            # Reacciones verticales en apoyos (REAC_NODA, RESULTANTE=('DZ',))
            if intitule.startswith("reac_") or (
                nom_cham == "REAC_NODA" and "DZ" in cabecera
            ):
                sufijo = intitule.replace("reac_", "")
                if sufijo in CLAVES_APOYOS:
                    val_n = _parse_float(fila.get("DZ", ""), "{0}:{1}".format(ruta, intitule))
                    reacciones_kn[sufijo] = val_n / 1.0e3
                continue

            # Desplazamientos verticales DZ en centro y apoyos
            if intitule == "dz_centro":
                val_m = _parse_float(fila.get("DZ", ""), "{0}:dz_centro".format(ruta))
                dz_centro_mm = val_m * 1.0e3
                continue

            if intitule.startswith("dz_ap_"):
                sufijo = intitule.replace("dz_ap_", "")
                if sufijo in CLAVES_APOYOS:
                    val_m = _parse_float(fila.get("DZ", ""), "{0}:{1}".format(ruta, intitule))
                    dz_apoyos_mm[sufijo] = val_m * 1.0e3
                continue

            # Momentos locales extraídos en centro y en ap_i3
            if intitule in ("mom_centro", "mom_ap_i3") and "MXX" in cabecera:
                destino = mom_centro if intitule == "mom_centro" else mom_ap_i3
                for comp in ("MXX", "MYY", "MXY"):
                    if comp in fila and fila[comp]:
                        destino[comp] = (
                            _parse_float(fila[comp], "{0}:{1}:{2}".format(ruta, intitule, comp))
                            / 1.0e3
                        )

    faltantes_reac = [k for k in CLAVES_APOYOS if k not in reacciones_kn]
    if faltantes_reac:
        raise PostprocesoError(
            "{0}: faltan reacciones para los apoyos {1}.".format(
                ruta, ", ".join("ap_" + k for k in faltantes_reac)
            )
        )
    if dz_centro_mm is None:
        raise PostprocesoError("{0}: falta el desplazamiento dz_centro.".format(ruta))
    for comp in ("MXX", "MYY", "MXY"):
        if "MAX" not in extremos[comp] or "MIN" not in extremos[comp]:
            raise PostprocesoError(
                "{0}: faltan extremos MAX/MIN de {1}.".format(ruta, comp)
            )
    for k in CLAVES_APOYOS:
        dz_apoyos_mm.setdefault(k, 0.0)

    return ResultadoEtapa(
        etiqueta=etiqueta,
        reacciones_kn=reacciones_kn,
        dz_centro_mm=dz_centro_mm,
        dz_apoyos_mm=dz_apoyos_mm,
        mxx_max_knm_m=extremos["MXX"]["MAX"],
        mxx_min_knm_m=extremos["MXX"]["MIN"],
        myy_max_knm_m=extremos["MYY"]["MAX"],
        myy_min_knm_m=extremos["MYY"]["MIN"],
        mxy_max_knm_m=extremos["MXY"]["MAX"],
        mxy_min_knm_m=extremos["MXY"]["MIN"],
        mxx_centro_knm_m=mom_centro.get("MXX"),
        myy_centro_knm_m=mom_centro.get("MYY"),
        mxy_centro_knm_m=mom_centro.get("MXY"),
        mxx_ap_i3_knm_m=mom_ap_i3.get("MXX"),
        myy_ap_i3_knm_m=mom_ap_i3.get("MYY"),
        mxy_ap_i3_knm_m=mom_ap_i3.get("MXY"),
    )


def leer_perfil_diagonal(ruta_str: str, etiqueta: str) -> ResultadoPerfilDiagonal:
    """Lee un perfil MACR_LIGN_COUPE (UNITE=27) a lo largo de la diagonal obtusa."""
    ruta = Path(ruta_str)
    bloques = _leer_bloques_csv(ruta)

    absc: List[float] = []
    mxx_list: List[float] = []
    myy_list: List[float] = []
    mxy_list: List[float] = []

    for cabecera, filas in bloques:
        if "ABSC_CURV" not in cabecera or "MXX" not in cabecera:
            continue
        for fila in filas:
            s_val = _parse_float(fila.get("ABSC_CURV", ""), "{0}:ABSC_CURV".format(ruta))
            mxx = _parse_float(fila.get("MXX", ""), "{0}:MXX".format(ruta)) / 1.0e3
            myy = _parse_float(fila.get("MYY", ""), "{0}:MYY".format(ruta)) / 1.0e3
            mxy = _parse_float(fila.get("MXY", ""), "{0}:MXY".format(ruta)) / 1.0e3
            absc.append(s_val)
            mxx_list.append(mxx)
            myy_list.append(myy)
            mxy_list.append(mxy)

    if len(absc) < 3:
        raise PostprocesoError(
            "{0}: perfil diagonal con menos de 3 puntos válidos.".format(ruta)
        )

    s_medio = 0.5 * (absc[0] + absc[-1])
    idx_med = min(range(len(absc)), key=lambda i: abs(absc[i] - s_medio))

    return ResultadoPerfilDiagonal(
        etiqueta=etiqueta,
        n_puntos=len(absc),
        longitud_m=abs(absc[-1] - absc[0]),
        mxx_max_knm_m=max(mxx_list),
        mxx_min_knm_m=min(mxx_list),
        myy_max_knm_m=max(myy_list),
        myy_min_knm_m=min(myy_list),
        mxy_abs_max_knm_m=max(abs(v) for v in mxy_list),
        mxx_centro_knm_m=mxx_list[idx_med],
        myy_centro_knm_m=myy_list[idx_med],
    )


# ---------------------------------------------------------------------------
# Datos sintéticos realistas para --demo y tests de regresión
# ---------------------------------------------------------------------------
def _csv_sintetico_etapa(
    reacciones_kn: Dict[str, float],
    dz_centro_mm: float,
    dz_apoyos_mm: Dict[str, float],
    mxx_max_min: Tuple[float, float],
    myy_max_min: Tuple[float, float],
    mxy_max_min: Tuple[float, float],
    mom_centro_knm: Tuple[float, float, float],
    mom_i3_knm: Tuple[float, float, float],
) -> str:
    """Genera un CSV sintético con el formato real exacto de Code_Aster IMPR_TABLE."""
    lineas = [
        "#--------------------------------------------------------------------------------",
        "#ASTER 16.05.00 CONCEPT tab_reac CALCULE LE 07/12/2026",
        "INTITULE, RESU, NOM_CHAM, NUME_ORDRE, INST, DZ",
    ]
    for k in CLAVES_APOYOS:
        lineas.append(
            "reac_{0}, resu, REAC_NODA, 1, 1.00000E+00, {1:.6E}".format(
                k, reacciones_kn[k] * 1.0e3
            )
        )
    lineas.extend([
        "#--------------------------------------------------------------------------------",
        "INTITULE, NOEUD, RESU, NOM_CHAM, NUME_ORDRE, INST, DZ",
        "dz_centro, N100, resu, DEPL, 1, 1.00000E+00, {0:.6E}".format(
            dz_centro_mm / 1.0e3
        ),
    ])
    for idx, k in enumerate(CLAVES_APOYOS, 1):
        lineas.append(
            "dz_ap_{0}, N{1}, resu, DEPL, 1, 1.00000E+00, {2:.6E}".format(
                k, idx, dz_apoyos_mm[k] / 1.0e3
            )
        )
    lineas.extend([
        "#--------------------------------------------------------------------------------",
        "INTITULE, RESU, NOM_CHAM, NUME_ORDRE, EXTREMA, NOEUD, CMP, VALE",
        "mxx_ext, resu, EFGE_NOEU, 1, MAX, N100, MXX, {0:.6E}".format(
            mxx_max_min[0] * 1.0e3
        ),
        "mxx_ext, resu, EFGE_NOEU, 1, MIN, N3, MXX, {0:.6E}".format(
            mxx_max_min[1] * 1.0e3
        ),
        "myy_ext, resu, EFGE_NOEU, 1, MAX, N100, MYY, {0:.6E}".format(
            myy_max_min[0] * 1.0e3
        ),
        "myy_ext, resu, EFGE_NOEU, 1, MIN, N3, MYY, {0:.6E}".format(
            myy_max_min[1] * 1.0e3
        ),
        "mxy_ext, resu, EFGE_NOEU, 1, MAX, N3, MXY, {0:.6E}".format(
            mxy_max_min[0] * 1.0e3
        ),
        "mxy_ext, resu, EFGE_NOEU, 1, MIN, N4, MXY, {0:.6E}".format(
            mxy_max_min[1] * 1.0e3
        ),
        "#--------------------------------------------------------------------------------",
        "INTITULE, NOEUD, RESU, NOM_CHAM, NUME_ORDRE, INST, MXX, MYY, MXY",
        "mom_centro, N100, resu, EFGE_NOEU, 1, 1.00000E+00, {0:.6E}, {1:.6E}, {2:.6E}".format(
            mom_centro_knm[0] * 1.0e3,
            mom_centro_knm[1] * 1.0e3,
            mom_centro_knm[2] * 1.0e3,
        ),
        "mom_ap_i3, N3, resu, EFGE_NOEU, 1, 1.00000E+00, {0:.6E}, {1:.6E}, {2:.6E}".format(
            mom_i3_knm[0] * 1.0e3,
            mom_i3_knm[1] * 1.0e3,
            mom_i3_knm[2] * 1.0e3,
        ),
    ])
    return "\n".join(lineas) + "\n"


def _csv_sintetico_perfil(unilateral: bool) -> str:
    """Genera un perfil MACR_LIGN_COUPE sintético a lo largo de la diagonal obtusa."""
    ref = calcular_referencias()
    l_diag = ref.l_diag_obtusa_m
    x0, y0 = 6.693247, 7.5
    x1, y1 = 17.697749, 2.5
    m_centro = 515.0 if unilateral else 495.0
    m_borde = -410.0 if unilateral else -455.0
    etiqueta = "diag_obtusa_unil" if unilateral else "diag_obtusa_lin"
    lineas = [
        "#--------------------------------------------------------------------------------",
        "INTITULE, ABSC_CURV, COOR_X, COOR_Y, MXX, MYY, MXY, QX, QY",
    ]
    n_pts = 41
    for i in range(n_pts):
        xi = float(i) / (n_pts - 1)
        s = xi * l_diag
        x = x0 + xi * (x1 - x0)
        y = y0 + xi * (y1 - y0)
        forma = 4.0 * xi * (1.0 - xi)
        mxx = (m_borde + (m_centro - m_borde) * forma) * 1.0e3
        myy = (0.35 * m_borde + (0.45 * m_centro - 0.35 * m_borde) * forma) * 1.0e3
        mxy = (-260.0 * (1.0 - 0.6 * forma)) * 1.0e3
        qx = (520.0 * (1.0 - 2.0 * xi)) * 1.0e3
        qy = (-230.0 * (1.0 - 2.0 * xi)) * 1.0e3
        lineas.append(
            "{0}, {1:.6E}, {2:.6E}, {3:.6E}, {4:.6E}, {5:.6E}, {6:.6E}, {7:.6E}, {8:.6E}".format(
                etiqueta, s, x, y, mxx, myy, mxy, qx, qy
            )
        )
    return "\n".join(lineas) + "\n"


def generar_csvs_demo(carpeta: Path) -> Dict[str, Path]:
    """Escribe un juego coherente de CSV sintéticos (equilibrio exacto 4950.6 kN)."""
    # Reacciones coherentes con el estudio Q8 Kirchhoff de la losa 16x10 m, 40 deg
    reac_punt = {
        "i1": 714.5, "i2": -218.4, "i3": 1979.2,
        "d1": 1979.2, "d2": -218.4, "d3": 714.5,
    }
    reac_cap = {
        "i1": 765.0, "i2": -315.0, "i3": 2025.3,
        "d1": 2025.3, "d2": -315.0, "d3": 765.0,
    }
    reac_unil = {
        "i1": 620.8, "i2": 0.0, "i3": 1854.5,
        "d1": 1854.5, "d2": 0.0, "d3": 620.8,
    }
    dz_cero = {k: 0.0 for k in CLAVES_APOYOS}
    dz_unil = {
        "i1": 0.0, "i2": 0.452, "i3": 0.0,
        "d1": 0.0, "d2": 0.452, "d3": 0.0,
    }

    rutas = {
        "gruesa": carpeta / "demo_puntual_gruesa.csv",
        "fina": carpeta / "demo_puntual_fina.csv",
        "capitel": carpeta / "demo_capitel_lineal.csv",
        "unilateral": carpeta / "demo_unilateral.csv",
        "perfil_capitel": carpeta / "demo_perfil_capitel.csv",
        "perfil_unilateral": carpeta / "demo_perfil_unilateral.csv",
    }
    rutas["gruesa"].write_text(
        _csv_sintetico_etapa(
            reac_punt, -15.05, dz_cero,
            (520.0, -780.0), (240.0, -710.0), (310.0, -390.0),
            (490.0, 210.0, -245.0), (-780.0, -710.0, -340.0),
        ),
        encoding="utf-8",
    )
    rutas["fina"].write_text(
        _csv_sintetico_etapa(
            reac_punt, -15.02, dz_cero,
            (522.0, -1420.0), (242.0, -1350.0), (420.0, -560.0),
            (492.0, 212.0, -248.0), (-1420.0, -1350.0, -490.0),
        ),
        encoding="utf-8",
    )
    rutas["capitel"].write_text(
        _csv_sintetico_etapa(
            reac_cap, -14.10, dz_cero,
            (505.0, -465.0), (228.0, -430.0), (295.0, -355.0),
            (495.0, 215.0, -250.0), (-15.0, -12.0, -8.0),
        ),
        encoding="utf-8",
    )
    rutas["unilateral"].write_text(
        _csv_sintetico_etapa(
            reac_unil, -14.35, dz_unil,
            (525.0, -425.0), (235.0, -395.0), (285.0, -330.0),
            (515.0, 222.0, -240.0), (-14.0, -11.0, -7.0),
        ),
        encoding="utf-8",
    )
    rutas["perfil_capitel"].write_text(_csv_sintetico_perfil(False), encoding="utf-8")
    rutas["perfil_unilateral"].write_text(_csv_sintetico_perfil(True), encoding="utf-8")
    return rutas


# ---------------------------------------------------------------------------
# Informe comparativo en texto plano
# ---------------------------------------------------------------------------
def formatear_informe(
    ref: ReferenciasAnaliticas,
    etapas: Sequence[ResultadoEtapa],
    perfiles: Sequence[ResultadoPerfilDiagonal],
    es_demo: bool = False,
) -> str:
    """Construye el informe comparativo completo de las etapas disponibles."""
    lineas: List[str] = []
    lineas.append("=" * 78)
    lineas.append(
        "PRÁCTICA 9 · LOSA DE PUENTE ESVIADO SOBRE PILARES (PLACAS DKT)"
    )
    if es_demo:
        lineas.append("[MODO --demo: tablas sintéticas para verificación del flujo]")
    lineas.append("=" * 78)

    lineas.append("\n1. CÁLCULO MANUAL DE REFERENCIA ('NÚMERO GORDO')")
    lineas.append("-" * 78)
    lineas.append(
        "  Tablero: L = {0:.2f} m, W = {1:.2f} m, alpha = {2:.1f} deg, h = {3:.2f} m".format(
            L_VANO, W_ANCHO, ALPHA_DEG, H_LOSA
        )
    )
    lineas.append(
        "  Área = {0:.2f} m2 | Desfase esviaje W*tan(alpha) = {1:.4f} m".format(
            ref.area_m2, ref.dx_esviaje_m
        )
    )
    lineas.append(
        "  Cargas: g_losa = {0:.3f} kN/m2 + q = {1:.3f} kN/m2 -> p = {2:.3f} kN/m2".format(
            ref.g_propio_kn_m2, ref.q_trafico_kn_m2, ref.p_total_kn_m2
        )
    )
    lineas.append(
        "  Carga vertical total Q_tot = {0:.2f} kN | Reacción media R_med = {1:.2f} kN".format(
            ref.q_total_kn, ref.reaccion_media_kn
        )
    )
    lineas.append(
        "  Rigidez de placa D = E*h^3/(12*(1-nu^2)) = {0:.2f} MN*m".format(
            ref.rigidez_d_mnm
        )
    )
    lineas.append(
        "  Banda ortogonal equivalente (L = 16.0 m):   M0 = {0:.2f} kN*m/m, w0 = {1:.2f} mm".format(
            ref.m0_orto_knm_m, ref.w0_orto_mm
        )
    )
    lineas.append(
        "  Banda entre ejes de apoyo (L_ap = 15.2 m):  M0 = {0:.2f} kN*m/m, w0 = {1:.2f} mm".format(
            ref.m0_apoyos_knm_m, ref.w0_apoyos_mm
        )
    )
    lineas.append(
        "  Banda perpendicular esviada (L_p = {0:.2f} m): M0 = {1:.2f} kN*m/m, w0 = {2:.2f} mm".format(
            ref.l_perp_m, ref.m0_perp_knm_m, ref.w0_perp_mm
        )
    )
    lineas.append(
        "  Diagonales entre apoyos: obtusa = {0:.3f} m vs aguda = {1:.3f} m".format(
            ref.l_diag_obtusa_m, ref.l_diag_aguda_m
        )
    )

    if etapas:
        lineas.append("\n2. EQUILIBRIO VERTICAL Y REACCIONES EN LOS 6 APOYOS [kN]")
        lineas.append("-" * 78)
        lineas.append(
            "{0:<18s} {1:>8s} {2:>8s} {3:>8s} {4:>8s} {5:>8s} {6:>8s} {7:>9s} {8:>7s}".format(
                "Etapa", "ap_i1", "ap_i2", "ap_i3", "ap_d1", "ap_d2", "ap_d3", "Suma", "Err %"
            )
        )
        for et in etapas:
            suma = et.suma_reacciones_kn
            err_pct = (suma - ref.q_total_kn) / ref.q_total_kn * 100.0
            lineas.append(
                "{0:<18s} {1:+8.1f} {2:+8.1f} {3:+8.1f} {4:+8.1f} {5:+8.1f} {6:+8.1f} {7:9.1f} {8:+6.2f}%".format(
                    et.etiqueta,
                    et.reacciones_kn["i1"],
                    et.reacciones_kn["i2"],
                    et.reacciones_kn["i3"],
                    et.reacciones_kn["d1"],
                    et.reacciones_kn["d2"],
                    et.reacciones_kn["d3"],
                    suma,
                    err_pct,
                )
            )

        lineas.append("\n3. FLECHA, LEVANTAMIENTOS Y PICOS DE MOMENTO")
        lineas.append("-" * 78)
        lineas.append(
            "{0:<18s} {1:>9s} {2:>9s} {3:>10s} {4:>10s} {5:>10s} {6:>10s}".format(
                "Etapa", "w_cen[mm]", "u_max[mm]", "Mxx_min", "Myy_min", "Mxx_max", "Pico |M|"
            )
        )
        for et in etapas:
            u_max = max(et.dz_apoyos_mm.values())
            lineas.append(
                "{0:<18s} {1:+9.3f} {2:+9.3f} {3:+10.1f} {4:+10.1f} {5:+10.1f} {6:10.1f}".format(
                    et.etiqueta,
                    et.dz_centro_mm,
                    u_max,
                    et.mxx_min_knm_m,
                    et.myy_min_knm_m,
                    et.mxx_max_knm_m,
                    et.pico_momento_abs_knm_m,
                )
            )

        lineas.append("\n4. DIAGNÓSTICOS DE INGENIERÍA")
        lineas.append("-" * 78)
        por_etiqueta = {et.etiqueta: et for et in etapas}
        if "Puntual gruesa" in por_etiqueta and "Puntual fina" in por_etiqueta:
            eg = por_etiqueta["Puntual gruesa"]
            ef = por_etiqueta["Puntual fina"]
            razon = ef.pico_momento_abs_knm_m / max(eg.pico_momento_abs_knm_m, 1.0e-9)
            lineas.append(
                "  Singularidad puntual: |M|_pico crece de {0:.1f} a {1:.1f} kN*m/m "
                "(factor {2:.2f}x al refinar malla).".format(
                    eg.pico_momento_abs_knm_m, ef.pico_momento_abs_knm_m, razon
                )
            )
        if "Puntual fina" in por_etiqueta and "Capitel rígido" in por_etiqueta:
            ef = por_etiqueta["Puntual fina"]
            ec = por_etiqueta["Capitel rígido"]
            red_pct = (
                (ef.pico_momento_abs_knm_m - ec.pico_momento_abs_knm_m)
                / max(ef.pico_momento_abs_knm_m, 1.0e-9)
                * 100.0
            )
            lineas.append(
                "  Capitel rígido LIAISON_SOLIDE: |M|_pico pasa de {0:.1f} a {1:.1f} "
                "kN*m/m ({2:+.1f} %); {3}.".format(
                    ef.pico_momento_abs_knm_m, ec.pico_momento_abs_knm_m, -red_pct,
                    "la singularidad se traslada a las esquinas del parche rígido"
                    if red_pct < 0.0 else "el parche reduce el pico",
                )
            )
        if "Capitel elástico" in por_etiqueta:
            ee = por_etiqueta["Capitel elástico"]
            for ref_et in ("Puntual fina", "Capitel rígido"):
                if ref_et in por_etiqueta:
                    eb = por_etiqueta[ref_et]
                    var_pct = (
                        (ee.pico_momento_abs_knm_m - eb.pico_momento_abs_knm_m)
                        / max(eb.pico_momento_abs_knm_m, 1.0e-9)
                        * 100.0
                    )
                    lineas.append(
                        "  Capitel elástico (muelles DIS_T de la pila): |M|_pico "
                        "{0:.1f} kN*m/m frente a {1:.1f} en {2} ({3:+.1f} %).".format(
                            ee.pico_momento_abs_knm_m, eb.pico_momento_abs_knm_m,
                            ref_et.lower(), var_pct,
                        )
                    )
        for et in etapas:
            if et.apoyos_negativos:
                lineas.append(
                    "  [{0}] Reacciones negativas detectadas en: {1}".format(
                        et.etiqueta, ", ".join(et.apoyos_negativos)
                    )
                )
            elif et.apoyos_levantados:
                max_u = max(et.dz_apoyos_mm.values())
                lineas.append(
                    "  [{0}] Sin tracciones en apoyos; despegue real DZ > 0 en {1} "
                    "(u_max = {2:+.3f} mm).".format(
                        et.etiqueta, ", ".join(et.apoyos_levantados), max_u
                    )
                )

    if perfiles:
        lineas.append("\n5. PERFILES EN LA DIAGONAL OBTUSA (ap_i3 -> ap_d1)")
        lineas.append("-" * 78)
        for pf in perfiles:
            lineas.append(
                "  {0:<22s} ({1:2d} pts, L={2:.2f} m): "
                "Mxx_cen={3:+.1f}, Mxx_min={4:+.1f}, |Mxy|_max={5:.1f} kN*m/m".format(
                    pf.etiqueta,
                    pf.n_puntos,
                    pf.longitud_m,
                    pf.mxx_centro_knm_m,
                    pf.mxx_min_knm_m,
                    pf.mxy_abs_max_knm_m,
                )
            )

    lineas.append("=" * 78)
    return "\n".join(lineas)


def _auto_verificar_demo(ref: ReferenciasAnaliticas, etapas: Sequence[ResultadoEtapa]) -> None:
    """Comprueba las cifras analíticas y propiedades físicas clave en --demo."""
    comprobaciones = (
        ("Q_tot", ref.q_total_kn, 4950.60),
        ("R_med", ref.reaccion_media_kn, 825.10),
        ("D_MNm", ref.rigidez_d_mnm, 762.8472),
        ("M0_orto", ref.m0_orto_knm_m, 990.12),
        ("w0_orto", ref.w0_orto_mm, 34.6114),
        ("L_perp", ref.l_perp_m, 12.2567),
    )
    for nombre, obtenido, esperado in comprobaciones:
        if abs(obtenido - esperado) > abs(esperado) * TOL_REL_AUTO:
            raise PostprocesoError(
                "Auto-verificación fallida en {0}: {1} != {2}".format(
                    nombre, obtenido, esperado
                )
            )
    por_et = {et.etiqueta: et for et in etapas}
    if not por_et["Capitel rígido"].apoyos_negativos:
        raise PostprocesoError("En demo lineal deben detectarse reacciones negativas.")
    if por_et["Unilateral"].apoyos_negativos:
        raise PostprocesoError("En demo unilateral no puede haber reacciones negativas.")
    if not por_et["Unilateral"].apoyos_levantados:
        raise PostprocesoError("En demo unilateral debe registrarse despegue DZ > 0.")


def _parse_args(argv: Sequence[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Postproceso y contraste analítico de la Práctica 9 (losa esviada)."
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        help="Ejecuta el flujo completo con tablas sintéticas compatibles con Code_Aster.",
    )
    parser.add_argument("--gruesa", help="CSV UNITE=26 de losa_puntual_gruesa.comm")
    parser.add_argument("--fina", help="CSV UNITE=26 de losa_puntual_fina.comm")
    parser.add_argument("--capitel", help="CSV UNITE=26 de losa_capitel_lineal.comm")
    parser.add_argument(
        "--capitel-elastico", help="CSV UNITE=26 de losa_capitel_elastico.comm"
    )
    parser.add_argument("--unilateral", help="CSV UNITE=26 de losa_unilateral.comm")
    parser.add_argument(
        "--perfil-capitel", help="CSV UNITE=27 (diagonal obtusa) de capitel lineal"
    )
    parser.add_argument(
        "--perfil-capitel-elastico",
        help="CSV UNITE=27 (diagonal obtusa) de capitel elástico",
    )
    parser.add_argument(
        "--perfil-unilateral", help="CSV UNITE=27 (diagonal obtusa) de unilateral"
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    try:
        args = _parse_args(sys.argv[1:] if argv is None else argv)
        ref = calcular_referencias()

        if args.demo:
            with tempfile.TemporaryDirectory() as tmpdir:
                rutas = generar_csvs_demo(Path(tmpdir))
                etapas = [
                    leer_resultado_etapa(str(rutas["gruesa"]), "Puntual gruesa"),
                    leer_resultado_etapa(str(rutas["fina"]), "Puntual fina"),
                    leer_resultado_etapa(str(rutas["capitel"]), "Capitel rígido"),
                    leer_resultado_etapa(str(rutas["unilateral"]), "Unilateral"),
                ]
                perfiles = [
                    leer_perfil_diagonal(str(rutas["perfil_capitel"]), "Capitel rígido"),
                    leer_perfil_diagonal(str(rutas["perfil_unilateral"]), "Unilateral"),
                ]
                _auto_verificar_demo(ref, etapas)
                print(formatear_informe(ref, etapas, perfiles, es_demo=True))
                print("Auto-verificación --demo: 6/6 magnitudes analíticas y flujo OK.")
                return 0

        etapas = []
        perfiles = []
        if args.gruesa:
            etapas.append(leer_resultado_etapa(args.gruesa, "Puntual gruesa"))
        if args.fina:
            etapas.append(leer_resultado_etapa(args.fina, "Puntual fina"))
        if args.capitel:
            etapas.append(leer_resultado_etapa(args.capitel, "Capitel rígido"))
        if args.capitel_elastico:
            etapas.append(
                leer_resultado_etapa(args.capitel_elastico, "Capitel elástico")
            )
        if args.unilateral:
            etapas.append(leer_resultado_etapa(args.unilateral, "Unilateral"))
        if args.perfil_capitel:
            perfiles.append(
                leer_perfil_diagonal(args.perfil_capitel, "Capitel rígido")
            )
        if args.perfil_capitel_elastico:
            perfiles.append(
                leer_perfil_diagonal(args.perfil_capitel_elastico, "Capitel elástico")
            )
        if args.perfil_unilateral:
            perfiles.append(
                leer_perfil_diagonal(args.perfil_unilateral, "Unilateral")
            )

        if not etapas and not perfiles:
            raise PostprocesoError(
                "Indique --demo o al menos un fichero CSV (--gruesa, --fina, "
                "--capitel, --capitel-elastico, --unilateral, --perfil-capitel, "
                "--perfil-capitel-elastico, --perfil-unilateral)."
            )

        print(formatear_informe(ref, etapas, perfiles, es_demo=False))
        return 0

    except PostprocesoError as exc:
        sys.stderr.write("Error: {0}\n".format(exc))
        return 2


if __name__ == "__main__":
    sys.exit(main())
