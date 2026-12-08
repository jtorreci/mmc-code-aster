#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Postproceso y contraste analítico-numérico de la Práctica 12.

Placa de anclaje metálica S275 con muñón de pilar sobre pedestal de hormigón
C30/37 en semimodelo 3D simétrico (z en [0.0, 0.40] m) con contacto unilateral
3D de Coulomb (mu = 0.40), pernos 1D BARRE M24 clase 8.8 y plasticidad
VMIS_ISOT_LINE en chapa y pernos.

Funcionalidades (Python 3 puro, librería estándar sin dependencias externas):
1. Cálculo analítico de referencia ("número gordo"):
   - Solución monolítica de Navier (sin despegue): tensiones extremas y
     diagnóstico de tracción irreal en el hormigón.
   - Equilibrio clásico de placa fisurada/despegada con bloque comprimido
     triangular (compatibilidad elástica acero-hormigón) y bloque rectangular
     plástico (EC3 a f_cd = 20 MPa): fibra neutra x_na, longitud comprimida c,
     pico de compresión sigma_c,max, tracción nominal por perno T_nom y margen
     frente a deslizamiento por fricción de Coulomb (mu * C / V_x).
   - Evaluación tanto para el momento en cabeza de pilar (M_z = 120 kN*m) como
     para el momento exacto en el plano de apoyo y = 0 incluyendo el brazo del
     cortante horizontal (M_base = M_z + V_x * H_pilar_sup = 135 kN*m).
2. Lectura robusta de tablas CSV de Code_Aster v16.5 (FORMAT='TABLEAU',
   SEPARATEUR=',') con múltiples bloques, comentarios '#' y espacios.
3. Contraste tabular entre el cálculo manual y las tres etapas numéricas:
   - Etapa 1: unión monolítica lineal (anclaje_monolitico.comm).
   - Etapa 2: contacto unilateral 3D Coulomb + pernos elásticos.
   - Etapa 3: contacto unilateral 3D Coulomb + plasticidad VMIS_ISOT_LINE.
   Incluye comprobación de equilibrio global (R_y,ped - N_trac - N_comp = |N|/2),
   amplificación por efecto palanca (k_palanca = T_FE / T_nom) y análisis de
   los perfiles de tensiones en el hormigón y de despegue de la placa.

Uso:
    python3 postproceso_p12.py --demo
    python3 postproceso_p12.py \\
        --mono resultados_anclaje_monolitico.csv \\
        --perfil-mono perfil_apoyo_monolitico.csv \\
        --cont-el resultados_anclaje_contacto_elastico.csv \\
        --perfil-cont-el perfil_apoyo_contacto_elastico.csv \\
        --cont-pl resultados_anclaje_contacto_plastico.csv \\
        --perfil-cont-pl perfil_apoyo_contacto_plastico.csv

Códigos de salida: 0 en éxito; 2 en error de fichero o formato.
"""

import argparse
import csv
import math
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, NamedTuple, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Parámetros geométricos y físicos SI (contrato numérico P12)
# ---------------------------------------------------------------------------
B_PLACA = 0.50         # m (x en [-0.25, +0.25])
L_PLACA = 0.40         # m (placa completa, z en [-0.20, +0.20])
T_PLACA = 0.020        # m (20 mm)
B_PILAR = 0.20         # m (x en [-0.10, +0.10])
L_PILAR = 0.20         # m (pilar completo, z en [-0.10, +0.10])
H_CABEZA = 0.25        # m (cota de cabeza_pilar sobre el plano de contacto y = 0)
X_PERNO = 0.20         # m (distancia de los pernos al centro, x = +-0.20 m)
AREA_PERNO = 3.53e-4   # m2 (1 perno M24)
N_PERNOS_TRAC = 2      # 2 pernos en lado traccionado (1 en semimodelo)

E_HORM = 32.0e9        # Pa (C30/37)
NU_HORM = 0.20
F_CTM_HORM = 2.9e6     # Pa (tracción media C30/37)
F_CD_HORM = 20.0e6     # Pa (resistencia de cálculo a compresión C30/37)
E_ACERO = 210.0e9      # Pa
NU_ACERO = 0.30
SY_PLACA = 275.0e6     # Pa (S275)
ET_PLACA = 2.0e9       # Pa
SY_PERNO = 640.0e6     # Pa (clase 8.8)
ET_PERNO = 2.0e9       # Pa
MU_COULOMB = 0.40      # coeficiente de rozamiento acero-hormigón

N_COMP_TOTAL = 400.0e3 # N (compresión total |N| = 400 kN)
MZ_TOP_TOTAL = 120.0e3 # N*m (momento en cabeza de pilar)
VX_TOTAL = 60.0e3      # N (cortante horizontal total)
MZ_BASE_TOTAL = MZ_TOP_TOTAL + VX_TOTAL * H_CABEZA  # 135.0 kN*m en y = 0


class TablaError(Exception):
    """Error controlado al leer o interpretar una tabla CSV de Code_Aster."""


# ---------------------------------------------------------------------------
# Estructuras de datos (compatibles con Python 3.6+)
# ---------------------------------------------------------------------------
class ReferenciaAnalitica(NamedTuple):
    etiqueta: str
    n_comp_kn: float
    momento_knm: float
    vx_kn: float
    excentricidad_m: float
    limite_nucleo_m: float
    navier_comp_mpa: float
    navier_trac_mpa: float
    tri_c_m: float
    tri_x_na_m: float
    tri_sig_c_max_mpa: float
    tri_comp_kn: float
    tri_t_total_kn: float
    tri_t_perno_kn: float
    tri_sig_perno_mpa: float
    tri_fs_deslizamiento: float
    rect_y_c_m: float
    rect_x_na_m: float
    rect_comp_kn: float
    rect_t_total_kn: float
    rect_t_perno_kn: float
    sig_flex_placa_trac_mpa: float


class ResumenEtapaFE(NamedTuple):
    nombre: str
    siyy_ped_min_mpa: float
    siyy_ped_max_mpa: float
    vmis_ped_max_mpa: float
    vmis_placa_max_mpa: float
    v1_placa_max: Optional[float]
    axil_perno_trac_kn: Optional[float]
    axil_perno_comp_kn: Optional[float]
    v1_perno_trac: Optional[float]
    reac_base_x_kn: Optional[float]
    reac_base_y_kn: Optional[float]
    dy_borde_trac_mm: float
    dy_borde_comp_mm: float
    dx_cabeza_mm: float
    dy_cabeza_mm: float


class ResumenPerfilApoyo(NamedTuple):
    n_puntos: int
    siyy_min_mpa: float
    siyy_max_mpa: float
    tiene_traccion_irreal: bool
    x_na_m: Optional[float]
    ancho_comprimido_m: float
    fuerza_comp_por_metro_kn_m: float


# ---------------------------------------------------------------------------
# Cálculos analíticos exactos ("número gordo")
# ---------------------------------------------------------------------------
def calcular_referencia_analitica(
    momento_nm: float,
    etiqueta: str = "Plano de contacto y = 0",
    n_comp_n: float = N_COMP_TOTAL,
    vx_n: float = VX_TOTAL,
) -> ReferenciaAnalitica:
    """Calcula las soluciones analíticas de Navier, bloque triangular y rectangular."""
    e_m = momento_nm / n_comp_n
    b_sexto = B_PLACA / 6.0

    # 1. Navier monolítico (sección íntegra sin despegue)
    area_p = B_PLACA * L_PLACA
    w_p = L_PLACA * (B_PLACA ** 2) / 6.0
    sig_nav_comp = -n_comp_n / area_p - momento_nm / w_p
    sig_nav_trac = -n_comp_n / area_p + momento_nm / w_p

    # 2. Equilibrio de sección fisurada con bloque comprimido triangular elástico
    #    Compatibilidad de deformaciones planas con razón modular n = E_s / E_c
    #    y brazo d = B_p/2 + x_perno desde el borde comprimido x = +B_p/2.
    n_mod = E_ACERO / E_HORM
    d_util = 0.5 * B_PLACA + X_PERNO
    as_trac = N_PERNOS_TRAC * AREA_PERNO

    def _residuo_excentricidad(c_len: float) -> float:
        c1 = 0.5 * L_PLACA * c_len
        t1 = as_trac * n_mod * (d_util - c_len) / c_len
        n1 = c1 - t1
        if n1 <= 0.0:
            return 1.0e9
        m1 = c1 * (0.5 * B_PLACA - c_len / 3.0) + t1 * X_PERNO
        return (m1 / n1) - e_m

    lo = 1.0e-4
    hi = B_PLACA - 1.0e-6
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if _residuo_excentricidad(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    c_tri = 0.5 * (lo + hi)
    c1_val = 0.5 * L_PLACA * c_tri
    t1_val = as_trac * n_mod * (d_util - c_tri) / c_tri
    sig_c_max = n_comp_n / (c1_val - t1_val)
    c_comp = c1_val * sig_c_max
    t_total = t1_val * sig_c_max
    t_perno = t_total / float(N_PERNOS_TRAC)
    sig_perno = t_perno / AREA_PERNO
    x_na_tri = 0.5 * B_PLACA - c_tri
    fs_desl = (MU_COULOMB * c_comp) / vx_n

    # 3. Bloque rectangular simplificado (tipo EC3) a tensión uniforme f_cd
    #    C = f_cd * L_p * y_c ; C*(d - y_c/2) = M + |N|*x_perno
    rhs = (momento_nm + n_comp_n * X_PERNO) / (F_CD_HORM * L_PLACA)
    disc = max(0.0, d_util ** 2 - 2.0 * rhs)
    y_rect = d_util - math.sqrt(disc)
    c_rect = F_CD_HORM * L_PLACA * y_rect
    t_rect_tot = max(0.0, c_rect - n_comp_n)
    t_rect_perno = t_rect_tot / float(N_PERNOS_TRAC)
    x_na_rect = 0.5 * B_PLACA - y_rect

    # 4. Estimación de flexión en voladizo de la chapa en el ala traccionada
    #    (brazo a = x_perno - B_pilar/2 = 0.10 m, ancho eficaz b_eff = 0.20 m)
    brazo_palanca = X_PERNO - 0.5 * B_PILAR
    b_eff = 0.20
    m_chapa_trac = t_total * brazo_palanca
    sig_flex_trac = 6.0 * m_chapa_trac / (b_eff * (T_PLACA ** 2))

    return ReferenciaAnalitica(
        etiqueta=etiqueta,
        n_comp_kn=n_comp_n / 1.0e3,
        momento_knm=momento_nm / 1.0e3,
        vx_kn=vx_n / 1.0e3,
        excentricidad_m=e_m,
        limite_nucleo_m=b_sexto,
        navier_comp_mpa=sig_nav_comp / 1.0e6,
        navier_trac_mpa=sig_nav_trac / 1.0e6,
        tri_c_m=c_tri,
        tri_x_na_m=x_na_tri,
        tri_sig_c_max_mpa=sig_c_max / 1.0e6,
        tri_comp_kn=c_comp / 1.0e3,
        tri_t_total_kn=t_total / 1.0e3,
        tri_t_perno_kn=t_perno / 1.0e3,
        tri_sig_perno_mpa=sig_perno / 1.0e6,
        tri_fs_deslizamiento=fs_desl,
        rect_y_c_m=y_rect,
        rect_x_na_m=x_na_rect,
        rect_comp_kn=c_rect / 1.0e3,
        rect_t_total_kn=t_rect_tot / 1.0e3,
        rect_t_perno_kn=t_rect_perno / 1.0e3,
        sig_flex_placa_trac_mpa=sig_flex_trac / 1.0e6,
    )


def calcular_referencias_p12() -> Dict[str, ReferenciaAnalitica]:
    """Devuelve las referencias analíticas en cabeza de pilar (120 kN*m) y base (135 kN*m)."""
    return {
        "cabeza": calcular_referencia_analitica(
            MZ_TOP_TOTAL, etiqueta="Momento en cabeza_pilar (M_z = 120 kN*m)"
        ),
        "base": calcular_referencia_analitica(
            MZ_BASE_TOTAL, etiqueta="Momento en interfaz y = 0 (M_base = 135 kN*m)"
        ),
    }


# ---------------------------------------------------------------------------
# Lector tolerante de tablas CSV de Code_Aster (FORMAT='TABLEAU', SEPARATEUR=',')
# ---------------------------------------------------------------------------
def leer_bloques_csv_aster(ruta: Path) -> List[Tuple[List[str], List[Dict[str, str]]]]:
    """Lee un fichero CSV multibloque exportado por IMPR_TABLE de Code_Aster.

    Ignora líneas de comentario que comienzan por '#' y líneas vacías, recorta
    espacios alrededor de cada campo separado por comas y separa cada bloque
    cuando aparece una nueva cabecera (empezando por 'INTITULE').
    """
    if not ruta.exists():
        raise TablaError("No existe el fichero CSV: {}".format(ruta))
    try:
        texto = ruta.read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        raise TablaError("Error leyendo {}: {}".format(ruta, exc))

    bloques = []  # type: List[Tuple[List[str], List[Dict[str, str]]]]
    cabecera_actual = None  # type: Optional[List[str]]
    filas_actuales = []  # type: List[Dict[str, str]]

    for raw_line in texto.splitlines():
        linea = raw_line.strip()
        if not linea or linea.startswith("#"):
            continue
        lector = csv.reader([linea])
        celdas = [c.strip() for c in next(lector)]
        if not celdas:
            continue
        if celdas[0] == "INTITULE":
            if cabecera_actual is not None and filas_actuales:
                bloques.append((cabecera_actual, filas_actuales))
            cabecera_actual = celdas
            filas_actuales = []
            continue
        if cabecera_actual is None:
            raise TablaError(
                "Se encontraron datos antes de la cabecera INTITULE en {}".format(ruta)
            )
        if len(celdas) < len(cabecera_actual):
            continue
        fila = {}
        for col, val in zip(cabecera_actual, celdas):
            fila[col] = val
        filas_actuales.append(fila)

    if cabecera_actual is not None and filas_actuales:
        bloques.append((cabecera_actual, filas_actuales))

    if not bloques:
        raise TablaError("El fichero CSV no contiene ninguna tabla válida: {}".format(ruta))
    return bloques


def _a_float(valor: str, contexto: str) -> float:
    try:
        return float(valor)
    except ValueError:
        raise TablaError("Valor numérico inválido '{}' en {}".format(valor, contexto))


def _clave_ultimo_instante(fila: Dict[str, str]) -> Tuple[float, int]:
    inst = float(fila["INST"]) if "INST" in fila and fila["INST"] else 0.0
    orden = int(float(fila["NUME_ORDRE"])) if "NUME_ORDRE" in fila and fila["NUME_ORDRE"] else 0
    return (inst, orden)


def parsear_resumen_etapa(ruta: Path, nombre: str) -> ResumenEtapaFE:
    """Extrae los resultados del último instante de un fichero UNITE=26."""
    bloques = leer_bloques_csv_aster(ruta)

    # Indexar extremos por (INTITULE, tipo_extremo) quedándonos con el último paso
    extremos = {}  # type: Dict[Tuple[str, str], Tuple[Tuple[float, int], float]]
    extracciones = {}  # type: Dict[str, Tuple[Tuple[float, int], Dict[str, str]]]

    for cabecera, filas in bloques:
        es_extrema = "EXTREMA" in cabecera and "VALE" in cabecera
        for fila in filas:
            intit = fila.get("INTITULE", "").strip()
            clave_t = _clave_ultimo_instante(fila)
            if es_extrema:
                tipo_raw = fila.get("EXTREMA", "").strip().upper()
                if tipo_raw in ("MAX", "MAXI"):
                    tipo = "MAX"
                elif tipo_raw in ("MIN", "MINI"):
                    tipo = "MIN"
                else:
                    continue
                val = _a_float(fila["VALE"], "{} ({} {})".format(ruta.name, intit, tipo))
                prev = extremos.get((intit, tipo))
                if prev is None or clave_t >= prev[0]:
                    extremos[(intit, tipo)] = (clave_t, val)
            else:
                prev_ex = extracciones.get(intit)
                if prev_ex is None or clave_t >= prev_ex[0]:
                    extracciones[intit] = (clave_t, fila)

    def _req_ext(intit: str, tipo: str) -> float:
        dato = extremos.get((intit, tipo))
        if dato is None:
            raise TablaError(
                "Falta el extremo ({}, {}) en {}".format(intit, tipo, ruta)
            )
        return dato[1]

    def _opt_ext(intit: str, tipo: str) -> Optional[float]:
        dato = extremos.get((intit, tipo))
        return None if dato is None else dato[1]

    def _req_depl(intit: str, comp: str) -> float:
        dato = extracciones.get(intit)
        if dato is None or comp not in dato[1]:
            raise TablaError(
                "Falta la extracción ({}, {}) en {}".format(intit, comp, ruta)
            )
        return _a_float(dato[1][comp], "{} ({} {})".format(ruta.name, intit, comp))

    reac_dato = extracciones.get("reac_base")
    reac_x_kn = None  # type: Optional[float]
    reac_y_kn = None  # type: Optional[float]
    if reac_dato is not None:
        fila_r = reac_dato[1]
        if "DX" in fila_r and "DY" in fila_r:
            reac_x_kn = _a_float(fila_r["DX"], "reac_base DX") / 1.0e3
            reac_y_kn = _a_float(fila_r["DY"], "reac_base DY") / 1.0e3

    axil_trac = _opt_ext("axil_perno_trac", "MAX")
    axil_comp = _opt_ext("axil_perno_comp", "MIN")

    return ResumenEtapaFE(
        nombre=nombre,
        siyy_ped_min_mpa=_req_ext("siyy_pedestal", "MIN") / 1.0e6,
        siyy_ped_max_mpa=_req_ext("siyy_pedestal", "MAX") / 1.0e6,
        vmis_ped_max_mpa=_req_ext("vmis_pedestal", "MAX") / 1.0e6,
        vmis_placa_max_mpa=_req_ext("vmis_placa", "MAX") / 1.0e6,
        v1_placa_max=_opt_ext("v1_placa", "MAX"),
        axil_perno_trac_kn=None if axil_trac is None else axil_trac / 1.0e3,
        axil_perno_comp_kn=None if axil_comp is None else axil_comp / 1.0e3,
        v1_perno_trac=_opt_ext("v1_perno_trac", "MAX"),
        reac_base_x_kn=reac_x_kn,
        reac_base_y_kn=reac_y_kn,
        dy_borde_trac_mm=_req_depl("borde_trac", "DY") * 1.0e3,
        dy_borde_comp_mm=_req_depl("borde_comp", "DY") * 1.0e3,
        dx_cabeza_mm=_req_depl("cabeza_centro", "DX") * 1.0e3,
        dy_cabeza_mm=_req_depl("cabeza_centro", "DY") * 1.0e3,
    )


def analizar_perfil_apoyo(ruta: Path) -> ResumenPerfilApoyo:
    """Analiza un perfil MACR_LIGN_COUPE de tensiones SIYY en el hormigón (UNITE=27)."""
    bloques = leer_bloques_csv_aster(ruta)
    puntos = []  # type: List[Tuple[float, float]]
    for cabecera, filas in bloques:
        if "COOR_X" in cabecera and "SIYY" in cabecera:
            for fila in filas:
                x_val = _a_float(fila["COOR_X"], "{} COOR_X".format(ruta.name))
                s_val = _a_float(fila["SIYY"], "{} SIYY".format(ruta.name))
                puntos.append((x_val, s_val))
            break

    if len(puntos) < 2:
        raise TablaError("Perfil de apoyo vacío o insuficiente en {}".format(ruta))

    puntos.sort(key=lambda par: par[0])
    xs = [p[0] for p in puntos]
    sigs = [p[1] for p in puntos]
    s_min = min(sigs)
    s_max = max(sigs)

    # Detección del punto de paso a compresión significativa (< -0.10 MPa)
    umbral_comp = -0.10e6
    x_na = None  # type: Optional[float]
    for i in range(len(puntos) - 1):
        x0, s0 = puntos[i]
        x1, s1 = puntos[i + 1]
        if s0 >= umbral_comp and s1 < umbral_comp:
            frac = (umbral_comp - s0) / (s1 - s0) if abs(s1 - s0) > 1.0e-12 else 0.0
            x_na = x0 + frac * (x1 - x0)
            break
    if x_na is None:
        if all(s < umbral_comp for s in sigs):
            x_na = xs[0]
        else:
            x_na = xs[-1]

    ancho_comp = max(0.0, xs[-1] - x_na)

    # Integral trapezoidal de la compresión -min(SIYY, 0) a lo largo de X [kN/m]
    comp_por_m = 0.0
    for i in range(len(puntos) - 1):
        dx = xs[i + 1] - xs[i]
        c0 = max(0.0, -sigs[i])
        c1 = max(0.0, -sigs[i + 1])
        comp_por_m += 0.5 * (c0 + c1) * dx

    return ResumenPerfilApoyo(
        n_puntos=len(puntos),
        siyy_min_mpa=s_min / 1.0e6,
        siyy_max_mpa=s_max / 1.0e6,
        tiene_traccion_irreal=(s_max > 0.50e6),
        x_na_m=x_na,
        ancho_comprimido_m=ancho_comp,
        fuerza_comp_por_metro_kn_m=comp_por_m / 1.0e3,
    )


def comprobar_equilibrio_semimodelo(etapa: ResumenEtapaFE) -> Dict[str, Optional[float]]:
    """Comprueba equilibrio vertical y horizontal del semimodelo (N/2=200 kN, Vx/2=30 kN)."""
    res = {
        "error_vertical_kn": None,
        "error_horizontal_kn": None,
        "fs_friccion_fe": None,
    }  # type: Dict[str, Optional[float]]
    if etapa.reac_base_y_kn is None:
        return res

    n_trac = etapa.axil_perno_trac_kn or 0.0
    n_comp = etapa.axil_perno_comp_kn or 0.0
    # Reacción ascendente del pedestal (R_y > 0) menos tracción de pernos (N > 0) = |N|/2
    suma_y = etapa.reac_base_y_kn - n_trac - n_comp
    res["error_vertical_kn"] = suma_y - (0.5 * N_COMP_TOTAL / 1.0e3)

    if etapa.reac_base_x_kn is not None:
        res["error_horizontal_kn"] = etapa.reac_base_x_kn + (0.5 * VX_TOTAL / 1.0e3)
        vx_semi_kn = 0.5 * VX_TOTAL / 1.0e3
        if vx_semi_kn > 0.0 and etapa.reac_base_y_kn > 0.0:
            res["fs_friccion_fe"] = (MU_COULOMB * etapa.reac_base_y_kn) / vx_semi_kn
    return res


def factor_efecto_palanca(t_perno_fe_kn: float, t_perno_nom_kn: float) -> float:
    """Relación k_palanca = T_FE / T_nom (> 1.0 indica amplificación por palanca)."""
    if t_perno_nom_kn <= 0.0:
        raise ValueError("La tracción nominal del perno debe ser estrictamente positiva.")
    return t_perno_fe_kn / t_perno_nom_kn


# ---------------------------------------------------------------------------
# Informe comparativo legible
# ---------------------------------------------------------------------------
def formatear_informe(
    refs: Dict[str, ReferenciaAnalitica],
    etapas: Sequence[ResumenEtapaFE],
    perfiles: Dict[str, ResumenPerfilApoyo],
) -> str:
    """Construye un informe textual claro contrastando teoría y etapas FE."""
    sep = "=" * 84
    sub = "-" * 84
    lineas = [
        sep,
        "  PRÁCTICA 12 — PLACA DE ANCLAJE METÁLICA SOBRE PEDESTAL 3D (CODE_ASTER v16.5)",
        sep,
        "  1. NÚMERO GORDO ANALÍTICO (columna completa: N=-400 kN, M_z=120 kN*m, V_x=60 kN)",
        sub,
    ]
    for clave in ("cabeza", "base"):
        r = refs[clave]
        lineas.extend([
            "  * {}:".format(r.etiqueta),
            "    - Excentricidad e = {:.4f} m  (> B_p/6 = {:.4f} m -> despegue inevitable)".format(
                r.excentricidad_m, r.limite_nucleo_m
            ),
            "    - Navier monolítico : sigma_min = {:+.2f} MPa (comp.) | sigma_max = {:+.2f} MPa (trac. > f_ctm = 2.9 MPa)".format(
                r.navier_comp_mpa, r.navier_trac_mpa
            ),
            "    - Bloque triangular : c = {:.4f} m (x_na = {:+.4f} m) | sigma_c,max = {:.2f} MPa".format(
                r.tri_c_m, r.tri_x_na_m, r.tri_sig_c_max_mpa
            ),
            "      C = {:.2f} kN | T_tot = {:.2f} kN | T_1perno,nom = {:.2f} kN (sigma_b = {:.1f} MPa)".format(
                r.tri_comp_kn, r.tri_t_total_kn, r.tri_t_perno_kn, r.tri_sig_perno_mpa
            ),
            "      Fricción Coulomb (mu={:.2f}): mu*C = {:.2f} kN vs V_x = {:.1f} kN -> FS = {:.2f}".format(
                MU_COULOMB, MU_COULOMB * r.tri_comp_kn, r.vx_kn, r.tri_fs_deslizamiento
            ),
            "    - Bloque rectangular (f_cd=20 MPa): y_c = {:.4f} m | C = {:.2f} kN | T_1perno = {:.2f} kN".format(
                r.rect_y_c_m, r.rect_comp_kn, r.rect_t_perno_kn
            ),
            "    - Flexión chapa ala traccionada (b_eff=0.20 m): sigma_flex ~ {:.1f} MPa (sigma_y = 275 MPa)".format(
                r.sig_flex_placa_trac_mpa
            ),
        ])

    ref_base = refs["base"]
    if etapas:
        lineas.extend([
            "",
            "  2. COMPARACIÓN DE ETAPAS EN CODE_ASTER (semimodelo z en [0, 0.40] m)",
            sub,
            "  {:<22s}{:>10s}{:>10s}{:>10s}{:>10s}{:>10s}{:>10s}".format(
                "Etapa", "SIYY_min", "SIYY_max", "VMIS_pla", "V1_pla", "T_perno", "DY_trac"
            ),
            "  {:<22s}{:>10s}{:>10s}{:>10s}{:>10s}{:>10s}{:>10s}".format(
                "", "[MPa]", "[MPa]", "[MPa]", "[-]", "[kN]", "[mm]"
            ),
            sub,
        ])
        for et in etapas:
            s_v1 = "{:>10s}".format("—") if et.v1_placa_max is None else "{:10.5f}".format(et.v1_placa_max)
            s_tp = "{:>10s}".format("—") if et.axil_perno_trac_kn is None else "{:10.2f}".format(et.axil_perno_trac_kn)
            lineas.append(
                "  {:<22s}{:10.2f}{:+10.2f}{:10.2f}{}{}{:+10.3f}".format(
                    et.nombre,
                    et.siyy_ped_min_mpa,
                    et.siyy_ped_max_mpa,
                    et.vmis_placa_max_mpa,
                    s_v1,
                    s_tp,
                    et.dy_borde_trac_mm,
                )
            )

        lineas.extend(["", "  3. EQUILIBRIO GLOBAL Y EFECTO PALANCA (PRYING ACTION)", sub])
        for et in etapas:
            eq = comprobar_equilibrio_semimodelo(et)
            detalles = []  # type: List[str]
            if eq["error_vertical_kn"] is not None:
                detalles.append(
                    "R_y,ped = {:.2f} kN | err_Y = {:+.3f} kN | err_X = {:+.3f} kN".format(
                        et.reac_base_y_kn or 0.0,
                        eq["error_vertical_kn"],
                        eq["error_horizontal_kn"] or 0.0,
                    )
                )
            if et.axil_perno_trac_kn is not None:
                k_pal = factor_efecto_palanca(et.axil_perno_trac_kn, ref_base.tri_t_perno_kn)
                detalles.append(
                    "T_FE = {:.2f} kN vs T_nom(M_base) = {:.2f} kN -> k_palanca = {:.3f}".format(
                        et.axil_perno_trac_kn, ref_base.tri_t_perno_kn, k_pal
                    )
                )
            if eq["fs_friccion_fe"] is not None:
                detalles.append("FS_desl = {:.2f}".format(eq["fs_friccion_fe"]))
            lineas.append("  * {}: {}".format(et.nombre, " | ".join(detalles)))

    if perfiles:
        lineas.extend(["", "  4. PERFILES DE TENSIÓN EN HORMIGÓN (y = -0.01 m, z = 0)", sub])
        for etiqueta, perf in perfiles.items():
            diag = "TRACCIÓN IRREAL" if perf.tiene_traccion_irreal else "sin tracción (contacto unilateral)"
            lineas.append(
                "  * {:<18s}: SIYY en [{:+.2f}, {:+.2f}] MPa | x_na = {:+.3f} m | "
                "c_FE = {:.3f} m | {}".format(
                    etiqueta,
                    perf.siyy_min_mpa,
                    perf.siyy_max_mpa,
                    perf.x_na_m if perf.x_na_m is not None else 0.0,
                    perf.ancho_comprimido_m,
                    diag,
                )
            )
    lineas.append(sep)
    return "\n".join(lineas)


# ---------------------------------------------------------------------------
# Modo --demo: genera ficheros CSV sintéticos con formato real Code_Aster v16.5
# ---------------------------------------------------------------------------
def _escribir_csv_demo_etapa(
    ruta: Path,
    siyy_min: float,
    siyy_max: float,
    vmis_ped: float,
    vmis_pla: float,
    reac_x: float,
    reac_y: float,
    dy_trac: float,
    dy_comp: float,
    dx_cab: float,
    dy_cab: float,
    axil_trac: Optional[float] = None,
    axil_comp: Optional[float] = None,
    v1_pla: Optional[float] = None,
    v1_perno: Optional[float] = None,
) -> None:
    lineas = [
        "#",
        "#--------------------------------------------------------------------------------",
        "##ASTER 16.05.00 CONCEPT 00000010 DEMO DE TYPE",
        "#TABLE_SDASTER",
        "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,EXTREMA,NOEUD,CMP,VALE",
        "siyy_pedestal   ,00000001,SIGM_NOEU       ,           1, 1.00000E+00,MIN     ,N10     ,SIYY    ,{: .5E}".format(siyy_min),
        "siyy_pedestal   ,00000001,SIGM_NOEU       ,           1, 1.00000E+00,MAX     ,N11     ,SIYY    ,{: .5E}".format(siyy_max),
        "vmis_pedestal   ,00000001,SIEQ_NOEU       ,           1, 1.00000E+00,MAX     ,N10     ,VMIS    ,{: .5E}".format(vmis_ped),
        "vmis_placa      ,00000001,SIEQ_NOEU       ,           1, 1.00000E+00,MAX     ,N20     ,VMIS    ,{: .5E}".format(vmis_pla),
    ]
    if v1_pla is not None:
        lineas.append(
            "v1_placa        ,00000001,VARI_NOEU       ,           1, 1.00000E+00,MAX     ,N20     ,V1      ,{: .5E}".format(v1_pla)
        )
    if axil_trac is not None:
        lineas.append(
            "axil_perno_trac ,00000001,SIEF_ELGA       ,           1, 1.00000E+00,MAX     ,M901    ,N       ,{: .5E}".format(axil_trac)
        )
    if v1_perno is not None:
        lineas.append(
            "v1_perno_trac   ,00000001,VARI_ELGA       ,           1, 1.00000E+00,MAX     ,M901    ,V1      ,{: .5E}".format(v1_perno)
        )
    if axil_comp is not None:
        lineas.append(
            "axil_perno_comp ,00000001,SIEF_ELGA       ,           1, 1.00000E+00,MIN     ,M902    ,N       ,{: .5E}".format(axil_comp)
        )
    lineas.extend([
        "",
        "#TABLE_SDASTER",
        "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,DX,DY,DZ",
        "reac_base       ,00000001,REAC_NODA       ,           1, 1.00000E+00,{: .5E},{: .5E}, 0.00000E+00".format(reac_x, reac_y),
        "",
        "#TABLE_SDASTER",
        "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,INST,ABSC_CURV,COOR_X,COOR_Y,COOR_Z,DX,DY,DZ",
        "borde_trac      ,N1      ,00000001,DEPL            ,           1, 1.00000E+00, 0.00000E+00,-2.50000E-01, 0.00000E+00, 0.00000E+00, 1.00000E-04,{: .5E}, 0.00000E+00".format(dy_trac),
        "borde_comp      ,N2      ,00000001,DEPL            ,           1, 1.00000E+00, 0.00000E+00, 2.50000E-01, 0.00000E+00, 0.00000E+00, 1.00000E-04,{: .5E}, 0.00000E+00".format(dy_comp),
        "cabeza_centro   ,N3      ,00000001,DEPL            ,           1, 1.00000E+00, 0.00000E+00, 0.00000E+00, 2.50000E-01, 0.00000E+00,{: .5E},{: .5E}, 0.00000E+00".format(dx_cab, dy_cab),
    ])
    ruta.write_text("\n".join(lineas) + "\n", encoding="utf-8")


def _escribir_csv_demo_perfil(ruta: Path, intitule: str, con_contacto: bool, pico_comp: float) -> None:
    lineas = [
        "#TABLE_SDASTER",
        "INTITULE,ABSC_CURV,COOR_X,COOR_Y,COOR_Z,SIXX,SIYY,SIZZ,SIXY",
    ]
    n_pts = 51
    for i in range(n_pts):
        x = -0.25 + 0.50 * i / float(n_pts - 1)
        s_absc = x + 0.25
        if not con_contacto:
            siyy = -2.0e6 - 32.4e6 * x
        else:
            x_na = 0.06
            if x <= x_na:
                siyy = 0.0
            else:
                siyy = pico_comp * ((x - x_na) / (0.25 - x_na))
        lineas.append(
            "{:<16s},{: .5E},{: .5E},-1.00000E-02, 0.00000E+00, 0.00000E+00,{: .5E}, 0.00000E+00, 0.00000E+00".format(
                intitule, s_absc, x, siyy
            )
        )
    ruta.write_text("\n".join(lineas) + "\n", encoding="utf-8")


def ejecutar_demo() -> str:
    """Genera tablas sintéticas realistas y ejecuta el flujo completo de postproceso."""
    refs = calcular_referencias_p12()
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        f_mono = d / "resultados_anclaje_monolitico.csv"
        f_el = d / "resultados_anclaje_contacto_elastico.csv"
        f_pl = d / "resultados_anclaje_contacto_plastico.csv"
        p_mono = d / "perfil_apoyo_monolitico.csv"
        p_el = d / "perfil_apoyo_contacto_elastico.csv"
        p_pl = d / "perfil_apoyo_contacto_plastico.csv"

        _escribir_csv_demo_etapa(
            f_mono,
            siyy_min=-11.8e6, siyy_max=6.4e6, vmis_ped=12.1e6, vmis_pla=215.0e6,
            reac_x=-30.0e3, reac_y=200.0e3,
            dy_trac=0.08e-3, dy_comp=-0.12e-3, dx_cab=0.42e-3, dy_cab=-0.04e-3,
        )
        _escribir_csv_demo_etapa(
            f_el,
            siyy_min=-18.5e6, siyy_max=0.05e6, vmis_ped=19.2e6, vmis_pla=385.0e6,
            reac_x=-30.0e3, reac_y=276.0e3,
            dy_trac=1.15e-3, dy_comp=-0.19e-3, dx_cab=1.85e-3, dy_cab=-0.09e-3,
            axil_trac=84.0e3, axil_comp=-8.0e3,
        )
        _escribir_csv_demo_etapa(
            f_pl,
            siyy_min=-19.4e6, siyy_max=0.04e6, vmis_ped=20.1e6, vmis_pla=286.0e6,
            reac_x=-30.0e3, reac_y=285.0e3,
            dy_trac=1.52e-3, dy_comp=-0.22e-3, dx_cab=2.34e-3, dy_cab=-0.11e-3,
            axil_trac=92.5e3, axil_comp=-7.5e3, v1_pla=4.2e-3, v1_perno=0.0,
        )
        _escribir_csv_demo_perfil(p_mono, "apoyo_mono", con_contacto=False, pico_comp=-10.1e6)
        _escribir_csv_demo_perfil(p_el, "apoyo_cont_el", con_contacto=True, pico_comp=-17.8e6)
        _escribir_csv_demo_perfil(p_pl, "apoyo_cont_pl", con_contacto=True, pico_comp=-18.9e6)

        etapas = [
            parsear_resumen_etapa(f_mono, "1. Monolítico"),
            parsear_resumen_etapa(f_el, "2. Contacto elástico"),
            parsear_resumen_etapa(f_pl, "3. Contacto + plast."),
        ]
        perfiles = {
            "Monolítico": analizar_perfil_apoyo(p_mono),
            "Contacto elástico": analizar_perfil_apoyo(p_el),
            "Contacto + plast.": analizar_perfil_apoyo(p_pl),
        }
        return formatear_informe(refs, etapas, perfiles)


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Postproceso y contraste analítico-numérico de la Práctica 12."
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        help="ejecuta el postproceso completo con ficheros CSV sintéticos de demostración",
    )
    parser.add_argument("--mono", type=Path, help="CSV UNITE=26 de la etapa monolítica")
    parser.add_argument("--cont-el", type=Path, help="CSV UNITE=26 de contacto elástico")
    parser.add_argument("--cont-pl", type=Path, help="CSV UNITE=26 de contacto plástico")
    parser.add_argument("--perfil-mono", type=Path, help="CSV UNITE=27 de perfil monolítico")
    parser.add_argument("--perfil-cont-el", type=Path, help="CSV UNITE=27 de perfil contacto elástico")
    parser.add_argument("--perfil-cont-pl", type=Path, help="CSV UNITE=27 de perfil contacto plástico")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _parser().parse_args(argv)
    try:
        if args.demo:
            print(ejecutar_demo())
            return 0

        refs = calcular_referencias_p12()
        etapas = []  # type: List[ResumenEtapaFE]
        perfiles = {}  # type: Dict[str, ResumenPerfilApoyo]

        if args.mono is not None:
            etapas.append(parsear_resumen_etapa(args.mono, "1. Monolítico"))
        if args.cont_el is not None:
            etapas.append(parsear_resumen_etapa(args.cont_el, "2. Contacto elástico"))
        if args.cont_pl is not None:
            etapas.append(parsear_resumen_etapa(args.cont_pl, "3. Contacto + plast."))

        if args.perfil_mono is not None:
            perfiles["Monolítico"] = analizar_perfil_apoyo(args.perfil_mono)
        if args.perfil_cont_el is not None:
            perfiles["Contacto elástico"] = analizar_perfil_apoyo(args.perfil_cont_el)
        if args.perfil_cont_pl is not None:
            perfiles["Contacto + plast."] = analizar_perfil_apoyo(args.perfil_cont_pl)

        print(formatear_informe(refs, etapas, perfiles))
        return 0
    except TablaError as exc:
        print("Error de postproceso P12: {}".format(exc), file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
