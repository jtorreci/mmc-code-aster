#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Postproceso y contraste analítico de la Práctica 2 (muro en ménsula).

Muro de contención en ménsula en deformación plana (D_PLAN) sobre terreno
de cimentación con relleno: contraste del caso elástico lineal bimaterial
contra el caso elastoplástico de Mohr-Coulomb en el suelo. El script es
Python 3 puro (solo librería estándar, sin numpy ni matplotlib) y produce:

- Magnitudes teóricas de Rankine: ángulo del plano de deslizamiento
  theta_teo = 45° + phi/2 = 60.0° y coeficiente de empuje activo
  Ka = tan^2(45° - phi/2) = 1/3 (≈ 0.33333).
- Vértice de tracción del cono de Mohr-Coulomb: c/tan(phi) = 15.0e3 /
  tan(30°) ≈ 25980.8 Pa ≈ 25.98 kPa. Es la única tracción que el cono
  admite (para sigma = c/tan(phi) el círculo de Mohr pasa por el vértice
  del cono); cualquier tracción mayor es incompatible con la ley.
- Comparación del desplazamiento horizontal de coronación DX (nodo
  coronacion) entre la etapa lineal y la etapa Mohr-Coulomb, con la
  diferencia porcentual documentada:

      dif % = (DX_MC - DX_lineal) / DX_lineal * 100

- Detección de tracciones irreales en la etapa elástica (A2): con y
  hacia arriba y compresión negativa, cualquier SIYY (o SIXX) positivo
  en el terreno es una tracción no física. Se informa como límite de la
  ley elástica lineal — que admite tracción ilimitada y no ve el vértice
  del cono — y se contrasta con c/tan(phi); nunca como error del modelo:
  es justamente lo que motiva la Parte II (Mohr-Coulomb).
- Evolución de las variables internas de Mohr-Coulomb separada en las
  dos fases de la rampa secuencial (S10): fase geoestática (t <= 0.5,
  peso propio) y fase de sobrecarga (t > 0.5), con el máximo de cada
  fase y su cociente. En MOHR_COULOMB las variables internas son tres
  (U4.51.11 §4.4.9.2): V2 = deformación plástica desviadora acumulada,
  medida de plastificación (análoga a p en VMIS_ISOT_LINE: la cuña
  activa se observa en V2, y sobre V2 se calculan el reparto de fases
  y el instante crítico); V1 = deformación plástica volumétrica
  (dilatancia, positiva con ANGDIL = 10° > 0), que se informa aparte
  con su máximo y su signo y no interviene en el instante crítico;
  V3 = indicador de activación, que se lee si aparece en la tabla.

Contrato de datos (A1, revisado en L7). Los .comm exportan con
IMPR_TABLE(FORMAT='TABLEAU', SEPARATEUR=',') varias tablas de
POST_RELEVE_T a una misma unidad por etapa, de modo que el fichero
concatena bloques tidy (EXTREMA, primero) y ancho (EXTRACTION de
coronacion, al final). El lector recorre el fichero completo, separa
los bloques por su propia cabecera (una cabecera repetida separa
bloques) y los une: magnitudes desde los bloques tidy y DX/DY desde el
bloque de extracción. Si una magnitud apareciera en los dos formatos
manda la tidy; la ancha se usa como reserva.

- Formato tidy (EXTREMA): cabecera con INTITULE, NUME_ORDRE, EXTREMA,
  VALE (y columnas adicionales posibles: RESU, NOM_CHAM, NOEUD, CMP);
  la magnitud va en el VALOR de INTITULE y el número en VALE. Si la
  cabecera contiene INTITULE y VALE el bloque se interpreta como tidy
  (prioridad sobre el ancho). EXTREMA emite el par MAX/MIN por
  instante (D2): una serie de 21 instantes trae 42 filas por INTITULE;
  N se deriva de los NUME_ORDRE distintos y las series por instante
  (V1, V2, V3 y el DX de reserva) usan las filas MAX, descartando las
  MIN; el informe deja constancia de N. Esta tabla no trae columna
  INST (HS3 §5): el instante sale de NUME_ORDRE. INTITULE definitivos
  (L7): en muro_lineal.comm -> sixx_max, sixx_min, siyy_max, siyy_min,
  vmis_max; en muro_mohr_coulomb.comm -> vmis_max, v1_max, v2_max
  (una fila MAX y una MIN por instante en NUME_ORDRE); se acepta
  también v3_max si se tabula el indicador de activación. Se siguen
  aceptando dx_coron/dy_coron como reserva: la fuente canónica de DX
  y DY es la extracción ancha de coronacion. La columna EXTREMA se
  usa para separar MAX de MIN; los extremos globales de la etapa
  lineal se re-verifican con max/min sobre el grupo completo.
- Formato ancho (EXTRACTION, HS3 §5): una fila por nodo y por instante
  con las columnas reales INTITULE, NOEUD, RESU, NOM_CHAM, NUME_ORDRE,
  INST, ABSC_CURV, COOR_X, COOR_Y, COOR_Z, DX, DY (y, si se extrae
  VARI_NOEU, también V1, V2, V3). Las columnas de texto (INTITULE con
  el nombre del grupo —«coronacion»—, NOEUD, RESU, NOM_CHAM) y las
  coordenadas se toleran y se ignoran; solo exigen ser numéricas las
  columnas de magnitud e instante. El instante se toma de la columna
  INST; si no existe, NUME_ORDRE con la conversión de abajo.

El emparejamiento sobre INTITULE es por subcadena insensible a
mayúsculas y es unívoco con las claves DX, DY, SIXX, SIYY, VMIS, V1,
V2, V3: «V1», «V2» y «V3» no son subcadenas de «VMIS_MAX», y «DX»/«DY»
solo casan con dx_coron/dy_coron (no pisan sixx/siyy). Un INTITULE sin
clave se ignora (así «coronacion» no contamina una tabla tidy); uno
que casara con varias claves es un error de contrato.

Instantes: si la cabecera tiene columna INST se usa su valor tal cual;
si no, NUME_ORDRE se convierte a la rampa de la práctica con

    t = (NUME_ORDRE - 1) / (N - 1)

donde N es el número de NUME_ORDRE DISTINTOS de la serie (D2: con el
par MAX/MIN de EXTREMA, 21 instantes son 42 filas pero 21 NUME_ORDRE
distintos; derivar N del número de filas daba t_crit = 0.268 en vez
de 0.55). Con un único NUME_ORDRE (N = 1, caso lineal) se adopta
t = 0. En formato ancho, NUME_ORDRE recibe la misma conversión y los
valores de INST se toman literalmente. En la tabla plástica la columna
de instante es obligatoria: sin INST ni NUME_ORDRE no se puede situar
V2 en la rampa ni repartir las fases.

Uso:

    python3 postproceso_p02.py --demo
    python3 postproceso_p02.py --lineal tabla_lineal.csv
    python3 postproceso_p02.py --lineal tabla_lineal.csv --plastico tabla_plastica.csv

Códigos de salida: 0 en éxito; 2 en error de fichero, de columnas o de
uso (mensaje claro por stderr, nunca traceback).
"""

import argparse
import math
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# ----------------------------------------------------------------------------
# Parámetros SI de la práctica (specs S4 y S5) y geometría (S1-S2)
# ----------------------------------------------------------------------------
E_H = 30.0e9        # Pa, módulo de Young del hormigón
NU_H = 0.20         # coeficiente de Poisson del hormigón
RHO_H = 2500.0      # kg/m3, densidad del hormigón
E_S = 50.0e6        # Pa, módulo de Young del suelo
NU_S = 0.30         # coeficiente de Poisson del suelo
RHO_S = 1900.0      # kg/m3, densidad del suelo
COH = 15.0e3        # Pa, cohesión c del suelo (Mohr-Coulomb)
PHI = 30.0          # grados, ángulo de rozamiento phi
PSI = 10.0          # grados, ángulo de dilatancia psi (flujo no asociado)
G = 9.81            # m/s2, gravedad
Q_SUP = 20.0e3      # N/m, sobrecarga vertical uniforme sobre el relleno

X_MIN = -8.0        # m, dominio del terreno: x en [X_MIN, X_MAX]
X_MAX = 16.0
Y_CIM = -6.0        # m, profundidad de la cimentación (y en [Y_CIM, 0])
H_MURO = 6.0        # m, altura del muro (coronación en y = H_MURO)
E_ZAPATA = 0.8      # m, canto de la zapata, apoyada en la rasante: y en [0, E_ZAPATA]
# Cara superior del talón: base del relleno que empuja contra el fuste. El
# corte vertical del trasdós (x = 1.85 m, y en [0, H_MURO]) atraviesa el
# hormigón del talón para y <= Y_TALON_SUP; esos puntos (y el de la propia
# cara, cuya tensión nodal SIGM_NOEU promedia hormigón y suelo) no son
# empuje de tierras y quedan fuera de la integral de E_h.
Y_TALON_SUP = E_ZAPATA
H_SUELO_TRASDOS = H_MURO - Y_TALON_SUP  # m, altura de suelo contra el fuste (5.2 m)
TOL_COTA = 1.0e-6   # m, tolerancia para decidir si un punto cae en el talón

UMBRAL_V2 = 1.0e-8    # umbral de detección del inicio de plastificación (V2)
T_GEO = 0.5           # fin de la fase geoestática en la rampa (S10)
TOL_REL_AUTO = 1.0e-3  # tolerancia relativa de la auto-comprobación
TOL_ABS_CERO = 1.0e-12  # tolerancia absoluta para un «nulo» numérico

# Valores de referencia teóricos para la auto-comprobación del modo --demo
# (tolerancia relativa 1e-3), derivados de S4/S5/S11.
REF_THETA = 60.0            # grados, 45 + phi/2
REF_THETA_P = 30.0          # grados, 45 - phi/2
REF_KA = 1.0 / 3.0          # tan^2(45 - phi/2) = 0.33333
REF_KEL = NU_S / (1.0 - NU_S)  # nu/(1-nu) = 0.42857
REF_K0 = 0.5                # 1 - sin(phi) = 0.50000 (Jaky)
REF_KP = 3.0                # tan^2(45 + phi/2) = 3.00000
REF_VERTICE = 25980.76      # Pa, c/tan(phi) = 15000/tan(30°)
REF_EA_GRAN = 151.834       # kN/m, Rankine activo granular (111.834 + 40.0)
REF_YE_GRAN = 2.26345       # m, centro de empujes granular (0.3772*H)
REF_E_EL = 195.21514        # kN/m, elástico confinado (K_el)
REF_E_0 = 227.751           # kN/m, reposo (K0 = 1 - sin(phi))
REF_Z0_SIN_Q = 2.78778      # m, grieta de tracción sin sobrecarga
REF_Z0_CON_Q = 1.71477      # m, grieta de tracción con q = 20 kPa
REF_SHA_BASE = 26.62416     # kPa, presión activa cohesiva en y = 0 (z = H)
REF_EA_COH_COMP = 57.04537  # kN/m, Rankine cohesivo solo compresión
REF_YE_COH = 1.42841        # m, centro de empujes cohesivo (H - z0)/3
REF_EA_COH_NET = 47.91095   # kN/m, Rankine cohesivo neto (incl. tracción)
# Primer instante con V2 > umbral: t = 0.10 (instante 3/21). En los
# resultados reales la plastificación empieza ya en la fase geoestática: el
# peso propio se aplica sobre un dominio que contiene el muro y la
# excavación, y el relleno, que asienta respecto al muro, se apoya en él por
# cortante en el trasdós y carga el borde de la puntera.
REF_TCRIT = 0.10
REF_DIF_DX = -90.5556       # %, (1.7e-4 - 1.8e-3)/1.8e-3 * 100

# Datos sintéticos del modo --demo (coherentes con las magnitudes de la
# práctica; se documenta en la salida que son sintéticos, no numéricos).
# DX > 0: la coronación se desplaza hacia el relleno (+x) en los dos
# cálculos reales. Con Mohr-Coulomb sube durante el peso propio y baja
# durante la sobrecarga, que empuja el fuste hacia la puntera.
DEMO_DX_EL = 1.8e-3   # m, DX de coronación en la etapa elástica
DEMO_DX_GEO = 1.15e-3  # m, DX de coronación con Mohr-Coulomb al final del peso propio
DEMO_DX_MC = 1.7e-4   # m, DX final de coronación con Mohr-Coulomb
DEMO_DY_EL = -1.3e-2  # m, asentamiento vertical de la coronación (elástico)
DEMO_SIXX_MAX = 6.0e3     # Pa, tracción horizontal menor (tampoco física)
DEMO_SIXX_MIN = -5.0e4    # Pa, compresión horizontal extrema
DEMO_SIYY_MAX = 1.2e4     # Pa, tracción vertical no física (A2), < c/tan(phi)
DEMO_SIYY_MIN = -4.5e4    # Pa, compresión vertical extrema
DEMO_VMIS_EL = 1.5e6      # Pa, Von Mises máximo (elástico)
DEMO_V2_PENDIENTE = 6.0e-3  # pendiente de V2 (plastificación) a lo largo de la rampa
DEMO_T_ELASTICO = 0.05      # último instante sin plastificación (V2 > 0 desde t = 0.10)
# Razón dilatancia del flujo no asociado: la velocidad de deformación
# plástica volumétrica es sin(psi) veces la desviadora, de modo que V1
# arranca con V2 en t_crit y crece coherente con ella (psi = 10°).
DEMO_V1_PENDIENTE = math.sin(math.radians(PSI)) * DEMO_V2_PENDIENTE
DEMO_N_INSTANTES = 21       # instantes de la rampa (t = 0, 0.05, ..., 1)

# Subcadenas de emparejamiento sobre INTITULE (A1/L7). El conjunto es
# mutuamente no contenido para los INTITULE de los .comm: «V1», «V2» y
# «V3» no son subcadenas de «VMIS_MAX» ni de «SIXX_MAX», «DX»/«DY» no
# pisan «sixx»/«siyy», y «SIXX»/«SIYY» no se contienen entre sí.
_CLAVES_MAGNITUD = ("SIXX", "SIYY", "VMIS", "V1", "V2", "V3", "DX", "DY")
_PALABRAS_ANCHO = (
    "DX", "DY", "SIXX", "SIYY", "VMIS", "V1", "V2", "V3", "INST", "NUME_ORDRE",
)
_PALABRAS_TIDY = ("INTITULE", "VALE")
# Columnas que deben ser numéricas en un bloque ancho: las de magnitud
# y las de instante. Las demás (INTITULE, NOEUD, RESU, NOM_CHAM,
# ABSC_CURV, COOR_*) admiten texto y se ignoran (HS3 §5).
_CLAVES_NUMERICAS_ANCHO = _PALABRAS_ANCHO


class TablaError(Exception):
    """Error de lectura o de columnas en una tabla exportada por IMPR_TABLE."""


# ----------------------------------------------------------------------------
# Magnitudes teóricas (S11)
# ----------------------------------------------------------------------------
def theta_rankine() -> float:
    """Ángulo teórico del plano de deslizamiento activo: 45° + phi/2."""
    return 45.0 + PHI / 2.0


def ka_rankine() -> float:
    """Coeficiente de empuje activo de Rankine: Ka = tan^2(45° - phi/2)."""
    return math.tan(math.radians(45.0 - PHI / 2.0)) ** 2


def vertice_traccion() -> float:
    """Vértice de tracción del cono de Mohr-Coulomb: c / tan(phi)."""
    return COH / math.tan(math.radians(PHI))


def gamma_suelo() -> float:
    """Peso específico del suelo en N/m3: rho_s * g = 18639 N/m3."""
    return RHO_S * G


def k_elastico() -> float:
    """Coeficiente lateral elástico confinado: K_el = nu_s / (1 - nu_s)."""
    return NU_S / (1.0 - NU_S)


def k0_jaky() -> float:
    """Coeficiente de empuje al reposo (Jaky): K0 = 1 - sin(phi)."""
    return 1.0 - math.sin(math.radians(PHI))


def kp_rankine() -> float:
    """Coeficiente de empuje pasivo de Rankine: Kp = tan^2(45° + phi/2)."""
    return math.tan(math.radians(45.0 + PHI / 2.0)) ** 2


def theta_pasivo() -> float:
    """Ángulo teórico del plano de deslizamiento pasivo: 45° - phi/2."""
    return 45.0 - PHI / 2.0


@dataclass
class ReferenciasEmpujes:
    """Empujes y coeficientes clásicos sobre un trasdós de altura h."""

    h: float
    gamma: float              # N/m3
    ka: float
    k_el: float
    k0: float
    kp: float
    theta_a: float            # grados
    theta_p: float            # grados
    vertice_pa: float         # Pa
    e_vertical_kn: float      # kN/m, integral de (gamma*z + q)
    ea_gran_tri_kn: float     # kN/m
    ea_gran_q_kn: float       # kN/m
    ea_gran_kn: float         # kN/m
    ye_gran_m: float          # m desde la base
    e_el_kn: float            # kN/m
    e_0_kn: float             # kN/m
    z0_sin_q_m: float         # m
    z0_con_q_m: float         # m
    sigma_ha_base_kpa: float  # kPa
    ea_coh_comp_kn: float     # kN/m
    ye_coh_m: float           # m desde la base
    ea_coh_net_kn: float      # kN/m


def referencias_empujes_clasicos(h: float = H_MURO) -> ReferenciasEmpujes:
    """Recalcula todas las referencias clásicas de empuje sobre altura h."""
    gam = gamma_suelo()
    ka = ka_rankine()
    kel = k_elastico()
    k0 = k0_jaky()
    kp = kp_rankine()
    e_vert = (0.5 * gam * h ** 2 + Q_SUP * h) / 1.0e3
    ea_tri = 0.5 * ka * gam * h ** 2 / 1.0e3
    ea_q = ka * Q_SUP * h / 1.0e3
    ea_gran = ea_tri + ea_q
    ye_gran = (ea_tri * (h / 3.0) + ea_q * (h / 2.0)) / ea_gran if ea_gran > 0.0 else 0.0
    e_el = kel * e_vert
    e_0 = k0 * e_vert
    z0_sin_q = 2.0 * COH / (gam * math.sqrt(ka))
    z0_con_q = (2.0 * COH / math.sqrt(ka) - Q_SUP) / gam
    sha_base = (ka * (gam * h + Q_SUP) - 2.0 * COH * math.sqrt(ka)) / 1.0e3
    h_comp = max(0.0, h - max(0.0, z0_con_q))
    ea_coh_comp = 0.5 * ka * gam * h_comp ** 2 / 1.0e3 if z0_con_q >= 0.0 else (
        ea_gran - 2.0 * COH * math.sqrt(ka) * h / 1.0e3
    )
    ye_coh = h_comp / 3.0
    ea_coh_net = ea_gran - 2.0 * COH * math.sqrt(ka) * h / 1.0e3
    return ReferenciasEmpujes(
        h=h,
        gamma=gam,
        ka=ka,
        k_el=kel,
        k0=k0,
        kp=kp,
        theta_a=theta_rankine(),
        theta_p=theta_pasivo(),
        vertice_pa=vertice_traccion(),
        e_vertical_kn=e_vert,
        ea_gran_tri_kn=ea_tri,
        ea_gran_q_kn=ea_q,
        ea_gran_kn=ea_gran,
        ye_gran_m=ye_gran,
        e_el_kn=e_el,
        e_0_kn=e_0,
        z0_sin_q_m=z0_sin_q,
        z0_con_q_m=z0_con_q,
        sigma_ha_base_kpa=sha_base,
        ea_coh_comp_kn=ea_coh_comp,
        ye_coh_m=ye_coh,
        ea_coh_net_kn=ea_coh_net,
    )


def _integrar_trapecios(xs: Sequence[float], ys: Sequence[float]) -> float:
    """Integral compuesta del trapecio sobre pares (x, y) ordenados en x."""
    if len(xs) != len(ys) or len(xs) < 2:
        raise TablaError("se necesitan al menos dos puntos para integrar un perfil")
    pares = sorted(zip(xs, ys), key=lambda p: p[0])
    total = 0.0
    for (x0, y0), (x1, y1) in zip(pares[:-1], pares[1:]):
        total += 0.5 * (y0 + y1) * (x1 - x0)
    return total


# ----------------------------------------------------------------------------
# Perfiles MACR_LIGN_COUPE (trasdós vertical y base bajo la zapata)
# ----------------------------------------------------------------------------
@dataclass
class PuntoTrasdos:
    """Un punto del corte vertical en el trasdós (x = 1.85 m, y en [0, H]).

    Los puntos con y <= Y_TALON_SUP caen en el hormigón del talón.
    """

    y: float
    sixx: float
    siyy: float
    sixy: Optional[float] = None
    v1: Optional[float] = None
    v2: Optional[float] = None
    v3: Optional[float] = None


@dataclass
class PerfilTrasdos:
    origen: str
    puntos: List[PuntoTrasdos]


@dataclass
class ResultPerfilTrasdos:
    """Empuje integrado, centro de empujes y perfil K(y) en el trasdós."""

    origen: str
    n_puntos: int
    y_min: float
    y_max: float
    eh_neto_kn: float             # kN/m, int (-SIXX) dy
    eh_comp_kn: float             # kN/m, int max(0, -SIXX) dy (solo compresión)
    ye_m: float                   # m, centro de empujes medido desde la cara del talón
    ye_rel: float                 # y_E / H_SUELO_TRASDOS
    k_eq: float                   # E_h,comp / E_vertical
    k_perfil_medio: Optional[float]  # media de K(y) = SIXX / SIYY en zona comprimida
    k_perfil_min: Optional[float]
    k_perfil_max: Optional[float]
    k_muestras: List[Tuple[float, float]]  # (y, K(y)) en cotas representativas
    sixx_base_kpa: float          # kPa, presión horizontal -SIXX en y_min
    altura_traccion_m: float      # m, tramo con SIXX > 0 en parte alta
    v2_max: Optional[float] = None
    v1_max: Optional[float] = None


@dataclass
class PuntoBase:
    """Un punto del corte horizontal bajo la zapata (y = -0.85 m, x en [0, B])."""

    x: float
    siyy: float
    sixy: Optional[float] = None
    v2: Optional[float] = None


@dataclass
class PerfilBase:
    origen: str
    puntos: List[PuntoBase]


@dataclass
class ResultPerfilBase:
    """Reacción vertical integrada, presión bajo puntera y bulbo plástico."""

    origen: str
    n_puntos: int
    x_min: float
    x_max: float
    rv_kn: float                  # kN/m, int (-SIYY) dx
    excentricidad_m: float        # m respecto al centro de la zapata (B/2)
    q_max_kpa: float              # kPa, presión compresiva máxima (-min SIYY)
    q_min_kpa: float              # kPa, presión compresiva mínima (-max SIYY)
    v2_max: Optional[float] = None


def _es_cabecera_perfil(campos: List[str], coord_clave: str) -> bool:
    no_vacios = [c for c in campos if c]
    if len(no_vacios) < 2 or any(" " in c for c in no_vacios):
        return False
    if any(_es_numero(c) for c in no_vacios):
        return False
    may = [c.upper() for c in no_vacios]
    tiene_coord = any(coord_clave in c or "ABSC_CURV" in c for c in may)
    tiene_campo = any(
        clave in c for c in may for clave in ("SIXX", "SIYY", "SIXY", "V1", "V2", "V3")
    )
    return tiene_coord and tiene_campo


def _leer_perfil_generico(
    ruta: str, coord_clave: str, campos_esperados: Sequence[str]
) -> List[Dict[str, float]]:
    """Fusiona bloques de MACR_LIGN_COUPE + IMPR_TABLE por coordenada."""
    path = Path(ruta)
    if not path.is_file():
        raise TablaError(f"no existe el fichero de perfil: {path}")
    acumulado: Dict[int, Dict[str, float]] = {}
    col_map: Dict[str, int] = {}
    hay_cabecera = False

    with path.open("r", encoding="utf-8", errors="replace") as fichero:
        for linea in fichero:
            campos = _campos(linea)
            if not any(campos) or campos[0].startswith("#"):
                continue
            if _es_cabecera_perfil(campos, coord_clave):
                may = [c.upper() for c in campos]
                col_map = {}
                for idx, nombre in enumerate(may):
                    if coord_clave in nombre and coord_clave not in col_map:
                        col_map[coord_clave] = idx
                    elif "ABSC_CURV" in nombre and "ABSC_CURV" not in col_map:
                        col_map["ABSC_CURV"] = idx
                    for cmp_nom in campos_esperados:
                        if cmp_nom in nombre and cmp_nom not in col_map:
                            # Evitar que V1/V2/V3 colisionen con otra palabra
                            if cmp_nom.startswith("V") and "VMIS" in nombre:
                                continue
                            col_map[cmp_nom] = idx
                hay_cabecera = True
                continue
            if not col_map:
                continue
            while campos and campos[-1] == "":
                campos.pop()
            if coord_clave in col_map and col_map[coord_clave] < len(campos):
                if not _es_numero(campos[col_map[coord_clave]]):
                    continue
                coord = float(campos[col_map[coord_clave]])
            elif "ABSC_CURV" in col_map and col_map["ABSC_CURV"] < len(campos):
                if not _es_numero(campos[col_map["ABSC_CURV"]]):
                    continue
                coord = float(campos[col_map["ABSC_CURV"]])
            else:
                continue
            clave = round(coord * 1.0e6)
            entrada = acumulado.setdefault(clave, {"coord": coord})
            for cmp_nom in campos_esperados:
                idx_c = col_map.get(cmp_nom)
                if idx_c is not None and idx_c < len(campos) and _es_numero(campos[idx_c]):
                    entrada[cmp_nom] = float(campos[idx_c])

    if not hay_cabecera:
        raise TablaError(
            f"no se ha encontrado una cabecera de perfil ({coord_clave} + "
            f"SIXX/SIYY/V2) en {path}"
        )
    return [acumulado[k] for k in sorted(acumulado)]


def leer_perfil_trasdos(ruta: str) -> PerfilTrasdos:
    """Lee perfil_trasdos_*.csv (multibloque MACR_LIGN_COUPE o tabla única)."""
    filas = _leer_perfil_generico(
        ruta, "COOR_Y", ("SIXX", "SIYY", "SIXY", "V1", "V2", "V3")
    )
    puntos = [
        PuntoTrasdos(
            y=d["coord"],
            sixx=d["SIXX"],
            siyy=d["SIYY"],
            sixy=d.get("SIXY"),
            v1=d.get("V1"),
            v2=d.get("V2"),
            v3=d.get("V3"),
        )
        for d in filas
        if "SIXX" in d and "SIYY" in d
    ]
    if len(puntos) < 2:
        raise TablaError(
            f"el perfil de trasdós {ruta} contiene menos de dos puntos con SIXX y SIYY"
        )
    return PerfilTrasdos(origen=str(ruta), puntos=puntos)


def leer_perfil_base(ruta: str) -> PerfilBase:
    """Lee perfil_base_*.csv (multibloque MACR_LIGN_COUPE o tabla única)."""
    filas = _leer_perfil_generico(ruta, "COOR_X", ("SIYY", "SIXY", "V2"))
    puntos = [
        PuntoBase(
            x=d["coord"],
            siyy=d["SIYY"],
            sixy=d.get("SIXY"),
            v2=d.get("V2"),
        )
        for d in filas
        if "SIYY" in d
    ]
    if len(puntos) < 2:
        raise TablaError(
            f"el perfil de base {ruta} contiene menos de dos puntos con SIYY"
        )
    return PerfilBase(origen=str(ruta), puntos=puntos)


def analizar_perfil_trasdos(
    perfil: PerfilTrasdos, y_base: float = Y_TALON_SUP
) -> ResultPerfilTrasdos:
    """Integra E_h = int (-SIXX) dy, y_E, K_eq y perfil K(y) = SIXX/SIYY.

    Solo cuentan los puntos del suelo, y > y_base (por defecto la cara
    superior del talón, Y_TALON_SUP = 0.8 m): por debajo, el corte
    x = 1.85 m atraviesa el hormigón del talón y SIXX es la tensión de
    flexión de la zapata, no el empuje del relleno. El centro de empujes
    y_E se mide desde y_base (base del relleno que empuja contra el fuste)
    y K_eq = E_h / int (gamma*z + q) dy sobre el tramo integrado, con z
    medida desde el punto más alto del corte (coronación del relleno).
    """
    pts = sorted(
        (p for p in perfil.puntos if p.y > y_base + TOL_COTA), key=lambda p: p.y
    )
    if len(pts) < 2:
        raise TablaError(
            f"el perfil de trasdós {perfil.origen} tiene menos de dos puntos "
            f"en el suelo (y > {y_base:.2f} m)"
        )
    ys = [p.y for p in pts]
    h_seg = ys[-1] - ys[0]
    p_net = [-p.sixx for p in pts]
    p_comp = [max(0.0, -p.sixx) for p in pts]

    eh_net_n = _integrar_trapecios(ys, p_net)
    eh_comp_n = _integrar_trapecios(ys, p_comp)
    mom_comp = _integrar_trapecios(ys, [(y - y_base) * pc for y, pc in zip(ys, p_comp)])
    ye = mom_comp / eh_comp_n if eh_comp_n > TOL_ABS_CERO else 0.0

    ref = referencias_empujes_clasicos(h_seg if h_seg > 0.0 else H_MURO)
    k_eq = (eh_comp_n / 1.0e3) / ref.e_vertical_kn if ref.e_vertical_kn > 0.0 else 0.0

    # Perfil K(y) = SIXX / SIYY en puntos con compresión vertical significativa
    k_vals: List[Tuple[float, float]] = []
    for p in pts:
        if p.siyy < -1.0e3 and p.sixx <= 0.0:
            k_vals.append((p.y, p.sixx / p.siyy))
    k_medio = sum(k for _, k in k_vals) / len(k_vals) if k_vals else None
    k_min = min(k for _, k in k_vals) if k_vals else None
    k_max = max(k for _, k in k_vals) if k_vals else None

    # Muestras representativas cerca de y = 1, 3 y 5 m (o tercios del perfil)
    muestras: List[Tuple[float, float]] = []
    if k_vals:
        for y_obj in (1.0, 3.0, 5.0):
            cercano = min(k_vals, key=lambda par: abs(par[0] - y_obj))
            if cercano not in muestras:
                muestras.append(cercano)

    # Longitud con tracción horizontal (SIXX > 0)
    h_trac = 0.0
    for p0, p1 in zip(pts[:-1], pts[1:]):
        dy = p1.y - p0.y
        if p0.sixx > 0.0 and p1.sixx > 0.0:
            h_trac += dy
        elif (p0.sixx > 0.0) != (p1.sixx > 0.0):
            frac = abs(p0.sixx) / abs(p1.sixx - p0.sixx)
            h_trac += dy * (frac if p0.sixx > 0.0 else (1.0 - frac))

    v1s = [p.v1 for p in pts if p.v1 is not None]
    v2s = [p.v2 for p in pts if p.v2 is not None]
    return ResultPerfilTrasdos(
        origen=perfil.origen,
        n_puntos=len(pts),
        y_min=ys[0],
        y_max=ys[-1],
        eh_neto_kn=eh_net_n / 1.0e3,
        eh_comp_kn=eh_comp_n / 1.0e3,
        ye_m=ye,
        ye_rel=ye / (ys[-1] - y_base) if ys[-1] > y_base else 0.0,
        k_eq=k_eq,
        k_perfil_medio=k_medio,
        k_perfil_min=k_min,
        k_perfil_max=k_max,
        k_muestras=muestras,
        sixx_base_kpa=-pts[0].sixx / 1.0e3,
        altura_traccion_m=h_trac,
        v2_max=max(v2s) if v2s else None,
        v1_max=max(v1s) if v1s else None,
    )


def analizar_perfil_base(perfil: PerfilBase) -> ResultPerfilBase:
    """Integra la reacción vertical bajo la zapata y su excentricidad."""
    pts = sorted(perfil.puntos, key=lambda p: p.x)
    xs = [p.x for p in pts]
    pres = [-p.siyy for p in pts]  # compresión positiva
    rv_n = _integrar_trapecios(xs, pres)
    mom = _integrar_trapecios(xs, [x * q for x, q in zip(xs, pres)])
    x_centro = 0.5 * (xs[0] + xs[-1])
    x_r = mom / rv_n if abs(rv_n) > TOL_ABS_CERO else x_centro
    v2s = [p.v2 for p in pts if p.v2 is not None]
    return ResultPerfilBase(
        origen=perfil.origen,
        n_puntos=len(pts),
        x_min=xs[0],
        x_max=xs[-1],
        rv_kn=rv_n / 1.0e3,
        excentricidad_m=x_r - x_centro,
        q_max_kpa=max(pres) / 1.0e3,
        q_min_kpa=min(pres) / 1.0e3,
        v2_max=max(v2s) if v2s else None,
    )


def diferencia_porcentual(dx_el: float, dx_mc: float) -> Optional[float]:
    """Diferencia porcentual (DX_MC - DX_el)/DX_el * 100 (None si DX_el = 0)."""
    if dx_el == 0.0:
        return None
    return (dx_mc - dx_el) / dx_el * 100.0


# ----------------------------------------------------------------------------
# Lectura tolerante de cabeceras (A1)
# ----------------------------------------------------------------------------
def _es_numero(texto: str) -> bool:
    try:
        float(texto)
        return True
    except ValueError:
        return False


def _campos(linea: str) -> List[str]:
    return [c.strip() for c in linea.rstrip("\r\n").split(",")]


def _es_candidata_cabecera(campos: List[str], palabras: Sequence[str]) -> bool:
    """Cabecera plausible de IMPR_TABLE: identificadores sin espacios, no
    numéricos, al menos dos campos no vacíos, y algún campo contiene una
    de las palabras clave. Descarta filas de prosa o de datos numéricos.
    """
    no_vacios = [c for c in campos if c]
    if len(no_vacios) < 2:
        return False
    if any(" " in c for c in no_vacios):
        return False
    if any(_es_numero(c) for c in no_vacios):
        return False
    mayusculas = [c.upper() for c in no_vacios]
    return any(
        clave in campo for campo in mayusculas for clave in palabras
    )


def _es_candidata_cabecera_tidy(campos: List[str]) -> bool:
    """Cabecera tidy (A1): además de ser plausible, contiene INTITULE y VALE.

    Una cabecera ancha (DX, SIXX, ...) no contiene ninguno de esos dos
    nombres y nunca casa como tidy; si una cabecera tuviera a la vez
    INTITULE/VALE y columnas de magnitud (DX, DY), manda tidy (A1).
    """
    if not _es_candidata_cabecera(campos, _PALABRAS_TIDY):
        return False
    mayusculas = [c.upper() for c in campos if c]
    return all(
        any(clave in campo for campo in mayusculas) for clave in _PALABRAS_TIDY
    )


# ----------------------------------------------------------------------------
# Bloques de IMPR_TABLE: anchos de EXTRACTION y tidy de EXTREMA (A1/L7, D1)
# ----------------------------------------------------------------------------
@dataclass
class RegistroTidy:
    """Una fila de tabla tidy: INTITULE, VALE e instantes en bruto.

    inst es el valor de la columna INST si la cabecera la tiene; nume_ordre
    el de NUME_ORDRE; extrema el de la columna EXTREMA («MAX»/«MIN», D2).
    La conversión nume_ordre -> t se hace por serie (ver
    _t_desde_nume_ordre), no fila a fila.
    """

    intitule: str
    vale: float
    inst: Optional[float]
    nume_ordre: Optional[float]
    extrema: Optional[str] = None


@dataclass
class Tabla:
    """Un bloque de tabla ancha de IMPR_TABLE.

    filas guarda una lista por fila con un elemento por columna: float en
    las columnas numéricas reconocidas (magnitudes e instante) y None en
    las columnas libres de la extracción (INTITULE del grupo, NOEUD,
    RESU, NOM_CHAM y coordenadas, HS3 §5).
    """

    cabecera: List[str]
    filas: List[List[Optional[float]]]
    origen: str


def _columnas_numericas_ancho(cabecera: Sequence[str]) -> set:
    """Columnas de la cabecera ancha que deben contener números: las de
    magnitud e instante (las claves de _CLAVES_NUMERICAS_ANCHO)."""
    return {
        i
        for i, nombre in enumerate(cabecera)
        if any(clave in nombre.upper() for clave in _CLAVES_NUMERICAS_ANCHO)
    }


def _cerrar_bloque(
    cabecera: Optional[List[str]],
    filas: List[List[Optional[float]]],
    anchos: List[Tabla],
    origen: str,
) -> None:
    """Añade el bloque ancho abierto si tiene cabecera y filas de datos."""
    if cabecera is not None and filas:
        anchos.append(
            Tabla(cabecera=list(cabecera), filas=list(filas), origen=str(origen))
        )


def leer_bloques(ruta: str) -> Tuple[List[Tabla], List[RegistroTidy]]:
    """Lee todos los bloques de un CSV de IMPR_TABLE (contrato A1/L7, D1).

    Los .comm concatenan varias llamadas a IMPR_TABLE en una misma
    unidad: el fichero trae primero los bloques tidy de EXTREMA y al
    final el bloque ancho de EXTRACTION de coronacion. Cada cabecera
    plausible abre un bloque nuevo — tidy si contiene INTITULE y VALE
    (prioridad según A1), ancho si contiene alguna columna de magnitud
    o de instante (HS3 §5) — y las filas siguientes se acumulan en ese
    bloque hasta la siguiente cabecera o el fin de fichero. Devuelve los
    bloques anchos, en orden, y todos los registros tidy.

    En los bloques anchos solo exigen ser numéricas las columnas de
    magnitud e instante; las de texto de la extracción (INTITULE con el
    nombre del grupo, NOEUD, RESU, NOM_CHAM) y las coordenadas se
    toleran y se guardan como None. Las filas sin la longitud de la
    cabecera, sin ningún número o con celda no numérica en una columna
    numérica se descartan y se cuentan. Errores (TablaError): fichero
    inexistente o vacío, ninguna cabecera reconocible o ninguna fila de
    datos legible.
    """
    path = Path(ruta)
    if not path.is_file():
        raise TablaError(f"no existe el fichero de tabla: {path}")
    anchos: List[Tabla] = []
    registros: List[RegistroTidy] = []
    cab_ancho: Optional[List[str]] = None
    cols_ancho: set = set()
    filas_ancho: List[List[Optional[float]]] = []
    indices_tidy: Optional[
        Tuple[int, int, Optional[int], Optional[int], Optional[int]]
    ] = None
    descartadas = 0
    hay_lineas = False
    hay_cabecera = False
    with path.open("r", encoding="utf-8", errors="replace") as fichero:
        for linea in fichero:
            campos = _campos(linea)
            if not any(campos) or campos[0].startswith("#"):
                continue
            hay_lineas = True
            # ¿Cabecera tidy (EXTREMA)? Contiene INTITULE y VALE; prioridad
            # sobre el ancho (A1). Las filas de datos llevan números y no
            # pueden casar aquí.
            if _es_candidata_cabecera_tidy(campos):
                _cerrar_bloque(cab_ancho, filas_ancho, anchos, str(path))
                cab_ancho = None
                filas_ancho = []
                mayusculas = [c.upper() for c in campos]
                indices_tidy = (
                    next(i for i, c in enumerate(mayusculas) if "INTITULE" in c),
                    next(i for i, c in enumerate(mayusculas) if "VALE" in c),
                    next((i for i, c in enumerate(mayusculas) if "INST" in c), None),
                    next(
                        (i for i, c in enumerate(mayusculas) if "NUME_ORDRE" in c),
                        None,
                    ),
                    next((i for i, c in enumerate(mayusculas) if "EXTREMA" in c), None),
                )
                hay_cabecera = True
                continue
            # ¿Cabecera ancha (EXTRACTION)? Cierra el bloque activo — tidy
            # o ancho — y abre el nuevo (D1: bloques mezclados).
            if _es_candidata_cabecera(campos, _PALABRAS_ANCHO):
                _cerrar_bloque(cab_ancho, filas_ancho, anchos, str(path))
                cab_ancho = campos
                cols_ancho = _columnas_numericas_ancho(cab_ancho)
                filas_ancho = []
                indices_tidy = None
                hay_cabecera = True
                continue
            if indices_tidy is not None:
                i_intitule, i_vale, i_inst, i_nume, i_ext = indices_tidy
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
                inst: Optional[float] = None
                if i_inst is not None:
                    if len(campos) <= i_inst or not _es_numero(campos[i_inst]):
                        descartadas += 1
                        continue
                    inst = float(campos[i_inst])
                nume: Optional[float] = None
                if i_nume is not None:
                    if len(campos) <= i_nume or not _es_numero(campos[i_nume]):
                        descartadas += 1
                        continue
                    nume = float(campos[i_nume])
                extrema: Optional[str] = None
                if i_ext is not None and len(campos) > i_ext:
                    extrema = campos[i_ext].strip() or None
                registros.append(
                    RegistroTidy(
                        intitule=intitule,
                        vale=vale,
                        inst=inst,
                        nume_ordre=nume,
                        extrema=extrema,
                    )
                )
                continue
            if cab_ancho is not None:
                while campos and campos[-1] == "":
                    campos.pop()
                if len(campos) != len(cab_ancho):
                    descartadas += 1
                    continue
                valores: List[Optional[float]] = []
                valida = True
                hay_numero = False
                for i, campo in enumerate(campos):
                    if _es_numero(campo):
                        valores.append(float(campo))
                        hay_numero = True
                    else:
                        valores.append(None)
                        if i in cols_ancho:
                            valida = False
                if not valida or not hay_numero:
                    descartadas += 1
                    continue
                filas_ancho.append(valores)
                continue
            descartadas += 1  # línea fuera de todo bloque
    _cerrar_bloque(cab_ancho, filas_ancho, anchos, str(path))
    if not hay_lineas:
        raise TablaError(
            f"el fichero {path} está vacío o no contiene ninguna fila legible"
        )
    if not hay_cabecera:
        raise TablaError(
            f"no se ha reconocido el formato de {path}; se espera una cabecera "
            "tidy (columnas INTITULE y VALE) o ancha, con columnas cuyo nombre "
            "contenga: " + ", ".join(_PALABRAS_ANCHO)
        )
    if not registros and not anchos:
        raise TablaError(
            f"las cabeceras de {path} no van acompañadas de ninguna fila de "
            f"datos legible (filas descartadas: {descartadas})"
        )
    return anchos, registros


def _formato_bloques(anchos: List[Tabla], registros: List[RegistroTidy]) -> str:
    """Etiqueta de formato para el informe: tidy, ancho o ancho+tidy."""
    if anchos and registros:
        return "ancho+tidy"
    return "ancho" if anchos else "tidy"


def _primer_bloque_con(anchos: List[Tabla], clave: str) -> Optional[Tuple[Tabla, int]]:
    """Primer bloque ancho con una columna cuyo nombre contenga clave."""
    for tabla in anchos:
        idx = indice_columna(tabla, (clave,), clave, obligatoria=False)
        if idx is not None:
            return tabla, idx
    return None


def _columna(tabla: Tabla, idx: int) -> List[Optional[float]]:
    """Valores de una columna de tabla ancha (None donde no hubo número)."""
    return [fila[idx] for fila in tabla.filas]


def _columna_numerica_obligatoria(
    tabla: Tabla, idx: int, nombre: str
) -> List[float]:
    """Valores de una columna obligatoria; error claro si falta alguno."""
    valores = _columna(tabla, idx)
    if any(v is None for v in valores):
        raise TablaError(
            f"en {tabla.origen} la columna {nombre} contiene filas sin valor "
            f"numérico; para analizar la serie cada fila debe traer {nombre}"
        )
    return [v for v in valores if v is not None]


def _ultimo_de_bloques(
    anchos: List[Tabla], clave: str
) -> Tuple[Optional[float], bool]:
    """Último valor no nulo de la columna clave en el ÚLTIMO bloque ancho
    que la tenga (estado final de la extracción, t = 1). El segundo valor
    indica si se ha encontrado un dato; (None, False) si no hay columna
    con datos."""
    elegido: Optional[Tuple[Tabla, int]] = None
    for tabla in anchos:
        idx = indice_columna(tabla, (clave,), clave, obligatoria=False)
        if idx is not None:
            elegido = (tabla, idx)
    if elegido is None:
        return None, False
    tabla, idx = elegido
    for valor in reversed(_columna(tabla, idx)):
        if valor is not None:
            return valor, True
    return None, False


def indice_columna(
    tabla: Tabla,
    claves: Sequence[str],
    descripcion: str,
    obligatoria: bool = True,
) -> Optional[int]:
    """Índice de la primera columna cuyo nombre contiene alguna clave."""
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


def magnitud_de_intitule(intitule: str, origen: str) -> Optional[str]:
    """Clave de magnitud (A1) contenida en un INTITULE, o None.

    Coincidencia por subcadena, insensible a mayúsculas, unívoca para los
    INTITULE de los .comm: «v1_max» casa solo con V1 (no con VMIS_MAX),
    «dx_coron»/«dy_coron» solo con DX/DY, «sixx_*»/«siyy_*» solo con
    SIXX/SIYY. Un INTITULE que casara con varias claves sería una
    violación del contrato y se rechaza con mensaje claro.
    """
    nombre = intitule.strip().upper()
    claves = [clave for clave in _CLAVES_MAGNITUD if clave in nombre]
    if len(claves) > 1:
        raise TablaError(
            f"en {origen} el INTITULE «{intitule}» casa con varias claves "
            f"({', '.join(claves)}); el emparejamiento por subcadena debe "
            "ser unívoco (contrato A1)"
        )
    return claves[0] if claves else None


def agrupar_tidy(
    registros: List[RegistroTidy], origen: str
) -> Dict[str, List[RegistroTidy]]:
    """Agrupa los registros tidy por clave de magnitud (DX, DY, SIXX, ...).

    Los INTITULE sin clave reconocida se ignoran (se cuentan en el informe
    a través del total de filas); los ambiguos levantan TablaError.
    """
    grupos: Dict[str, List[RegistroTidy]] = {}
    for registro in registros:
        clave = magnitud_de_intitule(registro.intitule, origen)
        if clave is not None:
            grupos.setdefault(clave, []).append(registro)
    return grupos


def _filas_max(filas: List[RegistroTidy]) -> List[RegistroTidy]:
    """Filas de un grupo tidy cuyo EXTREMA no es «MIN» (D2).

    EXTREMA emite el par MAX/MIN por instante: para las series por
    instante (V1, V2, V3 y el DX de reserva) se usan las filas MAX y se
    descartan las MIN; los extremos globales de la etapa lineal se
    siguen recalculando con max/min sobre el grupo completo. Las filas
    sin columna EXTREMA (una fila por instante) se conservan.
    """
    return [
        r
        for r in filas
        if r.extrema is None or not r.extrema.upper().startswith("MIN")
    ]


def _t_desde_nume_ordre(nume: List[float]) -> List[float]:
    """Convierte NUME_ORDRE a la rampa de la práctica: t = (n-1)/(N-1).

    N es el número de NUME_ORDRE DISTINTOS de la serie, no el de filas
    (D2: EXTREMA emite el par MAX/MIN por instante, de modo que una serie
    de 21 instantes trae 42 filas con 21 NUME_ORDRE distintos; derivar N
    del número de filas daba t = 11/41 = 0.26829 en vez de 0.55). Con un
    único NUME_ORDRE (N = 1, caso lineal) se adopta t = 0.
    """
    n = len(set(nume))
    if n <= 1:
        return [0.0] * len(nume)
    return [(v - 1.0) / (n - 1.0) for v in nume]


def instantes_serie(registros: List[RegistroTidy], origen: str) -> List[float]:
    """Instantes de una serie tidy: columna INST si existe; si no, la
    conversión t = (NUME_ORDRE - 1)/(N - 1) con N = número de NUME_ORDRE
    distintos de la serie (A1, D2).
    """
    if registros and all(r.inst is not None for r in registros):
        return [float(r.inst) for r in registros]  # type: ignore[arg-type]
    if registros and all(r.nume_ordre is not None for r in registros):
        return _t_desde_nume_ordre(
            [float(r.nume_ordre) for r in registros]  # type: ignore[arg-type]
        )
    raise TablaError(
        f"en {origen} las filas no tienen columna de instante (INST ni "
        "NUME_ORDRE); sin ella no se puede situar cada fila en la rampa "
        "t en [0, 1] ni repartir las fases geoestática y de sobrecarga"
    )


# ----------------------------------------------------------------------------
# Análisis de cada etapa
# ----------------------------------------------------------------------------
@dataclass
class ResultLineal:
    """Extremos de la etapa elástica (A1/L7: extracción de coronacion o
    dx_coron/dy_coron, sixx_*, siyy_*, vmis_max)."""

    origen: str
    formato: str
    dx: Optional[float]      # DX de coronación (fila única o última)
    dy: Optional[float]      # DY de coronación (asentamiento, negativo)
    siyy_max: Optional[float]
    siyy_min: Optional[float]
    sixx_max: Optional[float]
    sixx_min: Optional[float]
    vmis_max: Optional[float]
    filas: int


@dataclass
class ResultPlastico:
    """Evolución de la etapa Mohr-Coulomb (L7: coronacion EXTRACTION,
    vmis_max, v1_max, v2_max; v3_max opcional).

    La medida de plastificación es V2 (deformación plástica desviadora
    acumulada, U4.51.11 §4.4.9.2): el reparto de fases y el instante
    crítico se calculan sobre V2. V1 (dilatancia) se informa aparte y no
    interviene en el instante crítico; V3 es el indicador de activación.
    """

    origen: str
    formato: str
    dx_final: Optional[float]        # DX en el último instante (t = 1)
    instante_critico: Optional[float]  # primer t con V2 > UMBRAL_V2
    v2_max_geo: float                # máximo de V2 con t <= T_GEO
    v2_max_sob: float                # máximo de V2 con t > T_GEO
    n_geo: int                       # instantes en la fase geoestática
    n_sob: int                       # instantes en la fase de sobrecarga
    vmis_max: Optional[float]
    n_instantes: int
    n_nume: Optional[int] = None     # NUME_ORDRE distintos de la serie V2 (D2)
    v1_max: Optional[float] = None   # dilatancia: máximo global
    v1_max_geo: Optional[float] = None   # dilatancia en la fase geoestática
    v1_max_sob: Optional[float] = None   # dilatancia en la fase de sobrecarga
    v3_max: Optional[float] = None   # indicador de activación: máximo
    v3_activados: Optional[int] = None   # filas anchas con V3 > 0.5


def analizar_lineal_bloques(
    anchos: List[Tabla], registros: List[RegistroTidy], origen: str
) -> ResultLineal:
    """Etapa elástica desde la unión de bloques anchos y tidy (A1/L7, D1).

    Las tensiones (SIXX, SIYY) salen de los bloques tidy de EXTREMA y, en
    su defecto, de columnas SIXX/SIYY de una tabla ancha; son obligatorias
    porque la detección de tracciones irreales (A2) es el objetivo del
    caso lineal. La única excepción es la extracción pura de
    desplazamientos (bloque ancho de EXTRACTION con DX/DY de coronacion y
    sin tensiones): se acepta con las tensiones como «s.d.». Los extremos
    globales se re-verifican con max/min sobre el grupo completo (filas
    MAX y MIN de EXTREMA). DX y DY salen de la extracción ancha (fuente
    canónica, L7; última fila con valor) o, como reserva, de los
    INTITULE dx_coron/dy_coron.
    """
    grupos = agrupar_tidy(registros, origen) if registros else {}
    sixx_max = sixx_min = siyy_max = siyy_min = None
    if "SIXX" in grupos:
        seis = [r.vale for r in grupos["SIXX"]]
        sixx_max, sixx_min = max(seis), min(seis)
    else:
        hallado = _primer_bloque_con(anchos, "SIXX")
        if hallado is not None:
            tabla, idx = hallado
            valores = [v for v in _columna(tabla, idx) if v is not None]
            if valores:
                sixx_max, sixx_min = max(valores), min(valores)
    if "SIYY" in grupos:
        siys = [r.vale for r in grupos["SIYY"]]
        siyy_max, siyy_min = max(siys), min(siys)
    else:
        hallado = _primer_bloque_con(anchos, "SIYY")
        if hallado is not None:
            tabla, idx = hallado
            valores = [v for v in _columna(tabla, idx) if v is not None]
            if valores:
                siyy_max, siyy_min = max(valores), min(valores)
    dx, dx_extraccion = _ultimo_de_bloques(anchos, "DX")
    dy, _ = _ultimo_de_bloques(anchos, "DY")
    if dx is None and "DX" in grupos:
        filas_dx = _filas_max(grupos["DX"]) or grupos["DX"]
        dx = filas_dx[-1].vale
    if dy is None and "DY" in grupos:
        dy = grupos["DY"][-1].vale
    vmis: Optional[float] = None
    if "VMIS" in grupos:
        vmis = max(r.vale for r in grupos["VMIS"])
    else:
        hallado = _primer_bloque_con(anchos, "VMIS")
        if hallado is not None:
            tabla, idx = hallado
            valores = [v for v in _columna(tabla, idx) if v is not None]
            if valores:
                vmis = max(valores)

    def _detalle() -> str:
        texto = "Entradas leídas: " + ", ".join(
            sorted({r.intitule for r in registros})
        )
        if anchos:
            texto += (
                "; cabeceras de los bloques anchos: "
                + " | ".join(", ".join(t.cabecera) for t in anchos)
            )
        return texto

    # Obligatoriedad de las tensiones (A2), salvo extracción pura de
    # desplazamientos: entonces se informan como «s.d.».
    tensiones_sustituibles = siyy_max is None and dx_extraccion
    if sixx_max is None and not tensiones_sustituibles:
        raise TablaError(
            f"en {origen} no hay ninguna entrada con INTITULE que contenga "
            "«sixx»; se esperaban sixx_max y sixx_min. " + _detalle()
        )
    if siyy_max is None and not tensiones_sustituibles:
        raise TablaError(
            f"en {origen} no hay ninguna entrada con INTITULE que contenga "
            "«siyy»; se esperaban siyy_max y siyy_min. " + _detalle()
        )
    return ResultLineal(
        origen=origen,
        formato=_formato_bloques(anchos, registros),
        dx=dx,
        dy=dy,
        siyy_max=siyy_max,
        siyy_min=siyy_min,
        sixx_max=sixx_max,
        sixx_min=sixx_min,
        vmis_max=vmis,
        filas=len(registros) + sum(len(t.filas) for t in anchos),
    )


def _serie_fases(
    instantes: List[float], vales: List[float]
) -> Tuple[float, float, int, int, Optional[float]]:
    """Reparte una serie en las fases de la rampa (S10): máximos de cada
    fase y primer instante con valor > UMBRAL_V2 (inicio de plastificación
    sobre V2, la medida de plastificación; la serie trae solo filas MAX
    de EXTREMA, D2).

    La serie se recorre ordenada por instante: ``IMPR_TABLE`` ya la emite
    ordenada por ``NUME_ORDRE``/``INST``, pero ordenar aquí hace que ``t_crit``
    y el reparto de fases no dependan del orden físico de las filas.
    """
    max_geo = max_sob = 0.0
    n_geo = 0
    n_sob = 0
    critico: Optional[float] = None
    for t, valor in sorted(zip(instantes, vales)):
        if t <= T_GEO:
            max_geo = max(max_geo, valor)
            n_geo += 1
        else:
            max_sob = max(max_sob, valor)
            n_sob += 1
        if critico is None and valor > UMBRAL_V2:
            critico = t
    return max_geo, max_sob, n_geo, n_sob, critico


def _instantes_de_grupo(filas: List[RegistroTidy]) -> Optional[List[float]]:
    """Instantes de un grupo tidy, o None si el grupo no los trae todos."""
    if not filas:
        return None
    if all(r.inst is not None for r in filas):
        return [float(r.inst) for r in filas]  # type: ignore[arg-type]
    if all(r.nume_ordre is not None for r in filas):
        return _t_desde_nume_ordre(
            [float(r.nume_ordre) for r in filas]  # type: ignore[arg-type]
        )
    return None


def _v1_desde_fuentes(
    anchos: List[Tabla], grupos: Dict[str, List[RegistroTidy]]
) -> Tuple[Optional[float], Optional[float], Optional[float]]:
    """Máximo global y por fases de V1 (dilatancia), si está en la tabla.

    En tidy manda el INTITULE v1_max (filas MAX de EXTREMA, D2); en su
    defecto, una columna V1 de los bloques anchos. Si la serie no trae
    instantes, se informa solo el máximo global.
    """
    vales: List[float] = []
    instantes: Optional[List[float]] = None
    if "V1" in grupos:
        filas_v1 = _filas_max(grupos["V1"]) or grupos["V1"]
        vales = [r.vale for r in filas_v1]
        instantes = _instantes_de_grupo(filas_v1)
    else:
        hallado = _primer_bloque_con(anchos, "V1")
        if hallado is not None:
            tabla, idx = hallado
            columna = _columna(tabla, idx)
            if all(v is not None for v in columna):
                vales = [v for v in columna if v is not None]
                instantes = _instantes_ancho(tabla)
    if not vales:
        return None, None, None
    if instantes is not None and len(instantes) == len(vales):
        max_geo, max_sob, _, _, _ = _serie_fases(instantes, vales)
        return max(vales), max_geo, max_sob
    return max(vales), None, None


def _v3_desde_fuentes(
    anchos: List[Tabla], grupos: Dict[str, List[RegistroTidy]]
) -> Tuple[Optional[float], Optional[int]]:
    """Indicador de activación V3: máximo y, en un bloque ancho por nodo e
    instante, número de filas activadas (V3 > 0.5)."""
    if "V3" in grupos:
        vales = [r.vale for r in grupos["V3"]]
        return (max(vales), None) if vales else (None, None)
    hallado = _primer_bloque_con(anchos, "V3")
    if hallado is None:
        return None, None
    tabla, idx = hallado
    valores = [v for v in _columna(tabla, idx) if v is not None]
    if not valores:
        return None, None
    return max(valores), sum(1 for v in valores if v > 0.5)


def analizar_plastico_bloques(
    anchos: List[Tabla], registros: List[RegistroTidy], origen: str
) -> ResultPlastico:
    """Etapa Mohr-Coulomb desde la unión de bloques anchos y tidy (A1/L7).

    La medida de plastificación es V2 (deformación plástica desviadora
    acumulada, HS3-2): es obligatoria y sobre ella se calculan el reparto
    de fases (t <= T_GEO geoestática, t > T_GEO sobrecarga) y el instante
    crítico (primer t con V2 > UMBRAL_V2). V2 sale del INTITULE v2_max
    tidy (filas MAX de EXTREMA, D2) o, en su defecto, de una columna V2
    de los bloques anchos. V1 (dilatancia) y V3 (indicador de activación)
    son opcionales: se informan aparte y no entran en el instante
    crítico. El DX final sale de la extracción ancha (última fila con
    valor, t = 1) o, como reserva, del INTITULE dx_coron tidy.
    """
    grupos = agrupar_tidy(registros, origen) if registros else {}
    instantes: List[float]
    vales_v2: List[float]
    n_nume: Optional[int]
    if "V2" in grupos:
        filas_v2 = _filas_max(grupos["V2"]) or grupos["V2"]
        instantes = instantes_serie(filas_v2, origen)
        vales_v2 = [r.vale for r in filas_v2]
        n_nume = len(
            {r.nume_ordre for r in filas_v2 if r.nume_ordre is not None}
        ) or None
    else:
        hallado = _primer_bloque_con(anchos, "V2")
        if hallado is None:
            mensaje = (
                f"en {origen} no hay ninguna entrada con INTITULE que "
                "contenga «v2»; se esperaba v2_max (variable interna V2 de "
                "Mohr-Coulomb: deformación plástica desviadora acumulada, "
                "U4.51.11 §4.4.9.2; la medida de plastificación es V2, no V1)"
            )
            if registros:
                mensaje += ". Entradas leídas: " + ", ".join(
                    sorted({r.intitule for r in registros})
                )
            if anchos:
                mensaje += ". Cabeceras de los bloques anchos: " + " | ".join(
                    ", ".join(t.cabecera) for t in anchos
                )
            raise TablaError(mensaje)
        tabla, idx = hallado
        instantes = _instantes_ancho(tabla)
        vales_v2 = _columna_numerica_obligatoria(tabla, idx, "V2")
        i_nume = indice_columna(
            tabla, ("NUME_ORDRE",), "NUME_ORDRE", obligatoria=False
        )
        n_nume = None
        if i_nume is not None:
            n_nume = len(
                set(v for v in _columna(tabla, i_nume) if v is not None)
            ) or None
    v2_max_geo, v2_max_sob, n_geo, n_sob, critico = _serie_fases(
        instantes, vales_v2
    )
    v1_max, v1_max_geo, v1_max_sob = _v1_desde_fuentes(anchos, grupos)
    v3_max, v3_activados = _v3_desde_fuentes(anchos, grupos)
    dx_final, _ = _ultimo_de_bloques(anchos, "DX")
    if dx_final is None and "DX" in grupos:
        filas_dx = _filas_max(grupos["DX"]) or grupos["DX"]
        dx_final = filas_dx[-1].vale
    vmis: Optional[float] = None
    if "VMIS" in grupos:
        vmis = max(r.vale for r in grupos["VMIS"])
    else:
        hallado = _primer_bloque_con(anchos, "VMIS")
        if hallado is not None:
            tabla, idx = hallado
            valores = [v for v in _columna(tabla, idx) if v is not None]
            if valores:
                vmis = max(valores)
    return ResultPlastico(
        origen=origen,
        formato=_formato_bloques(anchos, registros),
        dx_final=dx_final,
        instante_critico=critico,
        v2_max_geo=v2_max_geo,
        v2_max_sob=v2_max_sob,
        n_geo=n_geo,
        n_sob=n_sob,
        vmis_max=vmis,
        n_instantes=len(vales_v2),
        n_nume=n_nume,
        v1_max=v1_max,
        v1_max_geo=v1_max_geo,
        v1_max_sob=v1_max_sob,
        v3_max=v3_max,
        v3_activados=v3_activados,
    )


def _instantes_ancho(tabla: Tabla) -> List[float]:
    """Instantes de una tabla ancha: INST literal; NUME_ORDRE con la misma
    conversión t = (n-1)/(N-1) que en tidy, con N = número de NUME_ORDRE
    distintos (A1, D2); sin ninguno, error.
    """
    i_inst = indice_columna(tabla, ("INST",), "instante INST", obligatoria=False)
    i_nume = indice_columna(
        tabla, ("NUME_ORDRE",), "NUME_ORDRE", obligatoria=False
    )
    if i_inst is not None:
        valores = _columna(tabla, i_inst)
        if any(v is None for v in valores):
            raise TablaError(
                f"en {tabla.origen} la columna INST contiene filas sin valor "
                "numérico; sin instante no se puede situar la serie en la "
                "rampa t en [0, 1] ni repartir las fases"
            )
        return [v for v in valores if v is not None]
    if i_nume is not None:
        valores = _columna(tabla, i_nume)
        if any(v is None for v in valores):
            raise TablaError(
                f"en {tabla.origen} la columna NUME_ORDRE contiene filas sin "
                "valor numérico; sin instante no se puede situar la serie en "
                "la rampa t en [0, 1] ni repartir las fases"
            )
        return _t_desde_nume_ordre([v for v in valores if v is not None])
    raise TablaError(
        f"en {tabla.origen} no hay columna de instante (INST ni NUME_ORDRE); "
        "sin ella no se puede situar V2 en la rampa t en [0, 1] ni repartir "
        "las fases geoestática y de sobrecarga"
    )


def analizar_fichero_lineal(ruta: str) -> ResultLineal:
    """Lee y analiza la tabla lineal: bloques anchos y tidy (A1/L7, D1)."""
    anchos, registros = leer_bloques(ruta)
    return analizar_lineal_bloques(anchos, registros, ruta)


def analizar_fichero_plastico(ruta: str) -> ResultPlastico:
    """Lee y analiza la tabla plástica: bloques anchos y tidy (A1/L7, D1)."""
    anchos, registros = leer_bloques(ruta)
    return analizar_plastico_bloques(anchos, registros, ruta)


# ----------------------------------------------------------------------------
# Informe
# ----------------------------------------------------------------------------
def _fmt_pa(valor: float) -> str:
    return f"{valor:.4e} Pa ({valor / 1.0e3:.2f} kPa)"


def _fmt_err(num: float, teo: float) -> str:
    return f"{abs(num - teo) / abs(teo) * 100.0:.2f} %"


def _celda(valor: Optional[float], formato: str = "{:.5e}") -> str:
    return "s.d." if valor is None else formato.format(valor)


def _bloque_teorico(lineas: List[str]) -> None:
    """Tabla limpia teórico / numérico / desvío de las magnitudes de S11."""
    theta = theta_rankine()
    ka = ka_rankine()
    vertice = vertice_traccion()
    lineas.append("  Magnitudes teóricas (Rankine y vértice de tracción del cono):")
    lineas.append("    {:<30s}{:>14s}{:>14s}{:>10s}".format(
        "Magnitud", "Teórico", "Numérico", "Desvío"))
    lineas.append("    {:<30s}{:>14s}{:>14s}{:>10s}".format(
        "theta_teo = 45+phi/2 [°]",
        f"{REF_THETA:.5f}", f"{theta:.5f}", _fmt_err(theta, REF_THETA)))
    lineas.append("    {:<30s}{:>14s}{:>14s}{:>10s}".format(
        "Ka = tan^2(45-phi/2) [-]",
        f"{REF_KA:.5f}", f"{ka:.5f}", _fmt_err(ka, REF_KA)))
    lineas.append("    {:<30s}{:>14s}{:>14s}{:>10s}".format(
        "c/tan(phi) [Pa]",
        f"{REF_VERTICE:.1f}", f"{vertice:.1f}", _fmt_err(vertice, REF_VERTICE)))
    lineas.append(
        f"    theta_teo = {theta:.1f}° ; Ka = {ka:.5f} (= 1/3) ; "
        f"c/tan(phi) = {vertice:.1f} Pa (≈ {vertice / 1.0e3:.2f} kPa)"
    )
    lineas.append(
        "    (el cono solo admite la tracción del vértice: para "
        "sigma = c/tan(phi) el círculo de Mohr pasa por él)"
    )
    lineas.append("")


def _bloque_dx(lineas: List[str], lineal: Optional[ResultLineal],
               plastico: Optional[ResultPlastico]) -> Optional[float]:
    """Comparación DX lineal frente a DX Mohr-Coulomb; devuelve la dif. %."""
    dx_el = lineal.dx if lineal is not None else None
    dx_mc = plastico.dx_final if plastico is not None else None
    dif = (
        diferencia_porcentual(dx_el, dx_mc)
        if dx_el is not None and dx_mc is not None
        else None
    )
    lineas.append("  Desplazamiento horizontal DX de la coronación (nodo coronacion):")
    lineas.append(f"    Lineal elástico    DX_el = {_celda(dx_el)} m")
    lineas.append(f"    Mohr-Coulomb final DX_MC = {_celda(dx_mc)} m")
    if dif is not None:
        lineas.append(
            f"    Diferencia % = (DX_MC - DX_el)/DX_el * 100 = {dif:+.2f} %"
        )
    elif dx_el is not None and dx_el == 0.0:
        lineas.append("    Diferencia %: no definida (DX_el = 0)")
    else:
        lineas.append(
            "    Diferencia %: s.d. (se necesitan las tablas lineal y plástica)"
        )
    lineas.append("")
    return dif


def _bloque_tracciones(lineas: List[str], lineal: Optional[ResultLineal]) -> None:
    """Detección de tracciones irreales en el terreno (A2), no como error."""
    lineas.append(
        "  Tracciones irreales en la etapa elástica (A2: y hacia arriba,"
        " compresión negativa):"
    )
    if lineal is None:
        lineas.append("    s.d. (no se ha facilitado tabla lineal)")
        lineas.append("")
        return
    if lineal.siyy_max is None and lineal.sixx_max is None:
        lineas.append(
            "    s.d. (la tabla lineal no contiene tensiones SIXX/SIYY:"
        )
        lineas.append(
            "    es una extracción de solo desplazamientos de coronacion)."
        )
        lineas.append("")
        return
    vertice = vertice_traccion()
    candidatas: List[Tuple[str, float]] = []
    if lineal.siyy_max is not None:
        lineas.append(f"    SIYY_max = {lineal.siyy_max:+.4e} Pa"
                      + ("  > 0  ->  tracción no física en el terreno"
                         if lineal.siyy_max > 0.0 else "  (compresión)"))
        if lineal.siyy_max > 0.0:
            candidatas.append(("SIYY_max", lineal.siyy_max))
    if lineal.sixx_max is not None:
        lineas.append(f"    SIXX_max = {lineal.sixx_max:+.4e} Pa"
                      + ("  > 0  ->  tracción no física en el terreno"
                         if lineal.sixx_max > 0.0 else "  (compresión)"))
        if lineal.sixx_max > 0.0:
            candidatas.append(("SIXX_max", lineal.sixx_max))
    if candidatas:
        nombre, traccion = max(candidatas, key=lambda par: par[1])
        lineas.append(
            f"    Contraste con el vértice del cono: {nombre} = {traccion:.4e} Pa "
            f"= {traccion / vertice:.2f} x c/tan(phi) ({vertice:.1f} Pa)"
        )
        lineas.append(
            "    Límite de la ley elástica, que admite tracción ilimitada:"
        )
        lineas.append(
            "    no es un error del modelo; motiva la Parte II (Mohr-Coulomb)."
        )
    else:
        lineas.append(
            "    SIYY_max y SIXX_max <= 0: el terreno queda íntegramente en"
            " compresión;"
        )
        lineas.append(
            "    la ley elástica resulta adecuada para este estado de carga."
        )
    lineas.append("")


def _bloque_variables(lineas: List[str], plastico: Optional[ResultPlastico]) -> None:
    """Variables internas de Mohr-Coulomb por fases de la rampa (S10).

    Contrato HS3-2/L6 (U4.51.11 §4.4.9.2): V2 = deformación plástica
    desviadora acumulada, medida de plastificación (análoga a p en
    VMIS_ISOT_LINE): el reparto de fases y el instante crítico se calculan
    sobre V2. V1 = deformación plástica volumétrica (dilatancia): se
    informa aparte, con su máximo y su signo (positiva con ANGDIL > 0),
    y no interviene en el instante crítico. V3 = indicador de activación:
    se informa solo si aparece en la tabla.
    """
    lineas.append(
        "  Variables internas de Mohr-Coulomb (rampa secuencial S10;"
        " U4.51.11 §4.4.9.2):"
    )
    if plastico is None:
        lineas.append("    s.d. (no se ha facilitado tabla plástica)")
        lineas.append("")
        return
    lineas.append(
        "    V2 = deformación plástica desviadora acumulada (medida de"
        " plastificación;"
    )
    lineas.append(
        "         análoga a p en VMIS_ISOT_LINE: la cuña activa se ve en V2):"
    )
    lineas.append(
        f"    Fase geoestática  (t <= {T_GEO:.2f}): V2_max = "
        f"{plastico.v2_max_geo:.6e}   ({plastico.n_geo} instantes)"
    )
    lineas.append(
        f"    Fase sobrecarga   (t >  {T_GEO:.2f}): V2_max = "
        f"{plastico.v2_max_sob:.6e}   ({plastico.n_sob} instantes)"
    )
    if plastico.v2_max_geo > TOL_ABS_CERO:
        cociente = plastico.v2_max_sob / plastico.v2_max_geo
        lineas.append(
            f"    Cociente V2_sobrecarga / V2_geoestatica = {cociente:.3f}"
        )
    else:
        lineas.append(
            "    Cociente V2_sobrecarga / V2_geoestatica = infinito "
            "(V2 nula bajo peso propio)"
        )
    if plastico.instante_critico is not None:
        t = plastico.instante_critico
        fase = "geoestática" if t <= T_GEO else "sobrecarga"
        lineas.append(
            f"    Primer instante con V2 > {UMBRAL_V2:.1e}: t = {t:.5f} "
            f"(fase de {fase})"
        )
    else:
        lineas.append(
            f"    Ningún instante supera V2 > {UMBRAL_V2:.1e}: "
            "no se detecta plastificación"
        )
    if plastico.v1_max is not None:
        lineas.append(
            "    V1 = deformación plástica volumétrica (dilatancia; no "
            "interviene en el t_crit):"
        )
        linea_v1 = f"      V1_max = {plastico.v1_max:.6e}"
        if plastico.v1_max_geo is not None and plastico.v1_max_sob is not None:
            linea_v1 += (
                f"   (geoestática: {plastico.v1_max_geo:.6e} ; "
                f"sobrecarga: {plastico.v1_max_sob:.6e})"
            )
        lineas.append(linea_v1)
        if plastico.v1_max > TOL_ABS_CERO:
            lineas.append(
                f"      Positiva tras t_crit, coherente con ANGDIL = {PSI:.1f}° "
                "> 0 (flujo no asociado: el suelo dilata al cortar)."
            )
        elif plastico.v1_max < -TOL_ABS_CERO:
            lineas.append(
                "      Negativa (contractancia), señal inusual con "
                f"ANGDIL = {PSI:.1f}° > 0; conviene revisarla."
            )
        else:
            lineas.append("      Nula: sin deformación plástica volumétrica.")
    if plastico.v3_max is not None:
        if plastico.v3_activados is not None:
            lineas.append(
                "    V3 = indicador de activación: nodos activados = "
                f"{plastico.v3_activados} de {plastico.n_instantes} filas "
                "(V3 > 0.5)."
            )
        elif plastico.v3_max >= 0.5:
            lineas.append(
                "    V3 = indicador de activación: V3_max = "
                f"{plastico.v3_max:.0f} — hay puntos del suelo con la "
                "plastificación activa."
            )
        else:
            lineas.append(
                "    V3 = indicador de activación: V3_max = "
                f"{plastico.v3_max:.0f} — ningún punto activado."
            )
    lineas.append("")


def _bloque_empujes_clasicos(
    lineas: List[str],
    perfil_tr_el: Optional[ResultPerfilTrasdos],
    perfil_tr_mc: Optional[ResultPerfilTrasdos],
    perfil_ba_el: Optional[ResultPerfilBase],
    perfil_ba_mc: Optional[ResultPerfilBase],
) -> None:
    """Contraste de los empujes integrados contra las aproximaciones clásicas."""
    ref = referencias_empujes_clasicos(H_MURO)
    lineas.append(
        "  Evaluación de las aproximaciones clásicas de empuje (H = 6.0 m, q = 20 kPa):"
    )
    lineas.append(
        "    Coeficientes: Ka = {:.4f} (theta_a = {:.1f}°) ; K_el = {:.4f} ; "
        "K0 = {:.4f} ; Kp = {:.4f} (theta_p = {:.1f}°)".format(
            ref.ka, ref.theta_a, ref.k_el, ref.k0, ref.kp, ref.theta_p
        )
    )
    lineas.append(
        "    Grieta de tracción (c = 15 kPa): z0(sin q) = {:.3f} m ; "
        "z0(con q) = {:.3f} m ; sigma_ha(H) = {:.2f} kPa".format(
            ref.z0_sin_q_m, ref.z0_con_q_m, ref.sigma_ha_base_kpa
        )
    )
    lineas.append("")
    lineas.append(
        "    {:<34s}{:>12s}{:>10s}{:>10s}".format(
            "Modelo / aproximación", "E_h [kN/m]", "y_E [m]", "K_eq [-]"
        )
    )
    fmt_f = "    {:<34s}{:>12.2f}{:>10s}{:>10.4f}"
    lineas.append(
        fmt_f.format(
            "Rankine activo cohesivo (neto)",
            ref.ea_coh_net_kn,
            "—",
            ref.ea_coh_net_kn / ref.e_vertical_kn,
        )
    )
    lineas.append(
        fmt_f.format(
            "Rankine activo cohesivo (comp.)",
            ref.ea_coh_comp_kn,
            f"{ref.ye_coh_m:.3f}",
            ref.ea_coh_comp_kn / ref.e_vertical_kn,
        )
    )
    lineas.append(
        fmt_f.format(
            "Rankine activo granular (c = 0)",
            ref.ea_gran_kn,
            f"{ref.ye_gran_m:.3f}",
            ref.ka,
        )
    )
    lineas.append(
        fmt_f.format(
            "Elástico confinado (K_el)",
            ref.e_el_kn,
            f"{ref.ye_gran_m:.3f}",
            ref.k_el,
        )
    )
    lineas.append(
        fmt_f.format(
            "Reposo Jaky (K0 = 1 - sin phi)",
            ref.e_0_kn,
            f"{ref.ye_gran_m:.3f}",
            ref.k0,
        )
    )
    if perfil_tr_el is not None or perfil_tr_mc is not None:
        ref_s = referencias_empujes_clasicos(H_SUELO_TRASDOS)
        lineas.append("")
        lineas.append(
            "    El corte x = 1.85 m mide el empuje sobre el fuste: solo cuenta el suelo,"
        )
        lineas.append(
            f"    y > {Y_TALON_SUP:.1f} m (por debajo atraviesa el talón). Referencias sobre la"
        )
        lineas.append(
            f"    altura de suelo contra el fuste, h = {H_SUELO_TRASDOS:.1f} m "
            "(y_E desde la cara del talón):"
        )
        lineas.append(
            fmt_f.format(
                "Rankine activo cohesivo (comp.)",
                ref_s.ea_coh_comp_kn,
                f"{ref_s.ye_coh_m:.3f}",
                ref_s.ea_coh_comp_kn / ref_s.e_vertical_kn,
            )
        )
        lineas.append(
            fmt_f.format(
                "Rankine activo granular (c = 0)",
                ref_s.ea_gran_kn,
                f"{ref_s.ye_gran_m:.3f}",
                ref_s.ka,
            )
        )
        lineas.append(
            fmt_f.format(
                "Elástico confinado (K_el)", ref_s.e_el_kn, f"{ref_s.ye_gran_m:.3f}", ref_s.k_el
            )
        )
        lineas.append(
            fmt_f.format(
                "Reposo Jaky (K0 = 1 - sin phi)", ref_s.e_0_kn, f"{ref_s.ye_gran_m:.3f}", ref_s.k0
            )
        )
    if perfil_tr_el is not None:
        lineas.append(
            fmt_f.format(
                "MEF elástico lineal (x=1.85 m)",
                perfil_tr_el.eh_comp_kn,
                f"{perfil_tr_el.ye_m:.3f}",
                perfil_tr_el.k_eq,
            )
        )
    if perfil_tr_mc is not None:
        lineas.append(
            fmt_f.format(
                "MEF Mohr-Coulomb (x=1.85 m)",
                perfil_tr_mc.eh_comp_kn,
                f"{perfil_tr_mc.ye_m:.3f}",
                perfil_tr_mc.k_eq,
            )
        )
    if perfil_tr_el is not None or perfil_tr_mc is not None:
        lineas.append("")
        for nombre, perf in (
            ("Elástico lineal", perfil_tr_el),
            ("Mohr-Coulomb   ", perfil_tr_mc),
        ):
            if perf is None:
                continue
            k_str = (
                f"K(y) medio = {perf.k_perfil_medio:.3f} "
                f"(rango [{perf.k_perfil_min:.3f}, {perf.k_perfil_max:.3f}])"
                if perf.k_perfil_medio is not None
                else "K(y): s.d."
            )
            lineas.append(
                f"    {nombre}: E_h,comp = {perf.eh_comp_kn:.2f} kN/m "
                f"(E_h,neto = {perf.eh_neto_kn:.2f} kN/m; {perf.n_puntos} puntos en "
                f"y = {perf.y_min:.2f}-{perf.y_max:.2f} m), "
                f"y_E = {perf.ye_m:.3f} m ({perf.ye_rel:.3f} h), {k_str}"
            )
            if perf.k_muestras:
                muestras_txt = ", ".join(
                    f"K(y={y:.1f}m)={k:.3f}" for y, k in perf.k_muestras
                )
                lineas.append(f"      Muestras K(y) = SIXX/SIYY: {muestras_txt}")
            if perf.v2_max is not None:
                lineas.append(
                    f"      En el trasdós: V2_max = {perf.v2_max:.4e} ; "
                    f"tramo en tracción = {perf.altura_traccion_m:.2f} m"
                )
        lineas.append(
            "    Interpretación física: K(y) = SIXX/SIYY no es comparable con Ka: a "
            "5 cm del hormigón, SIYY nodal (SIGM_NOEU promedia los elementos de "
            "hormigón y de suelo que comparten nodo, y SIYY no es continua a "
            "través de una interfaz vertical) vale varias veces gamma*z + q. Las "
            "desviaciones de E_h frente a Rankine se explican por (i) la "
            "cohesión c = 15 kPa, que reduce el empuje en la zona superior, (ii) "
            "el relleno, que asienta más que el muro y se apoya en el trasdós por "
            "cortante, y (iii) en Mohr-Coulomb, la plastificación que limita la "
            "tracción al vértice del cono (siempre muy por debajo del límite "
            "pasivo Kp = 3.00)."
        )
    if perfil_ba_el is not None or perfil_ba_mc is not None:
        lineas.append("")
        lineas.append("  Perfil de presiones bajo la zapata (y = -0.85 m, x en [0.0, 4.2] m):")
        for nombre, pb in (
            ("Elástico lineal", perfil_ba_el),
            ("Mohr-Coulomb   ", perfil_ba_mc),
        ):
            if pb is None:
                continue
            extra_v2 = f" ; V2_max = {pb.v2_max:.4e}" if pb.v2_max is not None else ""
            lineas.append(
                f"    {nombre}: R_v = {pb.rv_kn:.2f} kN/m ; e = {pb.excentricidad_m:+.3f} m ; "
                f"q_max = {pb.q_max_kpa:.1f} kPa ; q_min = {pb.q_min_kpa:.1f} kPa{extra_v2}"
            )
    lineas.append("")


def construir_informe(
    lineal: Optional[ResultLineal],
    plastico: Optional[ResultPlastico],
    etiqueta: str,
    perfil_tr_el: Optional[ResultPerfilTrasdos] = None,
    perfil_tr_mc: Optional[ResultPerfilTrasdos] = None,
    perfil_ba_el: Optional[ResultPerfilBase] = None,
    perfil_ba_mc: Optional[ResultPerfilBase] = None,
) -> str:
    """Informe legible con las tablas teórico / numérico / diferencia (S11)."""
    sep = "-" * 78
    lineas: List[str] = []
    lineas.append(sep)
    lineas.append(
        "  Práctica 2: muro en ménsula — elástico lineal frente a Mohr-Coulomb"
    )
    lineas.append(f"  Origen de los datos: {etiqueta}")
    lineas.append(sep)
    lineas.append("  Parámetros SI (S4/S5):")
    lineas.append(
        "    hormigón: E = {:.3e} Pa ; nu = {:.2f} ; rho = {:.0f} kg/m3".format(
            E_H, NU_H, RHO_H))
    lineas.append(
        "    suelo   : E = {:.3e} Pa ; nu = {:.2f} ; rho = {:.0f} kg/m3".format(
            E_S, NU_S, RHO_S))
    lineas.append(
        "              c = {:.3e} Pa ; phi = {:.1f}° ; psi = {:.1f}° "
        "(flujo no asociado)".format(COH, PHI, PSI))
    lineas.append(
        "    g = {:.2f} m/s2 ; q_sup = {:.3e} N/m".format(G, Q_SUP))
    lineas.append(
        "    geometría: x en [{:.1f}, {:.1f}] m ; cimentación y en "
        "[{:.1f}, 0.0] m ; H_muro = {:.1f} m".format(X_MIN, X_MAX, Y_CIM, H_MURO))
    lineas.append("")
    _bloque_teorico(lineas)
    _bloque_empujes_clasicos(
        lineas, perfil_tr_el, perfil_tr_mc, perfil_ba_el, perfil_ba_mc
    )
    _bloque_dx(lineas, lineal, plastico)
    _bloque_tracciones(lineas, lineal)
    _bloque_variables(lineas, plastico)
    lineas.append("  Tablas leídas:")
    if lineal is not None:
        lineas.append(
            f"    lineal   ({lineal.origen}) [{lineal.formato}]: "
            f"{lineal.filas} filas"
        )
        lineas.append(f"      DY coronación = {_celda(lineal.dy)} m")
        if lineal.vmis_max is not None:
            lineas.append(f"      VMIS máx = {_fmt_pa(lineal.vmis_max)}")
    else:
        lineas.append("    lineal: s.d.")
    if plastico is not None:
        lineas.append(
            f"    plástico ({plastico.origen}) [{plastico.formato}]: "
            f"{plastico.n_instantes} instantes"
        )
        if plastico.n_nume is not None:
            lineas.append(
                f"      instantes: N = {plastico.n_nume:.0f} NUME_ORDRE "
                "distintos (serie V2 sobre las filas MAX de EXTREMA)"
            )
        if plastico.vmis_max is not None:
            lineas.append(f"      VMIS máx = {_fmt_pa(plastico.vmis_max)}")
    else:
        lineas.append("    plástico: s.d.")
    lineas.append(sep)
    return "\n".join(lineas)


# ----------------------------------------------------------------------------
# Modo demo: tablas sintéticas coherentes y auto-comprobación
# ----------------------------------------------------------------------------
def _csv_sintetico_lineal() -> str:
    """Texto CSV sintético de la etapa elástica (contrato real A1/L7).

    Imita lo que emite muro_lineal.comm en una sola unidad (D1): bloque
    tidy de EXTREMA con el par MAX/MIN por INTITULE (un único instante,
    NUME_ORDRE = 1: sixx_max, sixx_min, siyy_max, siyy_min y vmis_max,
    cada tag con sus dos filas) y, al final, bloque ancho de EXTRACTION
    de coronacion (una fila, con INST). Datos sintéticos, no numéricos:
    el SIYY máximo es positivo (tracción no física, A2) y queda por
    debajo del vértice c/tan(phi) ≈ 25980.8 Pa.
    """
    lineas = ["INTITULE,NUME_ORDRE,EXTREMA,VALE"]
    for intitule, vmax, vmin in (
        ("sixx_max", DEMO_SIXX_MAX, DEMO_SIXX_MIN),
        ("sixx_min", DEMO_SIXX_MAX, DEMO_SIXX_MIN),
        ("siyy_max", DEMO_SIYY_MAX, DEMO_SIYY_MIN),
        ("siyy_min", DEMO_SIYY_MAX, DEMO_SIYY_MIN),
        ("vmis_max", DEMO_VMIS_EL, DEMO_VMIS_EL * 0.2),
    ):
        lineas.append(f"{intitule},1,MAX,{vmax:.6e}")
        lineas.append(f"{intitule},1,MIN,{vmin:.6e}")
    lineas.append(
        "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,INST,ABSC_CURV,"
        "COOR_X,COOR_Y,COOR_Z,DX,DY"
    )
    lineas.append(
        f"coronacion,N1,DEPL,DEPL,1,1.00000,0.0,1.2,6.0,0.0,"
        f"{DEMO_DX_EL:.6e},{DEMO_DY_EL:.6e}"
    )
    return "\n".join(lineas) + "\n"


def _csv_sintetico_plastico(n: int = DEMO_N_INSTANTES) -> str:
    """Texto CSV sintético de la etapa Mohr-Coulomb (contrato real A1/L7).

    Imita lo que emite muro_mohr_coulomb.comm en una sola unidad (D1):
    primero el bloque tidy de EXTREMA con el par MAX/MIN por instante
    (n instantes -> 2n filas por INTITULE: vmis_max, v1_max, v2_max y
    v3_max) y, al final, el bloque ancho de EXTRACTION de coronacion
    (una fila por instante, con INST y las columnas ABSC_CURV/COOR_*).
    Como en el cálculo real, V2 (plastificación acumulada) aparece ya en la
    fase geoestática, con primer valor positivo en el instante 3
    (t = 2/20 = 0.10), y sigue creciendo en la sobrecarga; V1 (dilatancia)
    arranca con V2 y crece a razón sin(psi) de V2 (flujo no asociado); V3
    pasa de 0 a 1 en el mismo instante; las filas MIN traen el mínimo por
    instante (0 en V1/V2/V3, vmis*0.2 en VMIS). DX de coronación es positivo
    (hacia el relleno): sube con el peso propio y baja con la sobrecarga.
    Datos sintéticos, no numéricos.
    """
    lineas = ["INTITULE,NUME_ORDRE,EXTREMA,VALE"]
    for k in range(1, n + 1):
        t = (k - 1.0) / (n - 1.0)
        plastificada = max(0.0, t - DEMO_T_ELASTICO)
        v2 = plastificada * DEMO_V2_PENDIENTE
        v1 = plastificada * DEMO_V1_PENDIENTE
        v3 = 1.0 if plastificada > 0.0 else 0.0
        vmis = 8.0e5 + 1.4e6 * t
        for intitule, vmax, vmin in (
            ("vmis_max", vmis, vmis * 0.2),
            ("v1_max", v1, 0.0),
            ("v2_max", v2, 0.0),
            ("v3_max", v3, 0.0),
        ):
            lineas.append(f"{intitule},{k},MAX,{vmax:.6e}")
            lineas.append(f"{intitule},{k},MIN,{vmin:.6e}")
    lineas.append(
        "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,INST,ABSC_CURV,"
        "COOR_X,COOR_Y,COOR_Z,DX,DY"
    )
    for k in range(1, n + 1):
        t = (k - 1.0) / (n - 1.0)
        if t <= T_GEO:
            dx = DEMO_DX_GEO * (t / T_GEO)
            dy = DEMO_DY_EL * 0.92 * (t / T_GEO)
        else:
            frac = (t - T_GEO) / (1.0 - T_GEO)
            dx = DEMO_DX_GEO + (DEMO_DX_MC - DEMO_DX_GEO) * frac
            dy = DEMO_DY_EL * (0.92 + 0.10 * frac)
        lineas.append(
            f"coronacion,N1,DEPL,DEPL,{k},{t:.5f},0.0,1.2,6.0,0.0,"
            f"{dx:.6e},{dy:.6e}"
        )
    return "\n".join(lineas) + "\n"


def _csv_sintetico_trasdos(es_mc: bool, n_puntos: int = 31) -> str:
    """Perfil sintético del trasdós (x = 1.85 m, y en [0, 6] m, multibloque).

    Como en el corte real, los puntos con y <= Y_TALON_SUP caen en el
    hormigón del talón: llevan tensiones de flexión de la zapata (aquí una
    tracción horizontal de 150 kPa) que el análisis debe descartar.
    """
    gam = gamma_suelo()
    kel = k_elastico()
    ka = ka_rankine()
    et = "mc" if es_mc else "el"
    ys = [H_MURO * i / (n_puntos - 1) for i in range(n_puntos)]
    lineas = ["INTITULE,ABSC_CURV,COOR_X,COOR_Y,SIXX,SIYY,SIXY"]
    v_rows: List[Tuple[float, float, float, float]] = []
    for y in ys:
        z = H_MURO - y  # profundidad desde la coronación del relleno
        sigma_v = -(gam * z + Q_SUP)
        en_talon = y <= Y_TALON_SUP + TOL_COTA
        if en_talon:
            sigma_h = 1.5e5  # flexión del hormigón del talón: no es empuje
        elif not es_mc:
            # Elástico lineal: relación lateral cercana a K_el con ligero
            # alivio por flexión del fuste en coronación
            k_loc = kel * (0.88 + 0.10 * (z / H_MURO))
            sigma_h = k_loc * sigma_v
        else:
            # Mohr-Coulomb: plastificación parcial y efecto cohesivo en la zona
            # superior; empuje comprendido entre Rankine cohesivo y granular
            p_raw = (ka * 1.15) * (gam * z + Q_SUP) - 0.55 * 2.0 * COH * math.sqrt(ka)
            sigma_h = -max(0.0, p_raw)
        tau = 0.08 * sigma_h
        lineas.append(
            f"perfil_trasdos_{et}_sigm,{y:.6f},1.850000,{y:.6f},"
            f"{sigma_h:.6e},{sigma_v:.6e},{tau:.6e}"
        )
        if es_mc:
            v2 = 0.0 if en_talon else 2.4e-3 * max(0.0, 1.0 - abs(y - 2.0) / 3.0)
            v1 = math.sin(math.radians(PSI)) * v2
            v3 = 1.0 if v2 > 1.0e-5 else 0.0
            v_rows.append((y, v1, v2, v3))
    if es_mc:
        lineas.append("INTITULE,ABSC_CURV,COOR_X,COOR_Y,V1,V2,V3")
        for y, v1, v2, v3 in v_rows:
            lineas.append(
                f"perfil_trasdos_mc_vari,{y:.6f},1.850000,{y:.6f},"
                f"{v1:.6e},{v2:.6e},{v3:.1f}"
            )
    return "\n".join(lineas) + "\n"


def _csv_sintetico_base(es_mc: bool, n_puntos: int = 25) -> str:
    """Perfil sintético bajo la zapata (y = -0.85 m, x en [0, 4.2] m)."""
    b_zap = 4.2
    et = "mc" if es_mc else "el"
    xs = [b_zap * i / (n_puntos - 1) for i in range(n_puntos)]
    lineas = ["INTITULE,ABSC_CURV,COOR_X,COOR_Y,SIYY,SIXY"]
    v2_rows: List[Tuple[float, float]] = []
    for x in xs:
        xi = x / b_zap  # 0 en puntera, 1 en talón
        # Como en el cálculo real: presión casi uniforme con el máximo hacia
        # el talón (resultante excéntrica hacia el relleno) y cortante
        # máximo bajo la puntera.
        q_pres = (107.0e3 + 21.0e3 * xi) if not es_mc else (114.0e3 + 14.0e3 * xi)
        siyy = -q_pres
        sixy = -(9.0e3 + 32.0e3 * (1.0 - xi) ** 2)
        lineas.append(
            f"perfil_base_{et}_sigm,{x:.6f},{x:.6f},-0.850000,{siyy:.6e},{sixy:.6e}"
        )
        if es_mc:
            v2 = 3.2e-3 * max(0.0, (1.0 - xi / 0.45)) ** 1.5
            v2_rows.append((x, v2))
    if es_mc:
        lineas.append("INTITULE,ABSC_CURV,COOR_X,COOR_Y,V2")
        for x, v2 in v2_rows:
            lineas.append(
                f"perfil_base_mc_vari,{x:.6f},{x:.6f},-0.850000,{v2:.6e}"
            )
    return "\n".join(lineas) + "\n"


def autochequeo(
    lineal: ResultLineal,
    plastico: ResultPlastico,
    perfil_tr_el: Optional[ResultPerfilTrasdos] = None,
    perfil_tr_mc: Optional[ResultPerfilTrasdos] = None,
) -> List[str]:
    """Compara las magnitudes de referencia con las obtenidas en la demo."""
    ref = referencias_empujes_clasicos(H_MURO)
    dif = (
        diferencia_porcentual(lineal.dx, plastico.dx_final)
        if lineal.dx is not None and plastico.dx_final is not None
        else None
    )
    t_crit = plastico.instante_critico
    comprobaciones = [
        ("theta_teo = 45 + phi/2", theta_rankine(), REF_THETA),
        ("theta_pasivo = 45 - phi/2", theta_pasivo(), REF_THETA_P),
        ("Ka = tan^2(45 - phi/2)", ka_rankine(), REF_KA),
        ("K_el = nu/(1 - nu)", k_elastico(), REF_KEL),
        ("K0 = 1 - sin(phi)", k0_jaky(), REF_K0),
        ("Kp = tan^2(45 + phi/2)", kp_rankine(), REF_KP),
        ("c/tan(phi) (vértice de tracción)", vertice_traccion(), REF_VERTICE),
        ("E_a,gran (kN/m)", ref.ea_gran_kn, REF_EA_GRAN),
        ("y_E,gran (m)", ref.ye_gran_m, REF_YE_GRAN),
        ("E_el (kN/m)", ref.e_el_kn, REF_E_EL),
        ("E_0 (kN/m)", ref.e_0_kn, REF_E_0),
        ("z0 sin q (m)", ref.z0_sin_q_m, REF_Z0_SIN_Q),
        ("z0 con q (m)", ref.z0_con_q_m, REF_Z0_CON_Q),
        ("sigma_ha(H) (kPa)", ref.sigma_ha_base_kpa, REF_SHA_BASE),
        ("E_a,coh,comp (kN/m)", ref.ea_coh_comp_kn, REF_EA_COH_COMP),
        ("y_E,coh (m)", ref.ye_coh_m, REF_YE_COH),
        ("E_a,coh,net (kN/m)", ref.ea_coh_net_kn, REF_EA_COH_NET),
        (
            "t_crit (primer V2 > umbral)",
            t_crit if t_crit is not None else math.nan,
            REF_TCRIT,
        ),
        (
            "diferencia DX (MC frente a lineal), %",
            dif if dif is not None else math.nan,
            REF_DIF_DX,
        ),
    ]
    problemas: List[str] = []
    for nombre, obtenido, referencia in comprobaciones:
        if math.isnan(obtenido):
            problemas.append(f"{nombre}: no se ha podido calcular")
            continue
        desvio = abs(obtenido - referencia) / abs(referencia)
        if desvio > TOL_REL_AUTO:
            problemas.append(
                f"{nombre}: obtenido {obtenido:.6e}, referencia "
                f"{referencia:.6e} (desvío relativo {desvio:.2e} > "
                f"{TOL_REL_AUTO:.0e})"
            )
    if plastico.v2_max_geo <= TOL_ABS_CERO:
        problemas.append(
            "reparto de fases: V2_max en geoestática nula (el peso propio "
            "ya plastifica: debería ser positiva)"
        )
    if plastico.v2_max_sob <= TOL_ABS_CERO:
        problemas.append(
            "reparto de fases: V2_max en sobrecarga nula (debería ser positiva)"
        )
    if plastico.v2_max_sob <= plastico.v2_max_geo:
        problemas.append(
            "fase dominante: la de sobrecarga no domina la plastificación (V2)"
        )
    if plastico.v1_max is None:
        problemas.append("dilatancia: V1 no está en la tabla sintética")
    elif plastico.v1_max_geo is None or plastico.v1_max_sob is None:
        problemas.append("dilatancia: no se ha podido repartir V1 por fases")
    else:
        if plastico.v1_max_geo <= TOL_ABS_CERO:
            problemas.append(
                "dilatancia: V1_max en geoestática nula (debería activar "
                "junto a V2, tras t_crit)"
            )
        if plastico.v1_max_sob <= TOL_ABS_CERO:
            problemas.append(
                "dilatancia: V1 nula tras t_crit (debería ser positiva con "
                f"ANGDIL = {PSI:.1f}° > 0)"
            )
    if perfil_tr_el is not None and perfil_tr_mc is not None:
        ref_s = referencias_empujes_clasicos(H_SUELO_TRASDOS)
        if not (ref_s.ea_coh_comp_kn < perfil_tr_mc.eh_comp_kn
                < perfil_tr_el.eh_comp_kn < ref_s.e_0_kn):
            problemas.append(
                "jerarquía de empujes sintéticos inconsistente: se espera "
                "E_a,coh < E_h,MC < E_h,el < E_0 (h = altura de suelo del fuste)"
            )
    return problemas


def modo_demo() -> int:
    """Demostración completa con datos y perfiles sintéticos; devuelve 0."""
    with tempfile.TemporaryDirectory(prefix="postproceso_p02_demo_") as tmp:
        d = Path(tmp)
        ruta_lineal = d / "demo_lineal.csv"
        ruta_plastico = d / "demo_plastico.csv"
        ruta_tr_el = d / "perfil_trasdos_lineal.csv"
        ruta_tr_mc = d / "perfil_trasdos_mc.csv"
        ruta_ba_el = d / "perfil_base_lineal.csv"
        ruta_ba_mc = d / "perfil_base_mc.csv"
        ruta_lineal.write_text(_csv_sintetico_lineal(), encoding="utf-8")
        ruta_plastico.write_text(_csv_sintetico_plastico(), encoding="utf-8")
        ruta_tr_el.write_text(_csv_sintetico_trasdos(False), encoding="utf-8")
        ruta_tr_mc.write_text(_csv_sintetico_trasdos(True), encoding="utf-8")
        ruta_ba_el.write_text(_csv_sintetico_base(False), encoding="utf-8")
        ruta_ba_mc.write_text(_csv_sintetico_base(True), encoding="utf-8")

        lineal = analizar_fichero_lineal(str(ruta_lineal))
        plastico = analizar_fichero_plastico(str(ruta_plastico))
        perfil_tr_el = analizar_perfil_trasdos(leer_perfil_trasdos(str(ruta_tr_el)))
        perfil_tr_mc = analizar_perfil_trasdos(leer_perfil_trasdos(str(ruta_tr_mc)))
        perfil_ba_el = analizar_perfil_base(leer_perfil_base(str(ruta_ba_el)))
        perfil_ba_mc = analizar_perfil_base(leer_perfil_base(str(ruta_ba_mc)))
    lineal.origen = "demo_sintetico_lineal"
    plastico.origen = "demo_sintetico_plastico"
    perfil_tr_el.origen = "demo_perfil_trasdos_lineal"
    perfil_tr_mc.origen = "demo_perfil_trasdos_mc"
    perfil_ba_el.origen = "demo_perfil_base_lineal"
    perfil_ba_mc.origen = "demo_perfil_base_mc"

    print(
        construir_informe(
            lineal,
            plastico,
            "datos sintéticos (modo demo, no numéricos)",
            perfil_tr_el=perfil_tr_el,
            perfil_tr_mc=perfil_tr_mc,
            perfil_ba_el=perfil_ba_el,
            perfil_ba_mc=perfil_ba_mc,
        )
    )
    problemas = autochequeo(lineal, plastico, perfil_tr_el, perfil_tr_mc)
    if problemas:
        for problema in problemas:
            print(
                f"postproceso_p02: ERROR de auto-comprobación: {problema}",
                file=sys.stderr,
            )
        return 1
    t_crit = plastico.instante_critico
    print(
        "  Auto-comprobación interna (tolerancia relativa "
        f"{TOL_REL_AUTO:.0e}): 19/19 magnitudes clásicas y de referencia "
        "reproducidas; reparto de fases verificado sobre V2"
        + (
            f" (V2 positiva ya en la geoestática y mayor al final de la "
            f"sobrecarga; primer V2 > umbral en t = {t_crit:.5f}; V1 "
            "dilatancia positiva tras t_crit; jerarquía de empujes verificada)."
            if t_crit is not None
            else "."
        )
    )
    return 0


# ----------------------------------------------------------------------------
# Interfaz de línea de comandos
# ----------------------------------------------------------------------------
def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Postproceso de la Práctica 2 (muro en ménsula): contraste de "
            "aproximaciones clásicas de empuje (Rankine cohesivo/granular, "
            "K_el, K0, Kp), vértice de tracción de Mohr-Coulomb, comparación "
            "de DX de coronación, tracciones irreales y fases de plastificación "
            "(V2/V1). Librería estándar de Python 3, sin dependencias externas."
        )
    )
    parser.add_argument(
        "--lineal",
        metavar="FICHERO",
        help="tabla CSV de IMPR_TABLE generada por muro_lineal.comm "
        "(formato ancho o tidy, detectado automáticamente)",
    )
    parser.add_argument(
        "--plastico",
        metavar="FICHERO",
        help="tabla CSV de IMPR_TABLE generada por muro_mohr_coulomb.comm "
        "(formato ancho o tidy, detectado automáticamente)",
    )
    parser.add_argument(
        "--perfil-trasdos-lineal",
        metavar="FICHERO",
        help="CSV de MACR_LIGN_COUPE en el trasdós (perfil_trasdos_lineal.csv)",
    )
    parser.add_argument(
        "--perfil-trasdos-mc",
        metavar="FICHERO",
        help="CSV de MACR_LIGN_COUPE en el trasdós (perfil_trasdos_mc.csv)",
    )
    parser.add_argument(
        "--perfil-base-lineal",
        metavar="FICHERO",
        help="CSV de MACR_LIGN_COUPE bajo la zapata (perfil_base_lineal.csv)",
    )
    parser.add_argument(
        "--perfil-base-mc",
        metavar="FICHERO",
        help="CSV de MACR_LIGN_COUPE bajo la zapata (perfil_base_mc.csv)",
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        help="ejecuta una demostración completa con datos y perfiles sintéticos "
        "realistas (CSV temporales borrados al salir) y devuelve el código 0",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _parser().parse_args(argv)
    try:
        if args.demo:
            return modo_demo()
        entradas = (
            args.lineal,
            args.plastico,
            args.perfil_trasdos_lineal,
            args.perfil_trasdos_mc,
            args.perfil_base_lineal,
            args.perfil_base_mc,
        )
        if not any(entradas):
            print(
                "postproceso_p02: no se ha indicado ninguna acción; use "
                "--lineal FICHERO, --plastico FICHERO, --perfil-trasdos-* "
                "o --demo (véase --help).",
                file=sys.stderr,
            )
            return 2
        lineal = analizar_fichero_lineal(args.lineal) if args.lineal else None
        plastico = (
            analizar_fichero_plastico(args.plastico) if args.plastico else None
        )
        perfil_tr_el = (
            analizar_perfil_trasdos(leer_perfil_trasdos(args.perfil_trasdos_lineal))
            if args.perfil_trasdos_lineal
            else None
        )
        perfil_tr_mc = (
            analizar_perfil_trasdos(leer_perfil_trasdos(args.perfil_trasdos_mc))
            if args.perfil_trasdos_mc
            else None
        )
        perfil_ba_el = (
            analizar_perfil_base(leer_perfil_base(args.perfil_base_lineal))
            if args.perfil_base_lineal
            else None
        )
        perfil_ba_mc = (
            analizar_perfil_base(leer_perfil_base(args.perfil_base_mc))
            if args.perfil_base_mc
            else None
        )
    except (TablaError, OSError) as exc:
        print(f"postproceso_p02: ERROR: {exc}", file=sys.stderr)
        return 2
    except Exception as exc:  # nunca traceback, ni siquiera para lo inesperado
        print(
            f"postproceso_p02: ERROR inesperado ({type(exc).__name__}): {exc}",
            file=sys.stderr,
        )
        return 2
    origen = " + ".join(ruta for ruta in entradas if ruta)
    print(
        construir_informe(
            lineal,
            plastico,
            etiqueta=origen,
            perfil_tr_el=perfil_tr_el,
            perfil_tr_mc=perfil_tr_mc,
            perfil_ba_el=perfil_ba_el,
            perfil_ba_mc=perfil_ba_mc,
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
