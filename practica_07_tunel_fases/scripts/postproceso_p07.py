# -*- coding: utf-8 -*-
"""Postproceso analitico y verificacion CSV de la Practica 7 (tunel por fases).

Sin dependencias externas (unicamente biblioteca estandar de Python 3).
Calcula el "numero gordo" exacto para las cuatro etapas de la practica:
  1) Solucion elastica de Kirsch (convergencia y tension circunferencial);
  2) Curva caracteristica del terreno (Mohr-Coulomb no asociado, psi = 10 deg,
     radio plastico Rp y convergencia exacta de Salencon/Panet vs Duncan-Fama);
  3) Rigidez de anillo cerrado (Lame grueso y membrana delgada) e interseccion
     de equilibrio convergencia-confinamiento para revestimiento inmediato
     (lambda_0 = 0.00) y diferido (lambda_0 = 0.50).

Lee ademas los ficheros CSV reales generados por Code_Aster v16.5 mediante
``IMPR_TABLE(FORMAT='TABLEAU', SEPARATEUR=',')``, tolerando lineas de
comentario ``#``, espacios alrededor de las comas y multiples tablas
concatenadas en un mismo archivo.

Uso:
    python3 postproceso_p07.py --demo
    python3 postproceso_p07.py --dir-resultados ./resultados_reales
"""

import argparse
import csv
import math
from pathlib import Path
import sys

# ---------------------------------------------------------------------------
# Parametros fisicos de la Practica 7 en unidades SI
# ---------------------------------------------------------------------------
R_TUNEL = 4.0            # radio excavado [m]
ESPESOR_REV = 0.30       # espesor hormigon proyectado [m]
R_INTRADOS = R_TUNEL - ESPESOR_REV  # 3.70 m
L_EXT = 32.0             # borde exterior del dominio (8R) [m]

P0 = 3.0e6               # tension geoestatica hidrostatica (K0 = 1) [Pa]
E_ROCA = 2.0e9           # modulo elastico del macizo rocoso [Pa]
NU_ROCA = 0.25           # coeficiente de Poisson del macizo [-]
C_ROCA = 0.45e6          # cohesion Mohr-Coulomb [Pa]
PHI_DEG = 30.0           # angulo de rozamiento interno [grados]
PSI_DEG = 10.0           # angulo de dilatancia (flujo no asociado) [grados]

E_HORM = 25.0e9          # modulo elastico del hormigon proyectado [Pa]
NU_HORM = 0.20           # coeficiente de Poisson del hormigon [-]

LAMBDA_0_INMEDIATO = 0.00
LAMBDA_0_DIFERIDO = 0.50
T_GEO = 0.20             # instante final de inicializacion hidrostatica
T_COLOCACION = 0.60      # instante correspondiente a lambda_0 = 0.50


# ---------------------------------------------------------------------------
# 1. Soluciones analiticas ("numero gordo")
# ---------------------------------------------------------------------------
def kirsch_elastico(p0=P0, e_roca=E_ROCA, nu_roca=NU_ROCA, r_tunel=R_TUNEL):
    """Solucion elastica de Kirsch en medio infinito hidrostatico (D_PLAN)."""
    g_roca = e_roca / (2.0 * (1.0 + nu_roca))
    u_r_el = (1.0 + nu_roca) / e_roca * p0 * r_tunel
    eps_geo = (1.0 + nu_roca) * (1.0 - 2.0 * nu_roca) / e_roca * p0
    u_r_geo = eps_geo * r_tunel
    sigma_theta_pared = 2.0 * p0
    sigma_r_pared = 0.0

    # Correccion teorica aproximada por frontera finita cuadrada (b_eq ~ L*sqrt(4/pi))
    b_eq = L_EXT * math.sqrt(4.0 / math.pi)
    fac_st = (b_eq ** 2) / (b_eq ** 2 - r_tunel ** 2)
    fac_ur = (b_eq ** 2 + (1.0 - 2.0 * nu_roca) * r_tunel ** 2) / (b_eq ** 2 - r_tunel ** 2)
    return {
        "G_roca_Pa": g_roca,
        "u_r_el_m": u_r_el,
        "u_r_geo_m": u_r_geo,
        "u_r_tot_m": u_r_el + u_r_geo,
        "sigma_theta_pared_Pa": sigma_theta_pared,
        "sigma_r_pared_Pa": sigma_r_pared,
        "factor_finito_sigma": fac_st,
        "factor_finito_ur": fac_ur,
    }


def tensiones_kirsch_radial(r, p0=P0, r_tunel=R_TUNEL, p_i=0.0):
    """Tensiones radial y circunferencial elasticas (compresion positiva)."""
    ratio2 = (r_tunel / r) ** 2
    sigma_r = p0 * (1.0 - ratio2) + p_i * ratio2
    sigma_theta = p0 * (1.0 + ratio2) - p_i * ratio2
    return sigma_r, sigma_theta


def parametros_mohr_coulomb(
    p0=P0,
    e_roca=E_ROCA,
    nu_roca=NU_ROCA,
    r_tunel=R_TUNEL,
    c=C_ROCA,
    phi_deg=PHI_DEG,
    psi_deg=PSI_DEG,
):
    """Parametros de resistencia y umbral de inicio de plastificacion."""
    phi = math.radians(phi_deg)
    psi = math.radians(psi_deg)
    n_phi = (1.0 + math.sin(phi)) / (1.0 - math.sin(phi))
    n_psi = (1.0 + math.sin(psi)) / (1.0 - math.sin(psi))
    sigma_cm = 2.0 * c * math.sqrt(n_phi)
    p_i_cr = (2.0 * p0 - sigma_cm) / (1.0 + n_phi)
    lambda_cr = 1.0 - p_i_cr / p0
    u_r_cr = (1.0 + nu_roca) / e_roca * (p0 - p_i_cr) * r_tunel
    return {
        "N_phi": n_phi,
        "N_psi": n_psi,
        "sigma_cm_Pa": sigma_cm,
        "p_i_cr_Pa": p_i_cr,
        "lambda_cr": lambda_cr,
        "u_r_cr_m": u_r_cr,
    }


def radio_plastico(
    p_i,
    p0=P0,
    r_tunel=R_TUNEL,
    c=C_ROCA,
    phi_deg=PHI_DEG,
):
    """Radio plastico exacto Rp(p_i) para Mohr-Coulomb (independiente de psi)."""
    mc = parametros_mohr_coulomb(p0=p0, r_tunel=r_tunel, c=c, phi_deg=phi_deg)
    if p_i >= mc["p_i_cr_Pa"]:
        return r_tunel
    n_phi = mc["N_phi"]
    scm = mc["sigma_cm_Pa"]
    num = 2.0 * ((n_phi - 1.0) * p0 + scm)
    den = (n_phi + 1.0) * ((n_phi - 1.0) * p_i + scm)
    return r_tunel * (num / den) ** (1.0 / (n_phi - 1.0))


def convergencia_no_asociada(
    p_i,
    p0=P0,
    e_roca=E_ROCA,
    nu_roca=NU_ROCA,
    r_tunel=R_TUNEL,
    c=C_ROCA,
    phi_deg=PHI_DEG,
    psi_deg=PSI_DEG,
):
    """Convergencia radial exacta u_r(p_i) en Mohr-Coulomb no asociado (Salencon/Panet)."""
    mc = parametros_mohr_coulomb(
        p0=p0, e_roca=e_roca, nu_roca=nu_roca, r_tunel=r_tunel,
        c=c, phi_deg=phi_deg, psi_deg=psi_deg,
    )
    if p_i >= mc["p_i_cr_Pa"]:
        return (1.0 + nu_roca) / e_roca * (p0 - p_i) * r_tunel

    n_phi = mc["N_phi"]
    n_psi = mc["N_psi"]
    rp = radio_plastico(p_i, p0=p0, r_tunel=r_tunel, c=c, phi_deg=phi_deg)
    cot_phi = c / math.tan(math.radians(phi_deg))

    c1 = (1.0 - nu_roca) - nu_roca * n_psi
    c2 = -nu_roca + (1.0 - nu_roca) * n_psi
    k_const = -(p0 + cot_phi) * (c1 + c2)
    k_pow = (p_i + cot_phi) * (c1 + n_phi * c2)

    i1 = k_const * (rp ** (n_psi + 1.0) - r_tunel ** (n_psi + 1.0)) / (n_psi + 1.0)
    i2 = (
        k_pow
        * (r_tunel ** (1.0 - n_phi))
        * (rp ** (n_psi + n_phi) - r_tunel ** (n_psi + n_phi))
        / (n_psi + n_phi)
    )
    integral = (1.0 + nu_roca) / e_roca * (i1 + i2)
    u_rp = (1.0 + nu_roca) / e_roca * (p0 - mc["p_i_cr_Pa"]) * rp
    return (rp ** n_psi * u_rp - integral) / (r_tunel ** n_psi)


def convergencia_duncan_fama(
    p_i,
    p0=P0,
    e_roca=E_ROCA,
    nu_roca=NU_ROCA,
    r_tunel=R_TUNEL,
    c=C_ROCA,
    phi_deg=PHI_DEG,
):
    """Estimaciones de Duncan-Fama (psi = 0): clasica (Rp/R)^2 y exacta con nu."""
    mc = parametros_mohr_coulomb(
        p0=p0, e_roca=e_roca, nu_roca=nu_roca, r_tunel=r_tunel,
        c=c, phi_deg=phi_deg, psi_deg=0.0,
    )
    if p_i >= mc["p_i_cr_Pa"]:
        u_el = (1.0 + nu_roca) / e_roca * (p0 - p_i) * r_tunel
        return {"u_clasica_m": u_el, "u_psi0_exacta_m": u_el}

    rp = radio_plastico(p_i, p0=p0, r_tunel=r_tunel, c=c, phi_deg=phi_deg)
    u_clasica = (1.0 + nu_roca) / e_roca * (p0 - mc["p_i_cr_Pa"]) * r_tunel * ((rp / r_tunel) ** 2)
    u_psi0_exacta = convergencia_no_asociada(
        p_i, p0=p0, e_roca=e_roca, nu_roca=nu_roca, r_tunel=r_tunel,
        c=c, phi_deg=phi_deg, psi_deg=0.0,
    )
    return {"u_clasica_m": u_clasica, "u_psi0_exacta_m": u_psi0_exacta}


def tensiones_mc_radial(
    r,
    p_i=0.0,
    p0=P0,
    r_tunel=R_TUNEL,
    c=C_ROCA,
    phi_deg=PHI_DEG,
):
    """Perfil radial exacto (sigma_r, sigma_theta) elastoplastico (compresion > 0)."""
    mc = parametros_mohr_coulomb(p0=p0, r_tunel=r_tunel, c=c, phi_deg=phi_deg)
    rp = radio_plastico(p_i, p0=p0, r_tunel=r_tunel, c=c, phi_deg=phi_deg)
    if r <= rp and p_i < mc["p_i_cr_Pa"]:
        n_phi = mc["N_phi"]
        cot_phi = c / math.tan(math.radians(phi_deg))
        sr = (p_i + cot_phi) * ((r / r_tunel) ** (n_phi - 1.0)) - cot_phi
        st = n_phi * sr + mc["sigma_cm_Pa"]
        return sr, st
    ratio2 = (rp / r) ** 2
    p_rp = mc["p_i_cr_Pa"] if p_i < mc["p_i_cr_Pa"] else p_i
    sr = p0 * (1.0 - ratio2) + p_rp * ratio2
    st = p0 * (1.0 + ratio2) - p_rp * ratio2
    return sr, st


def rigidez_sostenimiento(
    e_horm=E_HORM,
    nu_horm=NU_HORM,
    r_tunel=R_TUNEL,
    espesor=ESPESOR_REV,
):
    """Rigidez radial k_s [Pa/m] del anillo cerrado de hormigon proyectado."""
    r_i = r_tunel - espesor
    ks_lame = (
        (e_horm / (1.0 + nu_horm))
        * (r_tunel ** 2 - r_i ** 2)
        / (((1.0 - 2.0 * nu_horm) * r_tunel ** 2 + r_i ** 2) * r_tunel)
    )
    ks_delgado = e_horm * espesor / ((1.0 - nu_horm ** 2) * (r_tunel ** 2))
    return {
        "ks_lame_Pa_m": ks_lame,
        "ks_delgado_Pa_m": ks_delgado,
        "relacion_delgado_lame": ks_delgado / ks_lame,
    }


def equilibrio_convergencia_confinamiento(
    lambda_0,
    ks=None,
    p0=P0,
    e_roca=E_ROCA,
    nu_roca=NU_ROCA,
    r_tunel=R_TUNEL,
    espesor=ESPESOR_REV,
    c=C_ROCA,
    phi_deg=PHI_DEG,
    psi_deg=PSI_DEG,
):
    """Interseccion exacta entre curva caracteristica del terreno y recta del sostenimiento."""
    if ks is None:
        ks = rigidez_sostenimiento(r_tunel=r_tunel, espesor=espesor)["ks_lame_Pa_m"]

    p_inst = (1.0 - lambda_0) * p0
    u_0 = convergencia_no_asociada(
        p_inst, p0=p0, e_roca=e_roca, nu_roca=nu_roca, r_tunel=r_tunel,
        c=c, phi_deg=phi_deg, psi_deg=psi_deg,
    )

    lo, hi = 0.0, p_inst
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        u_mid = convergencia_no_asociada(
            mid, p0=p0, e_roca=e_roca, nu_roca=nu_roca, r_tunel=r_tunel,
            c=c, phi_deg=phi_deg, psi_deg=psi_deg,
        )
        # f(p) = ks*(u_grc(p) - u_0) - p es decreciente con p
        if ks * (u_mid - u_0) - mid > 0.0:
            lo = mid
        else:
            hi = mid

    p_eq = 0.5 * (lo + hi)
    u_eq = convergencia_no_asociada(
        p_eq, p0=p0, e_roca=e_roca, nu_roca=nu_roca, r_tunel=r_tunel,
        c=c, phi_deg=phi_deg, psi_deg=psi_deg,
    )
    delta_u_rev = u_eq - u_0
    n_eq = p_eq * r_tunel
    sigma_theta_media = n_eq / espesor
    r_i = r_tunel - espesor
    sigma_theta_intrados = 2.0 * p_eq * (r_tunel ** 2) / (r_tunel ** 2 - r_i ** 2)
    mc = parametros_mohr_coulomb(p0=p0, c=c, phi_deg=phi_deg)
    rp_eq = radio_plastico(p_eq, p0=p0, r_tunel=r_tunel, c=c, phi_deg=phi_deg)

    return {
        "lambda_0": lambda_0,
        "p_inst_Pa": p_inst,
        "u_0_m": u_0,
        "p_eq_Pa": p_eq,
        "fraccion_p0": p_eq / p0,
        "u_eq_m": u_eq,
        "delta_u_rev_m": delta_u_rev,
        "N_eq_N_m": n_eq,
        "sigma_theta_media_Pa": sigma_theta_media,
        "sigma_theta_intrados_Pa": sigma_theta_intrados,
        "Rp_eq_m": rp_eq,
        "plastifica": p_eq < mc["p_i_cr_Pa"],
    }


def resumen_analitico_completo():
    """Devuelve un diccionario completo con todas las referencias analiticas."""
    el = kirsch_elastico()
    mc = parametros_mohr_coulomb()
    rp_sin_sost = radio_plastico(0.0)
    u_pl_sin_sost = convergencia_no_asociada(0.0)
    df = convergencia_duncan_fama(0.0)
    st_pico_rp = 2.0 * P0 - mc["p_i_cr_Pa"]
    rig = rigidez_sostenimiento()
    eq_inm = equilibrio_convergencia_confinamiento(LAMBDA_0_INMEDIATO, ks=rig["ks_lame_Pa_m"])
    eq_dif = equilibrio_convergencia_confinamiento(LAMBDA_0_DIFERIDO, ks=rig["ks_lame_Pa_m"])
    reduccion_axil_pct = 100.0 * (1.0 - eq_dif["N_eq_N_m"] / eq_inm["N_eq_N_m"])
    return {
        "elastico": el,
        "mohr_coulomb": mc,
        "sin_sostenimiento": {
            "Rp_m": rp_sin_sost,
            "Rp_sobre_R": rp_sin_sost / R_TUNEL,
            "u_r_pl_exacta_m": u_pl_sin_sost,
            "u_r_df_clasica_m": df["u_clasica_m"],
            "u_r_df_psi0_m": df["u_psi0_exacta_m"],
            "sigma_theta_pared_Pa": mc["sigma_cm_Pa"],
            "sigma_theta_pico_Rp_Pa": st_pico_rp,
        },
        "sostenimiento": rig,
        "equilibrio_inmediato": eq_inm,
        "equilibrio_diferido": eq_dif,
        "reduccion_axil_pct": reduccion_axil_pct,
    }


# ---------------------------------------------------------------------------
# 2. Lector robusto de tablas CSV de Code_Aster (FORMAT='TABLEAU', SEPARATEUR=',')
# ---------------------------------------------------------------------------
def leer_tablas_code_aster(ruta_csv):
    """Lee un CSV de Code_Aster con posibles comentarios ``#`` y tablas multiples.

    Devuelve un diccionario ``{intitule: [fila_dict, ...]}`` con valores
    numericos convertidos a ``float`` cuando procede.
    """
    por_intitule = {}
    cabecera = None
    ruta = Path(ruta_csv)
    with ruta.open("r", encoding="utf-8", errors="replace") as f:
        for linea in f:
            texto = linea.strip()
            if not texto or texto.startswith("#"):
                continue
            campos = [c.strip() for c in next(csv.reader([texto]))]
            if not campos:
                continue
            # Detecta una nueva cabecera de tabla (p. ej. INTITULE, ...)
            if campos[0].upper() == "INTITULE":
                cabecera = [c.upper() for c in campos]
                continue
            if cabecera is None or len(campos) < len(cabecera):
                continue
            fila = {}
            for col, val in zip(cabecera, campos):
                try:
                    fila[col] = float(val)
                except ValueError:
                    fila[col] = val
            clave = str(fila.get("INTITULE", "")).strip()
            por_intitule.setdefault(clave, []).append(fila)
    return por_intitule


def _integrar_trapecios(xs, ys):
    """Integracion por regla del trapecio en Python puro."""
    if len(xs) < 2 or len(xs) != len(ys):
        return 0.0
    total = 0.0
    for i in range(len(xs) - 1):
        total += 0.5 * (ys[i] + ys[i + 1]) * (xs[i + 1] - xs[i])
    return total


def _extraer_valor_instante(filas, inst_objetivo, campo, tol=1.0e-4):
    """Obtiene el valor de ``campo`` en la fila con ``INST`` mas cercano."""
    mejor = None
    mejor_dist = float("inf")
    for fila in filas:
        inst = float(fila.get("INST", 0.0))
        dist = abs(inst - inst_objetivo)
        if dist < mejor_dist:
            mejor_dist = dist
            mejor = fila
    if mejor is None or mejor_dist > tol:
        raise ValueError(
            "No se ha encontrado INST={} en la tabla (min dist={}).".format(
                inst_objetivo, mejor_dist
            )
        )
    return float(mejor[campo])


def _estimar_radio_plastico_perfil(filas_vari, umbral_v2=1.0e-6):
    """Estima el radio plastico Rp como la mayor abscisa COOR_X con V2 > umbral."""
    rp = R_TUNEL
    for fila in filas_vari:
        x = float(fila["COOR_X"])
        v2 = float(fila.get("V2", 0.0))
        if v2 > umbral_v2 and x > rp:
            rp = x
    return rp


def _extraer_extremo_instante(filas, inst_objetivo, tipo="MAX", tol=1.0e-4):
    """Extrae el valor MAX o MIN en una tabla de POST_RELEVE_T(EXTREMA)."""
    candidatas = [
        f for f in filas if str(f.get("EXTREMA", "")).strip().upper() == tipo.upper()
    ]
    if not candidatas:
        candidatas = filas
    if "INST" in candidatas[0]:
        return _extraer_valor_instante(candidatas, inst_objetivo, "VALE", tol=tol)
    return float(candidatas[0]["VALE"])


# ---------------------------------------------------------------------------
# 3. Analizadores especificos de cada etapa de calculo
# ---------------------------------------------------------------------------
def analizar_etapa1_elastica(ruta_res_csv, ruta_perfil_csv=None):
    """Analiza los CSV de ``tunel_elastico.comm``."""
    tablas = leer_tablas_code_aster(ruta_res_csv)
    dx_geo = float(tablas["geo_hastial"][0]["DX"])
    dx_exc = float(tablas["exc_hastial"][0]["DX"])
    dy_geo_clave = float(tablas["geo_clave"][0]["DY"])
    dy_exc_clave = float(tablas["exc_clave"][0]["DY"])
    sig_hast = tablas["sig_hastial_exc"][0]

    u_r_geo = -dx_geo
    u_r_el_hastial = -(dx_exc - dx_geo)
    u_r_el_clave = -(dy_exc_clave - dy_geo_clave)
    sigma_theta_pared = -float(sig_hast["SIYY"])
    sigma_r_pared = -float(sig_hast["SIXX"])

    salida = {
        "u_r_geo_m": u_r_geo,
        "u_r_el_hastial_m": u_r_el_hastial,
        "u_r_el_clave_m": u_r_el_clave,
        "sigma_theta_pared_Pa": sigma_theta_pared,
        "sigma_r_pared_Pa": sigma_r_pared,
    }

    if ruta_perfil_csv and Path(ruta_perfil_csv).is_file():
        perf = leer_tablas_code_aster(ruta_perfil_csv)
        filas_sig = perf.get("perf_el_sigm", [])
        if filas_sig:
            errs = []
            for f in filas_sig:
                r = float(f["COOR_X"])
                st_fem = -float(f["SIYY"])
                _, st_ana = tensiones_kirsch_radial(r)
                errs.append(abs(st_fem - st_ana) / st_ana * 100.0)
            salida["err_max_perfil_st_pct"] = max(errs)
    return salida


def analizar_etapa2_grc(ruta_res_csv, ruta_perfil_csv=None):
    """Analiza los CSV de ``tunel_curva_caracteristica.comm``."""
    tablas = leer_tablas_code_aster(ruta_res_csv)
    filas_hast = sorted(tablas["grc_hastial"], key=lambda r: float(r["INST"]))
    dx_geo = _extraer_valor_instante(filas_hast, T_GEO, "DX")

    curva_grc = []
    for fila in filas_hast:
        t = float(fila["INST"])
        if t < T_GEO - 1.0e-5:
            continue
        lam = max(0.0, min(1.0, (t - T_GEO) / (1.0 - T_GEO)))
        p_i = (1.0 - lam) * P0
        u_r = -(float(fila["DX"]) - dx_geo)
        curva_grc.append({"inst": t, "lambda": lam, "p_i_Pa": p_i, "u_r_m": u_r})

    u_r_final = curva_grc[-1]["u_r_m"]
    v2_max = _extraer_extremo_instante(tablas["v2_max"], 1.0, tipo="MAX")
    v1_max = _extraer_extremo_instante(tablas["v1_max"], 1.0, tipo="MAX")

    salida = {
        "curva_grc": curva_grc,
        "u_r_pl_m": u_r_final,
        "v1_max": v1_max,
        "v2_max": v2_max,
    }

    if ruta_perfil_csv and Path(ruta_perfil_csv).is_file():
        perf = leer_tablas_code_aster(ruta_perfil_csv)
        filas_var = perf.get("perfil_mc_vari", [])
        filas_sig = perf.get("perfil_mc_sigm", [])
        if filas_var:
            salida["Rp_m"] = _estimar_radio_plastico_perfil(filas_var)
        if filas_sig:
            st_vals = [-float(f["SIYY"]) for f in filas_sig]
            salida["sigma_theta_pared_Pa"] = st_vals[0]
            salida["sigma_theta_pico_Pa"] = max(st_vals)
    return salida


def _analizar_perfil_revestimiento(filas_rev):
    """Integra sigma_theta en el espesor del revestimiento para obtener N y p_eq."""
    ordenadas = sorted(filas_rev, key=lambda r: float(r["COOR_X"]))
    xs = [float(f["COOR_X"]) for f in ordenadas]
    sts = [-float(f["SIYY"]) for f in ordenadas]
    sxs = [-float(f["SIXX"]) for f in ordenadas]
    tramo = xs[-1] - xs[0]
    sigma_media = _integrar_trapecios(xs, sts) / tramo if tramo > 0.0 else sts[0]
    n_eq = sigma_media * ESPESOR_REV
    p_eq = n_eq / R_TUNEL
    return {
        "sigma_theta_intrados_Pa": sts[0],
        "sigma_theta_extrados_Pa": sts[-1],
        "sigma_theta_media_Pa": sigma_media,
        "sigma_r_extrados_Pa": sxs[-1],
        "N_eq_N_m": n_eq,
        "p_eq_Pa": p_eq,
    }


def analizar_etapa3_inmediato(ruta_res_csv, ruta_perfil_csv):
    """Analiza los CSV de ``tunel_rev_inmediato.comm`` (lambda_0 = 0.00)."""
    tablas = leer_tablas_code_aster(ruta_res_csv)
    filas_hast = sorted(tablas["inm_hastial"], key=lambda r: float(r["INST"]))
    u_eq = -_extraer_valor_instante(filas_hast, 1.0, "DX")
    v2_max = _extraer_extremo_instante(tablas["mac_v2"], 1.0, tipo="MAX")

    perf = leer_tablas_code_aster(ruta_perfil_csv)
    res_rev = _analizar_perfil_revestimiento(perf["perf_inm_rev_s"])
    res_rev["u_0_m"] = 0.0
    res_rev["delta_u_rev_m"] = u_eq
    res_rev["u_eq_m"] = u_eq
    res_rev["v2_max_macizo"] = v2_max
    return res_rev


def analizar_etapa4_fases(ruta_res_csv, ruta_perfil_csv):
    """Analiza los CSV de ``tunel_sostenimiento_fases.comm`` (lambda_0 = 0.50)."""
    tablas = leer_tablas_code_aster(ruta_res_csv)
    f1_hast = sorted(tablas["f1_hastial"], key=lambda r: float(r["INST"]))
    f2_hast = sorted(tablas["f2_hastial"], key=lambda r: float(r["INST"]))

    dx_geo = _extraer_valor_instante(f1_hast, T_GEO, "DX")
    dx_coloc = _extraer_valor_instante(f1_hast, T_COLOCACION, "DX")
    u_0 = -(dx_coloc - dx_geo)
    delta_u_rev = -_extraer_valor_instante(f2_hast, 1.0, "DX")
    u_eq = u_0 + delta_u_rev
    v2_max = _extraer_extremo_instante(tablas["mac_v2"], 1.0, tipo="MAX")

    perf = leer_tablas_code_aster(ruta_perfil_csv)
    res_rev = _analizar_perfil_revestimiento(perf["perf_fas_rev_s"])
    res_rev["u_0_m"] = u_0
    res_rev["delta_u_rev_m"] = delta_u_rev
    res_rev["u_eq_m"] = u_eq
    res_rev["v2_max_macizo"] = v2_max
    if "perf_fas_roc_v" in perf:
        res_rev["Rp_m"] = _estimar_radio_plastico_perfil(perf["perf_fas_roc_v"])
    return res_rev


# ---------------------------------------------------------------------------
# 4. Informe comparativo por consola
# ---------------------------------------------------------------------------
def _fmt_err(val_fem, val_ana):
    if abs(val_ana) < 1.0e-12:
        return "   n/a"
    return "{:+6.2f}%".format((val_fem - val_ana) / val_ana * 100.0)


def imprimir_informe(ref, fem_e1=None, fem_e2=None, fem_e3=None, fem_e4=None):
    """Imprime el resumen analitico y, si se facilitan, las comparaciones MEF."""
    el = ref["elastico"]
    mc = ref["mohr_coulomb"]
    ss = ref["sin_sostenimiento"]
    rig = ref["sostenimiento"]
    eq_inm = ref["equilibrio_inmediato"]
    eq_dif = ref["equilibrio_diferido"]

    lineas = [
        "=" * 78,
        "PRACTICA 7: TUNEL EXCAVADO POR FASES (CONVERGENCIA-CONFINAMIENTO, MC)",
        "=" * 78,
        "1. NUMERO GORDO ANALITICO (R = 4.0 m, e = 0.30 m, p0 = 3.0 MPa, K0 = 1.0)",
        "   - Kirsch elastico: u_r,el = {:.3f} mm | sigma_theta(R) = {:.3f} MPa".format(
            el["u_r_el_m"] * 1e3, el["sigma_theta_pared_Pa"] / 1e6
        ),
        "   - Mohr-Coulomb:    N_phi = {:.3f} | N_psi = {:.4f} | sigma_cm = {:.3f} MPa".format(
            mc["N_phi"], mc["N_psi"], mc["sigma_cm_Pa"] / 1e6
        ),
        "   - Umbral plastico: p_i,cr = {:.3f} MPa | lambda_cr = {:.3f} | u_r,cr = {:.3f} mm".format(
            mc["p_i_cr_Pa"] / 1e6, mc["lambda_cr"], mc["u_r_cr_m"] * 1e3
        ),
        "   - Sin sostenimiento (p_i = 0):",
        "       Rp = {:.3f} m (Rp/R = {:.3f}) | u_r,pl (psi=10 deg) = {:.3f} mm".format(
            ss["Rp_m"], ss["Rp_sobre_R"], ss["u_r_pl_exacta_m"] * 1e3
        ),
        "       Duncan-Fama (psi=0): {:.3f} mm exacta / {:.3f} mm clasica (Rp/R)^2".format(
            ss["u_r_df_psi0_m"] * 1e3, ss["u_r_df_clasica_m"] * 1e3
        ),
        "       sigma_theta(R) = {:.3f} MPa | pico sigma_theta(Rp) = {:.3f} MPa".format(
            ss["sigma_theta_pared_Pa"] / 1e6, ss["sigma_theta_pico_Rp_Pa"] / 1e6
        ),
        "   - Rigidez del anillo (Ec = 25 GPa, nu = 0.20, e = 0.30 m):",
        "       k_s Lame grueso = {:.2f} MPa/m | k_s membrana delgada = {:.2f} MPa/m".format(
            rig["ks_lame_Pa_m"] / 1e6, rig["ks_delgado_Pa_m"] / 1e6
        ),
        "   - Equilibrio inmediato (lambda_0 = 0.00):",
        "       p_eq = {:.3f} MPa ({:.1f}% p0) | u_eq = {:.3f} mm | N = {:.3f} MN/m | sigma_med = {:.2f} MPa".format(
            eq_inm["p_eq_Pa"] / 1e6,
            eq_inm["fraccion_p0"] * 100.0,
            eq_inm["u_eq_m"] * 1e3,
            eq_inm["N_eq_N_m"] / 1e6,
            eq_inm["sigma_theta_media_Pa"] / 1e6,
        ),
        "   - Equilibrio diferido (lambda_0 = 0.50, u_0 = {:.3f} mm):".format(
            eq_dif["u_0_m"] * 1e3
        ),
        "       p_eq = {:.3f} MPa ({:.1f}% p0) | u_eq = {:.3f} mm (du_rev = {:.3f} mm)".format(
            eq_dif["p_eq_Pa"] / 1e6,
            eq_dif["fraccion_p0"] * 100.0,
            eq_dif["u_eq_m"] * 1e3,
            eq_dif["delta_u_rev_m"] * 1e3,
        ),
        "       N = {:.3f} MN/m | sigma_med = {:.2f} MPa | Rp = {:.3f} m | ahorro axil = {:.1f}%".format(
            eq_dif["N_eq_N_m"] / 1e6,
            eq_dif["sigma_theta_media_Pa"] / 1e6,
            eq_dif["Rp_eq_m"],
            ref["reduccion_axil_pct"],
        ),
    ]

    if any(x is not None for x in (fem_e1, fem_e2, fem_e3, fem_e4)):
        lineas.append("-" * 78)
        lineas.append("2. CONTRASTE ANALITICO vs CODE_ASTER v16.5")
        lineas.append("{:<36s} {:>12s} {:>12s} {:>8s}".format(
            "Magnitud", "Analitico", "Code_Aster", "Error"
        ))

    if fem_e1 is not None:
        lineas.append("{:<36s} {:>9.3f} mm {:>9.3f} mm {:>8s}".format(
            "E1 u_r,el (hastial)",
            el["u_r_el_m"] * 1e3,
            fem_e1["u_r_el_hastial_m"] * 1e3,
            _fmt_err(fem_e1["u_r_el_hastial_m"], el["u_r_el_m"]),
        ))
        lineas.append("{:<36s} {:>8.3f} MPa {:>8.3f} MPa {:>8s}".format(
            "E1 sigma_theta(R)",
            el["sigma_theta_pared_Pa"] / 1e6,
            fem_e1["sigma_theta_pared_Pa"] / 1e6,
            _fmt_err(fem_e1["sigma_theta_pared_Pa"], el["sigma_theta_pared_Pa"]),
        ))

    if fem_e2 is not None:
        lineas.append("{:<36s} {:>9.3f} mm {:>9.3f} mm {:>8s}".format(
            "E2 u_r,pl sin sostenimiento",
            ss["u_r_pl_exacta_m"] * 1e3,
            fem_e2["u_r_pl_m"] * 1e3,
            _fmt_err(fem_e2["u_r_pl_m"], ss["u_r_pl_exacta_m"]),
        ))
        if "Rp_m" in fem_e2:
            lineas.append("{:<36s} {:>10.3f} m {:>10.3f} m {:>8s}".format(
                "E2 radio plastico Rp",
                ss["Rp_m"],
                fem_e2["Rp_m"],
                _fmt_err(fem_e2["Rp_m"], ss["Rp_m"]),
            ))

    if fem_e3 is not None:
        lineas.append("{:<36s} {:>9.3f} mm {:>9.3f} mm {:>8s}".format(
            "E3 u_eq (rev. inmediato, lam0=0)",
            eq_inm["u_eq_m"] * 1e3,
            fem_e3["u_eq_m"] * 1e3,
            _fmt_err(fem_e3["u_eq_m"], eq_inm["u_eq_m"]),
        ))
        lineas.append("{:<36s} {:>8.3f} MNm {:>8.3f} MNm {:>8s}".format(
            "E3 axil N (rev. inmediato)",
            eq_inm["N_eq_N_m"] / 1e6,
            fem_e3["N_eq_N_m"] / 1e6,
            _fmt_err(fem_e3["N_eq_N_m"], eq_inm["N_eq_N_m"]),
        ))

    if fem_e4 is not None:
        lineas.append("{:<36s} {:>9.3f} mm {:>9.3f} mm {:>8s}".format(
            "E4 u_0 preconvergencia (lam0=0.5)",
            eq_dif["u_0_m"] * 1e3,
            fem_e4["u_0_m"] * 1e3,
            _fmt_err(fem_e4["u_0_m"], eq_dif["u_0_m"]),
        ))
        lineas.append("{:<36s} {:>9.3f} mm {:>9.3f} mm {:>8s}".format(
            "E4 u_eq total (rev. diferido)",
            eq_dif["u_eq_m"] * 1e3,
            fem_e4["u_eq_m"] * 1e3,
            _fmt_err(fem_e4["u_eq_m"], eq_dif["u_eq_m"]),
        ))
        lineas.append("{:<36s} {:>8.3f} MNm {:>8.3f} MNm {:>8s}".format(
            "E4 axil N (rev. diferido)",
            eq_dif["N_eq_N_m"] / 1e6,
            fem_e4["N_eq_N_m"] / 1e6,
            _fmt_err(fem_e4["N_eq_N_m"], eq_dif["N_eq_N_m"]),
        ))

    if fem_e3 is not None and fem_e4 is not None and fem_e3["N_eq_N_m"] > 0.0:
        red_fem = 100.0 * (1.0 - fem_e4["N_eq_N_m"] / fem_e3["N_eq_N_m"])
        lineas.append("{:<36s} {:>10.1f}% {:>10.1f}% {:>8s}".format(
            "Reduccion de axil diferido/inmed.",
            ref["reduccion_axil_pct"],
            red_fem,
            _fmt_err(red_fem, ref["reduccion_axil_pct"]),
        ))

    lineas.append("=" * 78)
    texto = "\n".join(lineas)
    print(texto)
    return texto


def _cargar_desde_directorio(carpeta):
    """Carga los CSV reales de las cuatro etapas desde ``carpeta`` si existen."""
    d = Path(carpeta)
    e1 = e2 = e3 = e4 = None
    if (d / "resultados_tunel_elastico.csv").is_file():
        e1 = analizar_etapa1_elastica(
            d / "resultados_tunel_elastico.csv",
            d / "perfil_radial_elastico.csv",
        )
    if (d / "resultados_curva_caracteristica.csv").is_file():
        e2 = analizar_etapa2_grc(
            d / "resultados_curva_caracteristica.csv",
            d / "perfil_radial_mc.csv",
        )
    if (
        (d / "resultados_rev_inmediato.csv").is_file()
        and (d / "perfil_radial_rev_inmediato.csv").is_file()
    ):
        e3 = analizar_etapa3_inmediato(
            d / "resultados_rev_inmediato.csv",
            d / "perfil_radial_rev_inmediato.csv",
        )
    if (
        (d / "resultados_sostenimiento_fases.csv").is_file()
        and (d / "perfil_radial_sostenimiento_fases.csv").is_file()
    ):
        e4 = analizar_etapa4_fases(
            d / "resultados_sostenimiento_fases.csv",
            d / "perfil_radial_sostenimiento_fases.csv",
        )
    return e1, e2, e3, e4


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Postproceso analitico y CSV de la Practica 7 (tunel por fases)."
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        help="Muestra el numero gordo analitico completo y tabla de curva GRC.",
    )
    parser.add_argument(
        "--dir-resultados",
        default=None,
        help="Directorio con los CSV reales exportados por Code_Aster.",
    )
    args = parser.parse_args(argv)

    ref = resumen_analitico_completo()

    if args.demo or not args.dir_resultados:
        imprimir_informe(ref)
        print("Curva caracteristica analitica muestreada (Mohr-Coulomb, psi = 10 deg):")
        print("{:>8s} {:>10s} {:>10s} {:>10s}".format("lambda", "p_i [MPa]", "u_r [mm]", "Rp [m]"))
        for k in range(0, 11):
            lam = k / 10.0
            p_i = (1.0 - lam) * P0
            u_r = convergencia_no_asociada(p_i)
            rp = radio_plastico(p_i)
            print("{:8.2f} {:10.3f} {:10.3f} {:10.3f}".format(
                lam, p_i / 1e6, u_r * 1e3, rp
            ))
        return 0

    e1, e2, e3, e4 = _cargar_desde_directorio(args.dir_resultados)
    imprimir_informe(ref, fem_e1=e1, fem_e2=e2, fem_e3=e3, fem_e4=e4)
    return 0


if __name__ == "__main__":
    sys.exit(main())
