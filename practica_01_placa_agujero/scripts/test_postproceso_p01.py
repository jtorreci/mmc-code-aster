#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Suite de regresión del postproceso de la Práctica 1 (solo librería estándar).

Ejecución desde la raíz del libro:

    python3 -m unittest discover -s MMC/code_aster/practica_01_placa_agujero/scripts -p "test_*.py"

Cobertura:
- (a) magnitudes de referencia con sigma_0 = 120.0 MPa: Ktn = 2.23568,
      Kt = 3.72613, sigma_net = 200.00 MPa, sigma_pico,el = 447.14 MPa,
      sigma_col = 150.00 MPa, t_crit_teo = 0.55911 y F_semi = 24.00 MN/m;
- (b) emparejamiento unívoco de INTITULE: sixx_max, sixx_min, vmis_max,
      v1_max y dx_carga;
- (c) lectura tidy y ancha del mismo contenido con los mismos números,
      incluida la conversión NUME_ORDRE -> t = (NUME_ORDRE - 1)/(N - 1);
- (d) errores controlados: código de salida 2, mensaje por stderr y sin
      traceback;
- (e) --demo con código de salida 0;
- (f) los dos .comm parsean con ast.parse, usan los grupos apoyo, carga y
      punto_fijo, aplican FX = 120.0e6 y definen MACR_LIGN_COUPE y dx_carga;
- (g) defecto D2: los CSV tidy emiten el par MAX/MIN por instante (21
      instantes -> 42 filas por INTITULE), N se deriva de los NUME_ORDRE
      distintos y las filas se seleccionan por EXTREMA;
- (h) orden de filas: un CSV barajado produce el mismo t_crit;
- (i) perfil en el ligamento neto (x = 0.5 m, y en [0.08, 0.20] m): lectura
      multibloque y de tabla única, equilibrio integral ~24.00 MN/m en elástico
      y plástico, redistribución de tensiones, fracción de ligamento
      plastificado (V1 > 1e-6), amplificación de eps_xx en y = R y de DX;
- (j) formato real de Code_Aster 16.5: NUME_ORDRE desde 0, columna INST y
      cuatro filas EXTREMA por instante (84 por INTITULE); t_crit_num = 0.65.
"""

import ast
import random
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
POSTPROCESO = SCRIPTS / "postproceso_p01.py"
FICHEROS_COMM = (SCRIPTS / "lineal.comm", SCRIPTS / "plastico_vmis.comm")

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import postproceso_p01 as pp  # noqa: E402

# Referencias teóricas de la práctica (sigma_0 = 120.0 MPa)
REF_KTN = 2.23568
REF_KT = 3.72613
REF_SIGMA_NET = 2.00000e8
REF_SIGMA_MAX = 4.47136e8
REF_SIGMA_COL = 1.50000e8
REF_F_SEMI = 24.0e6
REF_T_CRIT_TEO = 0.55911
TOL_REL = 5.0e-5  # referencias publicadas redondeadas a 5-6 cifras

N_INSTANTES = 21          # instantes de la rampa de plastico_vmis.comm
ORDEN_CRITICO = 13        # primer NUME_ORDRE con t = 0.60 > t_crit = 0.5591
T_CRIT_NUM = 0.60         # (13 - 1) / (21 - 1)

CABECERA_TIDY_ORDEN = "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,EXTREMA,NOEUD,CMP,VALE"
CABECERA_TIDY_INST = "INTITULE,RESU,INST,EXTREMA,NOEUD,CMP,VALE"
GRUPOS_COMM = {"apoyo", "carga", "punto_fijo"}


def casi_igual(test, obtenido, esperado, tol=TOL_REL):
    """Comparación con tolerancia relativa configurable."""
    test.assertAlmostEqual(obtenido, esperado, delta=abs(esperado) * tol)


def serie_plastica():
    """(orden, t, v1, vmis) para los 21 instantes de la rampa.

    Con sigma_0 = 120 MPa, t_crit = 0.55911, de modo que V1 supera el umbral
    por primera vez en el orden 13 (t = 0.60).
    """
    _, kt = pp.peterson(pp.D_H)
    sigma_max = kt * pp.QP
    t_crit = pp.t_crit_teorico(sigma_max)
    filas = []
    for orden in range(1, N_INSTANTES + 1):
        t = (orden - 1.0) / (N_INSTANTES - 1.0)
        v1 = max(0.0, t - t_crit) * 1.2e-2
        vmis = min(t * sigma_max, pp.SY + pp.ET * v1)
        filas.append((orden, t, v1, vmis))
    return filas


def escribe_csv(ruta, lineas):
    ruta.write_text("\n".join(lineas) + "\n", encoding="utf-8")


def csv_tidy(directorio, cabecera, columna_instante, nombre):
    """Tabla tidy real de plastico_vmis.comm con par MAX/MIN por instante."""
    filas = serie_plastica()
    con_nom_cham = cabecera == CABECERA_TIDY_ORDEN
    dx_el = pp.desplazamiento_sin_agujero() * 1.12
    dx_pl = dx_el * 1.16
    lineas = []
    for intitule, nom_cham, cmp in (
        ("vmis_max", "SIEQ_NOEU", "VMIS"),
        ("v1_max", "VARI_NOEU", "V1"),
        ("dx_carga", "DEPL", "DX"),
    ):
        lineas.append(cabecera)
        for orden, t, v1, vmis in filas:
            valor = orden if columna_instante == "NUME_ORDRE" else f"{t:.5f}"
            extra = f"{nom_cham}," if con_nom_cham else ""
            base = f"{intitule},traction,{extra}{valor},{{}},N1,{cmp}"
            if cmp == "VMIS":
                vmax, vmin = vmis, pp.QP * t
            elif cmp == "V1":
                vmax, vmin = v1, 0.0
            else:
                dx_t = dx_pl * t
                vmax, vmin = dx_t * 1.01, dx_t * 0.99
            lineas.append(base.format("MAX") + f",{vmax:.9e}")
            lineas.append(base.format("MIN") + f",{vmin:.9e}")
    ruta = directorio / nombre
    escribe_csv(ruta, lineas)
    return ruta


def csv_ancho(directorio, columna_instante, nombre):
    """Tabla ancha (columna de instante, V1, VMIS, DX) con el mismo contenido."""
    filas = serie_plastica()
    dx_pl = pp.desplazamiento_sin_agujero() * 1.12 * 1.16
    lineas = [f"{columna_instante},V1,VMIS,DX"]
    for orden, t, v1, vmis in filas:
        valor = orden if columna_instante == "NUME_ORDRE" else f"{t:.5f}"
        lineas.append(f"{valor},{v1:.9e},{vmis:.9e},{dx_pl * t:.9e}")
    ruta = directorio / nombre
    escribe_csv(ruta, lineas)
    return ruta


def csv_tidy_lineal(directorio, nombre="tidy_lineal.csv"):
    """Tabla tidy lineal con los cuatro INTITULE de lineal.comm y par MAX/MIN."""
    _, kt = pp.peterson(pp.D_H)
    sigma_max = kt * pp.QP
    dx_el = pp.desplazamiento_sin_agujero() * 1.12
    lineas = [CABECERA_TIDY_ORDEN]
    for intitule, nom_cham, cmp, vmax, vmin in (
        ("sixx_max", "SIGM_NOEU", "SIXX", sigma_max, -pp.QP),
        ("sixx_min", "SIGM_NOEU", "SIXX", sigma_max, -pp.QP),
        ("vmis_max", "SIEQ_NOEU", "VMIS", sigma_max, pp.QP),
        ("dx_carga", "DEPL", "DX", dx_el * 1.01, dx_el * 0.99),
    ):
        for extremo, valor in (("MAX", vmax), ("MIN", vmin)):
            lineas.append(
                f"{intitule},traction,{nom_cham},1,{extremo},N1,{cmp},{valor:.9e}"
            )
    ruta = directorio / nombre
    escribe_csv(ruta, lineas)
    return ruta


def csv_ancho_lineal(directorio, nombre="ancho_lineal.csv"):
    """Tabla ancha lineal (SIXX, VMIS, DX) con el mismo contenido."""
    _, kt = pp.peterson(pp.D_H)
    sigma_max = kt * pp.QP
    dx_el = pp.desplazamiento_sin_agujero() * 1.12
    lineas = [
        "SIXX,VMIS,DX",
        f"{sigma_max:.9e},{sigma_max:.9e},{dx_el * 1.01:.9e}",
        f"{-pp.QP:.9e},{pp.QP:.9e},{dx_el * 0.99:.9e}",
    ]
    ruta = directorio / nombre
    escribe_csv(ruta, lineas)
    return ruta


class TestReferenciasTeoricas(unittest.TestCase):
    """(a) Magnitudes de referencia con sigma_0 = 120.0 MPa."""

    def test_constantes_de_referencia(self):
        self.assertEqual(pp.QP, 120.0e6)
        self.assertEqual(pp.REF_KTN, REF_KTN)
        self.assertEqual(pp.REF_KT, REF_KT)
        self.assertEqual(pp.REF_SIGMA_NET, REF_SIGMA_NET)
        self.assertEqual(pp.REF_SIGMA_MAX, REF_SIGMA_MAX)
        self.assertEqual(pp.REF_SIGMA_COL, REF_SIGMA_COL)
        self.assertEqual(pp.REF_F_SEMI, REF_F_SEMI)
        self.assertEqual(pp.REF_T_CRIT_TEO, REF_T_CRIT_TEO)

    def test_peterson_reproduce_ktn_y_kt(self):
        ktn, kt = pp.peterson(pp.D_H)
        casi_igual(self, ktn, REF_KTN)
        casi_igual(self, kt, REF_KT)

    def test_sigma_neta_colapso_y_fuerza_semiligamento(self):
        casi_igual(self, pp.sigma_neta(), REF_SIGMA_NET)
        casi_igual(self, pp.sigma_colapso_neto(), REF_SIGMA_COL)
        casi_igual(self, pp.fuerza_semiligamento(), REF_F_SEMI)
        casi_igual(self, pp.desplazamiento_sin_agujero() * 1.0e3, 0.57142857)
        casi_igual(self, pp.deformacion_sin_agujero() * 1.0e6, 571.42857)

    def test_t_crit_teorico(self):
        _, kt = pp.peterson(pp.D_H)
        casi_igual(self, pp.t_crit_teorico(kt * pp.QP), REF_T_CRIT_TEO)


class TestEmparejamientoIntitule(unittest.TestCase):
    """(b) Emparejamiento unívoco de los INTITULE de los .comm."""

    def test_clave_por_intitule(self):
        esperado = {
            "sixx_max": "SIXX",
            "sixx_min": "SIXX",
            "vmis_max": "VMIS",
            "v1_max": "V1",
            "dx_carga": "DX",
        }
        for intitule, clave in esperado.items():
            with self.subTest(intitule=intitule):
                self.assertEqual(pp._magnitud_tidy(intitule), clave)

    def test_claves_no_colisionan(self):
        for intitule in ("VMIS_MAX", "SIXX_MAX", "SIXX_MIN", "DX_CARGA"):
            with self.subTest(intitule=intitule):
                self.assertNotIn("V1", intitule)
        for intitule in ("VMIS_MAX", "SIXX_MAX", "SIXX_MIN", "V1_MAX"):
            with self.subTest(intitule=intitule):
                self.assertNotIn("DX", intitule)

    def test_lineal_tidy_separa_los_cuatro_intitule(self):
        with tempfile.TemporaryDirectory() as tmp:
            resultado = pp.analizar_fichero_lineal(str(csv_tidy_lineal(Path(tmp))))
        _, kt = pp.peterson(pp.D_H)
        sigma_max = kt * pp.QP
        casi_igual(self, resultado.sigma_max, sigma_max)
        casi_igual(self, resultado.sigma_min, -pp.QP)
        casi_igual(self, resultado.vmis_max, sigma_max)
        self.assertIsNotNone(resultado.dx_carga_medio)
        casi_igual(self, resultado.dx_carga_medio, pp.desplazamiento_sin_agujero() * 1.12)
        self.assertEqual(resultado.filas, 8)

    def test_lineal_ancho_y_tidy_mismos_extremos(self):
        with tempfile.TemporaryDirectory() as tmp:
            ancho = pp.analizar_fichero_lineal(str(csv_ancho_lineal(Path(tmp))))
            tidy = pp.analizar_fichero_lineal(str(csv_tidy_lineal(Path(tmp))))
        casi_igual(self, ancho.sigma_max, tidy.sigma_max)
        casi_igual(self, ancho.sigma_min, tidy.sigma_min)
        casi_igual(self, ancho.vmis_max, tidy.vmis_max)
        casi_igual(self, ancho.dx_carga_medio, tidy.dx_carga_medio)


class TestConversionOrdenAT(unittest.TestCase):
    """(c) Misma tabla en tidy y ancho; conversión NUME_ORDRE -> t (A2/A5)."""

    def test_tidy_nume_orden_se_convierte_a_t(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = csv_tidy(
                Path(tmp), CABECERA_TIDY_ORDEN, "NUME_ORDRE", "tidy_orden.csv"
            )
            resultado = pp.analizar_fichero_plastico(str(ruta))
        self.assertEqual(resultado.numero_orden_critico, float(ORDEN_CRITICO))
        self.assertEqual(resultado.n_orden_instantes, N_INSTANTES)
        casi_igual(self, resultado.instante_critico, T_CRIT_NUM)
        v1_max = max(v for _, _, v, _ in serie_plastica())
        vmis_max = max(vm for _, _, _, vm in serie_plastica())
        casi_igual(self, resultado.v1_max, v1_max)
        casi_igual(self, resultado.vmis_max, vmis_max)
        self.assertEqual(resultado.n_instantes, N_INSTANTES)

    def test_ancho_nume_orden_se_convierte_a_t(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = csv_ancho(Path(tmp), "NUME_ORDRE", "ancho_orden.csv")
            resultado = pp.analizar_fichero_plastico(str(ruta))
        self.assertEqual(resultado.numero_orden_critico, float(ORDEN_CRITICO))
        self.assertEqual(resultado.n_orden_instantes, N_INSTANTES)
        casi_igual(self, resultado.instante_critico, T_CRIT_NUM)

    def test_los_cuatro_formatos_dan_los_mismos_numeros(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            resultados = [
                pp.analizar_fichero_plastico(
                    str(csv_tidy(d, CABECERA_TIDY_ORDEN, "NUME_ORDRE", "a.csv"))
                ),
                pp.analizar_fichero_plastico(
                    str(csv_tidy(d, CABECERA_TIDY_INST, "INST", "b.csv"))
                ),
                pp.analizar_fichero_plastico(str(csv_ancho(d, "INST", "c.csv"))),
                pp.analizar_fichero_plastico(str(csv_ancho(d, "NUME_ORDRE", "d.csv"))),
            ]
        referencia = resultados[0]
        for resultado in resultados[1:]:
            casi_igual(self, resultado.instante_critico, referencia.instante_critico)
            casi_igual(self, resultado.v1_max, referencia.v1_max)
            casi_igual(self, resultado.vmis_max, referencia.vmis_max)
            self.assertEqual(resultado.n_instantes, N_INSTANTES)
        casi_igual(self, referencia.instante_critico, T_CRIT_NUM)

    def test_inst_en_tidy_no_se_convierte(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = csv_tidy(Path(tmp), CABECERA_TIDY_INST, "INST", "tidy_inst.csv")
            resultado = pp.analizar_fichero_plastico(str(ruta))
        self.assertIsNone(resultado.numero_orden_critico)
        casi_igual(self, resultado.instante_critico, T_CRIT_NUM)

    def test_una_sola_fila_t_no_evaluable(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = Path(tmp) / "una_fila.csv"
            escribe_csv(
                ruta,
                [
                    CABECERA_TIDY_ORDEN,
                    "v1_max,traction,VARI_NOEU,13,MAX,N1,V1,4.9000e-04",
                ],
            )
            resultado = pp.analizar_fichero_plastico(str(ruta))
        self.assertIsNone(resultado.instante_critico)
        self.assertEqual(resultado.numero_orden_critico, 13.0)

    def test_cli_una_sola_fila_exit_0_sin_error_relativo(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = Path(tmp) / "una_fila.csv"
            escribe_csv(
                ruta,
                [CABECERA_TIDY_ORDEN, "v1_max,traction,VARI_NOEU,13,MAX,N1,V1,4.9000e-04"],
            )
            proc = subprocess.run(
                [sys.executable, str(POSTPROCESO), "--plastico", str(ruta)],
                capture_output=True,
                text=True,
                timeout=120,
            )
        self.assertEqual(proc.returncode, 0)
        self.assertIn("evaluable", proc.stdout)
        self.assertNotIn("Traceback", proc.stderr)


class TestDefectoD2Extrema(unittest.TestCase):
    """(g) D2: EXTREMA emite dos filas (MAX/MIN) por instante."""

    def test_serie_real_42_filas_n_por_ordenes_distintos(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = csv_tidy(
                Path(tmp), CABECERA_TIDY_ORDEN, "NUME_ORDRE", "real_d2.csv"
            )
            resultado = pp.analizar_fichero_plastico(str(ruta))
        self.assertEqual(resultado.numero_orden_critico, float(ORDEN_CRITICO))
        self.assertEqual(resultado.n_orden_instantes, N_INSTANTES)
        self.assertEqual(resultado.filas_serie, 2 * N_INSTANTES)
        self.assertTrue(resultado.serie_extrema)
        casi_igual(self, resultado.instante_critico, T_CRIT_NUM)

    def test_informe_deja_constancia_del_origen_extrema(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = csv_tidy(
                Path(tmp), CABECERA_TIDY_ORDEN, "NUME_ORDRE", "real_d2.csv"
            )
            proc = subprocess.run(
                [sys.executable, str(POSTPROCESO), "--plastico", str(ruta)],
                capture_output=True,
                text=True,
                timeout=120,
            )
        self.assertEqual(proc.returncode, 0)
        self.assertNotIn("Traceback", proc.stderr)
        for fragmento in (
            "NUME_ORDRE = 13",
            "N = 21 instantes",
            "EXTREMA",
            "42 filas",
            "0.60000",
        ):
            self.assertIn(fragmento, proc.stdout)

    def test_serie_min_selecciona_las_filas_min(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = Path(tmp) / "v1_min.csv"
            lineas = [CABECERA_TIDY_ORDEN]
            for orden, t, v1, vmis in serie_plastica():
                lineas.append(f"v1_min,traction,VARI_NOEU,{orden},MAX,N1,V1,1.0e-03")
                lineas.append(f"v1_min,traction,VARI_NOEU,{orden},MIN,N1,V1,{v1:.9e}")
            escribe_csv(ruta, lineas)
            resultado = pp.analizar_fichero_plastico(str(ruta))
        self.assertEqual(resultado.numero_orden_critico, float(ORDEN_CRITICO))
        self.assertEqual(resultado.n_orden_instantes, N_INSTANTES)
        casi_igual(self, resultado.instante_critico, T_CRIT_NUM)

    def test_ancho_con_ordenes_duplicados_n_distinto(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = Path(tmp) / "ancho_duplicado.csv"
            lineas = ["NUME_ORDRE,V1,VMIS"]
            for orden, t, v1, vmis in serie_plastica():
                lineas.append(f"{orden},{v1:.9e},{vmis:.9e}")
                lineas.append(f"{orden},{0.0},{0.5 * vmis:.9e}")
            escribe_csv(ruta, lineas)
            resultado = pp.analizar_fichero_plastico(str(ruta))
        self.assertEqual(resultado.numero_orden_critico, float(ORDEN_CRITICO))
        self.assertEqual(resultado.n_orden_instantes, N_INSTANTES)
        self.assertEqual(resultado.n_instantes, N_INSTANTES)
        casi_igual(self, resultado.instante_critico, T_CRIT_NUM)


CABECERA_TIDY_REAL = "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,EXTREMA,NOEUD,CMP,VALE"
CABECERA_TIDY_ORDEN_SIN_INST = "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,EXTREMA,NOEUD,CMP,VALE"
EXTREMA_REAL = ("MAX", "MIN", "MAXI_ABS", "MINI_ABS")
CSV_PLASTICO_REAL = SCRIPTS.parent / "resultados_reales" / "resultados_plastico.csv"


def csv_tidy_formato_real(directorio, con_inst=True, nombre="real_inst.csv"):
    """Tabla con el formato de Code_Aster 16.5: NUME_ORDRE desde 0, INST y
    cuatro filas EXTREMA por instante. V1 aparece por primera vez en el
    orden 13 (INST = 0.65), como en resultados_reales/resultados_plastico.csv."""
    cabecera = CABECERA_TIDY_REAL if con_inst else CABECERA_TIDY_ORDEN_SIN_INST
    lineas = []
    for intitule, nom_cham, cmp in (
        ("vmis_max", "SIEQ_NOEU", "VMIS"),
        ("v1_max", "VARI_NOEU", "V1"),
    ):
        lineas.append(cabecera)
        for orden in range(N_INSTANTES):
            inst = orden * 0.05
            if cmp == "V1":
                valor = 0.0 if orden < 13 else 1.2e-4 * (orden - 12)
            else:
                valor = min(inst * 3.9e8, pp.SY)
            col_inst = f"{inst:.5E}," if con_inst else ""
            for extrema in EXTREMA_REAL:
                lineas.append(
                    f"{intitule},0000000a,{nom_cham},{orden},{col_inst}"
                    f"{extrema},N1,{cmp},{valor:.5E}"
                )
    ruta = directorio / nombre
    escribe_csv(ruta, lineas)
    return ruta


class TestFormatoRealInstYOrdenDesdeCero(unittest.TestCase):
    """(j) CSV real: NUME_ORDRE empieza en 0, hay columna INST y cuatro filas
    EXTREMA por instante; el primer V1 > 0 ocurre en t = 0.65 (orden 13)."""

    def test_con_columna_inst_usa_inst(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = csv_tidy_formato_real(Path(tmp))
            resultado = pp.analizar_fichero_plastico(str(ruta))
        casi_igual(self, resultado.instante_critico, 0.65)
        self.assertEqual(resultado.numero_orden_critico, 13.0)
        self.assertEqual(resultado.n_orden_instantes, N_INSTANTES)
        self.assertEqual(resultado.filas_serie, 4 * N_INSTANTES)

    def test_solo_nume_orden_desde_cero(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = csv_tidy_formato_real(Path(tmp), con_inst=False)
            resultado = pp.analizar_fichero_plastico(str(ruta))
        casi_igual(self, resultado.instante_critico, 0.65)
        self.assertEqual(resultado.numero_orden_critico, 13.0)

    def test_informe_formato_real(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = csv_tidy_formato_real(Path(tmp))
            proc = subprocess.run(
                [sys.executable, str(POSTPROCESO), "--plastico", str(ruta)],
                capture_output=True,
                text=True,
                timeout=120,
            )
        self.assertEqual(proc.returncode, 0)
        self.assertNotIn("Traceback", proc.stderr)
        for fragmento in ("0.65000", "NUME_ORDRE = 13", "84 filas", "4 por instante"):
            self.assertIn(fragmento, proc.stdout)
        self.assertNotIn("0.60000", proc.stdout)

    @unittest.skipUnless(CSV_PLASTICO_REAL.is_file(), "sin resultados_reales")
    def test_csv_real_de_la_practica(self):
        resultado = pp.analizar_fichero_plastico(str(CSV_PLASTICO_REAL))
        casi_igual(self, resultado.instante_critico, 0.65)
        self.assertEqual(resultado.numero_orden_critico, 13.0)


class TestPerfilLigamentoNeto(unittest.TestCase):
    """(i) Equilibrio integral, redistribución y fracción plastificada en x=0.5."""

    def test_perfiles_sinteticos_cumplen_equilibrio_24mn_m(self):
        p_el, p_pl = pp.perfiles_sinteticos(25)
        r_el = pp.analizar_perfil_ligamento(p_el)
        r_pl = pp.analizar_perfil_ligamento(p_pl)
        self.assertEqual(r_el.n_puntos, 25)
        self.assertEqual(r_pl.n_puntos, 25)
        casi_igual(self, r_el.fuerza_integral, REF_F_SEMI, tol=1.0e-6)
        casi_igual(self, r_pl.fuerza_integral, REF_F_SEMI, tol=1.0e-6)
        casi_igual(self, r_el.sixx_borde, REF_SIGMA_MAX, tol=1.0e-4)
        # Redistribución: pico recortado y borde exterior elevado
        self.assertLess(r_pl.sixx_borde, r_el.sixx_borde)
        self.assertGreater(r_pl.sixx_exterior, r_el.sixx_exterior)
        self.assertGreater(r_pl.fraccion_plastificada, 0.25)
        self.assertLess(r_pl.fraccion_plastificada, 0.65)

    def test_lectura_multibloque_y_tabla_unica_coinciden(self):
        p_el, p_pl = pp.perfiles_sinteticos(25)
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            ruta_multi = d / "perfil_pl_multi.csv"
            ruta_multi.write_text(
                pp._csv_perfil_multibloque(p_pl, es_plastico=True),
                encoding="utf-8",
            )
            ruta_unica = d / "perfil_pl_unica.csv"
            lineas = ["COOR_Y,SIXX,EPXX,VMIS,V1"]
            for pt in p_pl.puntos:
                lineas.append(
                    f"{pt.y:.6f},{pt.sixx:.6e},{pt.epxx:.6e},{pt.vmis:.6e},{pt.v1:.6e}"
                )
            escribe_csv(ruta_unica, lineas)
            r_multi = pp.analizar_perfil_ligamento(pp.leer_perfil_ligamento(str(ruta_multi)))
            r_unica = pp.analizar_perfil_ligamento(pp.leer_perfil_ligamento(str(ruta_unica)))
        casi_igual(self, r_multi.fuerza_integral, r_unica.fuerza_integral, tol=1.0e-5)
        casi_igual(self, r_multi.sixx_borde, r_unica.sixx_borde, tol=1.0e-5)
        casi_igual(self, r_multi.epxx_borde, r_unica.epxx_borde, tol=1.0e-5)
        casi_igual(self, r_multi.fraccion_plastificada, r_unica.fraccion_plastificada, tol=1.0e-5)

    def test_comparacion_y_cli_con_perfiles(self):
        p_el, p_pl = pp.perfiles_sinteticos(25)
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            r_lin = csv_tidy_lineal(d)
            r_pla = csv_tidy(d, CABECERA_TIDY_ORDEN, "NUME_ORDRE", "pla.csv")
            r_pel = d / "perfil_el.csv"
            r_ppl = d / "perfil_pl.csv"
            r_pel.write_text(pp._csv_perfil_multibloque(p_el, False), encoding="utf-8")
            r_ppl.write_text(pp._csv_perfil_multibloque(p_pl, True), encoding="utf-8")
            proc = subprocess.run(
                [
                    sys.executable,
                    str(POSTPROCESO),
                    "--lineal",
                    str(r_lin),
                    "--plastico",
                    str(r_pla),
                    "--perfil-lineal",
                    str(r_pel),
                    "--perfil-plastico",
                    str(r_ppl),
                ],
                capture_output=True,
                text=True,
                timeout=120,
            )
        self.assertEqual(proc.returncode, 0)
        self.assertNotIn("Traceback", proc.stderr)
        for texto in ("24.00 MN/m", "Redistribución", "Amplificación de eps_xx", "DX_pl / DX_el"):
            self.assertIn(texto, proc.stdout)


class TestErroresControlados(unittest.TestCase):
    """(d) Errores con código 2, mensaje por stderr y sin traceback."""

    @staticmethod
    def _ejecuta(*argumentos):
        return subprocess.run(
            [sys.executable, str(POSTPROCESO), *argumentos],
            capture_output=True,
            text=True,
            timeout=120,
        )

    def afirmar_error_controlado(self, proc):
        self.assertEqual(proc.returncode, 2)
        self.assertTrue(proc.stderr.strip())
        self.assertNotIn("Traceback", proc.stderr)
        self.assertNotIn("Traceback", proc.stdout)

    def test_fichero_inexistente(self):
        with tempfile.TemporaryDirectory() as tmp:
            fantasma = Path(tmp) / "no_existe.csv"
            proc = self._ejecuta("--plastico", str(fantasma))
        self.afirmar_error_controlado(proc)
        self.assertIn("no_existe.csv", proc.stderr)

    def test_contenido_sin_cabecera(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = Path(tmp) / "prosa.csv"
            escribe_csv(ruta, ["resumen de la corrida, sin tabla", "fin"])
            proc = self._ejecuta("--plastico", str(ruta))
        self.afirmar_error_controlado(proc)

    def test_sin_accion(self):
        proc = self._ejecuta()
        self.afirmar_error_controlado(proc)

    def test_tidy_plastico_sin_columna_de_instante(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = Path(tmp) / "sin_instante.csv"
            escribe_csv(
                ruta,
                [
                    "INTITULE,RESU,VALE",
                    "v1_max,traction,8.7200e-05",
                ],
            )
            proc = self._ejecuta("--plastico", str(ruta))
        self.afirmar_error_controlado(proc)


class TestModoDemo(unittest.TestCase):
    """(e) La demo se ejecuta sin ficheros y cuadra sus referencias."""

    def test_cli_demo_exit_0(self):
        proc = subprocess.run(
            [sys.executable, str(POSTPROCESO), "--demo"],
            capture_output=True,
            text=True,
            timeout=120,
        )
        self.assertEqual(proc.returncode, 0)
        self.assertTrue(proc.stdout.strip())
        self.assertNotIn("Traceback", proc.stdout)
        self.assertIn("24.0000 MN/m", proc.stdout)

    def test_autochequeo_interno_sin_discrepancias(self):
        tabla_lin, tabla_pla = pp.tablas_sinteticas()
        lineal = pp.analizar_lineal(tabla_lin)
        plastico = pp.analizar_plastico(tabla_pla)
        p_el, p_pl = pp.perfiles_sinteticos()
        r_el = pp.analizar_perfil_ligamento(p_el)
        r_pl = pp.analizar_perfil_ligamento(p_pl)
        self.assertEqual(pp.autochequeo(lineal, plastico, r_el, r_pl), [])

    def test_demo_instante_critico_en_t(self):
        _, tabla_pla = pp.tablas_sinteticas()
        resultado = pp.analizar_plastico(tabla_pla)
        self.assertIsNone(resultado.numero_orden_critico)
        casi_igual(self, resultado.instante_critico, T_CRIT_NUM)


class TestFicherosComm(unittest.TestCase):
    """(f) Los dos .comm son Python válido, usan 120 MPa y MACR_LIGN_COUPE."""

    def test_los_dos_comm_parsean_con_ast(self):
        for ruta in FICHEROS_COMM:
            with self.subTest(comm=ruta.name):
                arbol = ast.parse(ruta.read_text(encoding="utf-8"))
                self.assertIsNotNone(arbol)

    def test_los_dos_comm_usan_los_grupos_carga_120_y_corte(self):
        for ruta in FICHEROS_COMM:
            with self.subTest(comm=ruta.name):
                texto = ruta.read_text(encoding="utf-8")
                arbol = ast.parse(texto)
                cadenas = {
                    nodo.value
                    for nodo in ast.walk(arbol)
                    if isinstance(nodo, ast.Constant) and isinstance(nodo.value, str)
                }
                self.assertTrue(GRUPOS_COMM.issubset(cadenas))
                self.assertIn("dx_carga", cadenas)
                self.assertIn("SEGMENT", cadenas)
                self.assertIn("FX=120.0e6", texto)
                self.assertIn("MACR_LIGN_COUPE", texto)


class TestOrdenDeFilas(unittest.TestCase):
    """(h) El primer instante sobre el umbral no depende del orden de filas."""

    @staticmethod
    def _barajar(ruta, semilla=7):
        def es_cabecera(linea):
            primer = linea.split(",")[0].strip()
            try:
                float(primer)
            except ValueError:
                return True
            return False

        lineas = ruta.read_text(encoding="utf-8").splitlines()
        bloques, actual = [], None
        for linea in lineas:
            if not linea.strip():
                continue
            if actual is None or es_cabecera(linea):
                actual = [linea]
                bloques.append(actual)
            else:
                actual.append(linea)

        salida = []
        for bloque in bloques:
            datos = bloque[1:]
            random.Random(semilla).shuffle(datos)
            salida.append(bloque[0])
            salida.extend(datos)
        barajado = ruta.parent / (ruta.stem + "_barajado.csv")
        escribe_csv(barajado, salida)
        return barajado

    def test_tidy_barajado_mismo_t_crit(self):
        with tempfile.TemporaryDirectory() as tmp:
            ordenado = csv_tidy(Path(tmp), CABECERA_TIDY_ORDEN, "NUME_ORDRE", "orden.csv")
            barajado = self._barajar(ordenado)
            r_ord = pp.analizar_fichero_plastico(str(ordenado))
            r_bar = pp.analizar_fichero_plastico(str(barajado))
        self.assertEqual(r_ord.numero_orden_critico, r_bar.numero_orden_critico)
        self.assertEqual(r_ord.n_orden_instantes, r_bar.n_orden_instantes)
        casi_igual(self, r_bar.instante_critico, T_CRIT_NUM)

    def test_ancho_barajado_mismo_t_crit(self):
        with tempfile.TemporaryDirectory() as tmp:
            ordenado = csv_ancho(Path(tmp), "NUME_ORDRE", "orden_ancho.csv")
            barajado = self._barajar(ordenado, semilla=11)
            r_ord = pp.analizar_fichero_plastico(str(ordenado))
            r_bar = pp.analizar_fichero_plastico(str(barajado))
        self.assertEqual(r_ord.numero_orden_critico, r_bar.numero_orden_critico)
        casi_igual(self, r_bar.instante_critico, r_ord.instante_critico)


if __name__ == "__main__":
    unittest.main()
