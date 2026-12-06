#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Suite de regresión del postproceso de la Práctica 2 (solo librería estándar).

Ejecución desde la raíz del libro:

    python3 -m unittest discover -s MMC/code_aster/practica_02_muro_mensula/scripts -p "test_*.py"

Cobertura:
- Referencias clásicas de empuje (Ka, K_el, K0, Kp, theta_a, theta_p,
  vértice de tracción, E_a,gran, y_E,gran, E_el, E_0, z0 sin/con q,
  sigma_ha(H), E_a,coh,comp, y_E,coh y E_a,coh,net).
- Lectura combinada tidy (EXTREMA MAX/MIN) + ancho (EXTRACTION de coronacion),
  conversión NUME_ORDRE -> t con N por órdenes distintos, reparto de fases
  sobre V2 y dilatancia V1.
- Lectura e integración exacta de perfiles MACR_LIGN_COUPE en el trasdós
  (E_h, y_E, K_eq, K(y)) y bajo la zapata (R_v, excentricidad, q_max, V2).
- Modo --demo con código de salida 0 y errores controlados con código 2 sin
  traceback.
- Validación sintáctica (ast.parse) y de contenido de muro_lineal.comm y
  muro_mohr_coulomb.comm (grupos, MACR_LIGN_COUPE y coordenadas exactas).
"""

import ast
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
POSTPROCESO = SCRIPTS / "postproceso_p02.py"
FICHEROS_COMM = (
    SCRIPTS / "muro_lineal.comm",
    SCRIPTS / "muro_mohr_coulomb.comm",
)

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import postproceso_p02 as pp  # noqa: E402

TOL_REL = 1.0e-4


def casi_igual(test, obtenido, esperado, tol=TOL_REL):
    test.assertAlmostEqual(obtenido, esperado, delta=abs(esperado) * tol)


class TestReferenciasClasicas(unittest.TestCase):
    """Comprueba todas las referencias clásicas de empuje sobre H = 6.0 m."""

    def test_coeficientes_y_angulos(self):
        ref = pp.referencias_empujes_clasicos(pp.H_MURO)
        casi_igual(self, ref.ka, 1.0 / 3.0)
        casi_igual(self, ref.k_el, 0.3 / 0.7)
        casi_igual(self, ref.k0, 0.5)
        casi_igual(self, ref.kp, 3.0)
        casi_igual(self, ref.theta_a, 60.0)
        casi_igual(self, ref.theta_p, 30.0)
        casi_igual(self, ref.vertice_pa / 1.0e3, 25.98076)

    def test_empujes_granulares_elastico_y_reposo(self):
        ref = pp.referencias_empujes_clasicos(pp.H_MURO)
        casi_igual(self, ref.ea_gran_tri_kn, 111.834)
        casi_igual(self, ref.ea_gran_q_kn, 40.0)
        casi_igual(self, ref.ea_gran_kn, 151.834)
        casi_igual(self, ref.ye_gran_m, 2.26345)
        casi_igual(self, ref.ye_gran_m / pp.H_MURO, 0.37724)
        casi_igual(self, ref.e_el_kn, 195.21514)
        casi_igual(self, ref.e_0_kn, 227.751)

    def test_empuje_activo_con_cohesion(self):
        ref = pp.referencias_empujes_clasicos(pp.H_MURO)
        casi_igual(self, ref.z0_sin_q_m, 2.78778)
        casi_igual(self, ref.z0_con_q_m, 1.71477)
        casi_igual(self, ref.sigma_ha_base_kpa, 26.62416)
        casi_igual(self, ref.ea_coh_comp_kn, 57.04537)
        casi_igual(self, ref.ye_coh_m, 1.42841)
        casi_igual(self, ref.ea_coh_net_kn, 47.91095)


class TestLecturaBloquesYPerfiles(unittest.TestCase):
    """Lectura de tablas globales y perfiles MACR_LIGN_COUPE."""

    def test_tablas_globales_sinteticas_compatibles(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            r_lin = d / "lin.csv"
            r_pla = d / "pla.csv"
            r_lin.write_text(pp._csv_sintetico_lineal(), encoding="utf-8")
            r_pla.write_text(pp._csv_sintetico_plastico(), encoding="utf-8")
            lin = pp.analizar_fichero_lineal(str(r_lin))
            pla = pp.analizar_fichero_plastico(str(r_pla))
        casi_igual(self, lin.dx, pp.DEMO_DX_EL)
        casi_igual(self, pla.dx_final, pp.DEMO_DX_MC)
        casi_igual(self, pla.instante_critico, 0.55)
        self.assertEqual(pla.v2_max_geo, 0.0)
        self.assertGreater(pla.v2_max_sob, 0.0)
        self.assertGreater(pla.v1_max_sob, 0.0)

    def test_integracion_exacta_perfil_rankine_granular(self):
        """Un perfil lineal exacto sigma_xx = -Ka*(gamma*z + q) reproduce E_a,gran."""
        gam = pp.gamma_suelo()
        ka = pp.ka_rankine()
        lineas = ["COOR_Y,SIXX,SIYY,SIXY"]
        for i in range(31):
            y = pp.H_MURO * i / 30.0
            z = pp.H_MURO - y
            sv = -(gam * z + pp.Q_SUP)
            sh = ka * sv
            lineas.append(f"{y:.6f},{sh:.6e},{sv:.6e},0.0")
        with tempfile.TemporaryDirectory() as tmp:
            ruta = Path(tmp) / "rankine_exacto.csv"
            ruta.write_text("\n".join(lineas) + "\n", encoding="utf-8")
            res = pp.analizar_perfil_trasdos(pp.leer_perfil_trasdos(str(ruta)))
        casi_igual(self, res.eh_comp_kn, 151.834, tol=1.0e-5)
        casi_igual(self, res.eh_neto_kn, 151.834, tol=1.0e-5)
        casi_igual(self, res.ye_m, 2.26345, tol=1.0e-3)
        casi_igual(self, res.k_eq, ka, tol=1.0e-5)
        casi_igual(self, res.k_perfil_medio, ka, tol=1.0e-5)

    def test_perfil_multibloque_trasdos_y_base(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            r_tr = d / "trasdos_mc.csv"
            r_ba = d / "base_mc.csv"
            r_tr.write_text(pp._csv_sintetico_trasdos(True), encoding="utf-8")
            r_ba.write_text(pp._csv_sintetico_base(True), encoding="utf-8")
            tr = pp.analizar_perfil_trasdos(pp.leer_perfil_trasdos(str(r_tr)))
            ba = pp.analizar_perfil_base(pp.leer_perfil_base(str(r_ba)))
        self.assertEqual(tr.n_puntos, 31)
        self.assertIsNotNone(tr.v2_max)
        self.assertGreater(tr.v2_max, 0.0)
        self.assertEqual(ba.n_puntos, 25)
        self.assertGreater(ba.rv_kn, 400.0)
        self.assertLess(ba.excentricidad_m, 0.0)  # resultante desplazada hacia la puntera
        self.assertGreater(ba.v2_max, 0.0)

    def test_cli_con_tablas_y_perfiles(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            r_lin = d / "lin.csv"
            r_pla = d / "pla.csv"
            r_tr_el = d / "tr_el.csv"
            r_tr_mc = d / "tr_mc.csv"
            r_ba_mc = d / "ba_mc.csv"
            r_lin.write_text(pp._csv_sintetico_lineal(), encoding="utf-8")
            r_pla.write_text(pp._csv_sintetico_plastico(), encoding="utf-8")
            r_tr_el.write_text(pp._csv_sintetico_trasdos(False), encoding="utf-8")
            r_tr_mc.write_text(pp._csv_sintetico_trasdos(True), encoding="utf-8")
            r_ba_mc.write_text(pp._csv_sintetico_base(True), encoding="utf-8")
            proc = subprocess.run(
                [
                    sys.executable,
                    str(POSTPROCESO),
                    "--lineal",
                    str(r_lin),
                    "--plastico",
                    str(r_pla),
                    "--perfil-trasdos-lineal",
                    str(r_tr_el),
                    "--perfil-trasdos-mc",
                    str(r_tr_mc),
                    "--perfil-base-mc",
                    str(r_ba_mc),
                ],
                capture_output=True,
                text=True,
                timeout=120,
            )
        self.assertEqual(proc.returncode, 0)
        self.assertNotIn("Traceback", proc.stderr)
        for texto in (
            "151.83",
            "195.22",
            "227.75",
            "57.05",
            "MEF elástico lineal",
            "MEF Mohr-Coulomb",
            "Perfil de presiones bajo la zapata",
        ):
            self.assertIn(texto, proc.stdout)


class TestDemoYErrores(unittest.TestCase):
    """Modo --demo y manejo controlado de errores."""

    def test_demo_exit_0(self):
        proc = subprocess.run(
            [sys.executable, str(POSTPROCESO), "--demo"],
            capture_output=True,
            text=True,
            timeout=120,
        )
        self.assertEqual(proc.returncode, 0)
        self.assertNotIn("Traceback", proc.stderr)
        self.assertIn("19/19 magnitudes clásicas", proc.stdout)

    def test_sin_argumentos_exit_2_sin_traceback(self):
        proc = subprocess.run(
            [sys.executable, str(POSTPROCESO)],
            capture_output=True,
            text=True,
            timeout=120,
        )
        self.assertEqual(proc.returncode, 2)
        self.assertNotIn("Traceback", proc.stderr)

    def test_fichero_inexistente_exit_2(self):
        proc = subprocess.run(
            [sys.executable, str(POSTPROCESO), "--perfil-trasdos-mc", "/no/existe.csv"],
            capture_output=True,
            text=True,
            timeout=120,
        )
        self.assertEqual(proc.returncode, 2)
        self.assertNotIn("Traceback", proc.stderr)


class TestFicherosCommP2(unittest.TestCase):
    """Valida sintaxis AST y presencia de perfiles MACR_LIGN_COUPE en P2."""

    def test_comm_parsean_y_contienen_perfiles(self):
        for ruta in FICHEROS_COMM:
            with self.subTest(comm=ruta.name):
                texto = ruta.read_text(encoding="utf-8")
                arbol = ast.parse(texto)
                self.assertIsNotNone(arbol)
                self.assertIn("MACR_LIGN_COUPE", texto)
                self.assertIn("COOR_ORIG=(1.85, 0.0)", texto)
                self.assertIn("COOR_EXTR=(1.85, 6.0)", texto)
                self.assertIn("COOR_ORIG=(0.0, -0.85)", texto)
                self.assertIn("COOR_EXTR=(4.2, -0.85)", texto)
                self.assertIn("IMPR_NOM_VARI='NON'", texto)


if __name__ == "__main__":
    unittest.main()
