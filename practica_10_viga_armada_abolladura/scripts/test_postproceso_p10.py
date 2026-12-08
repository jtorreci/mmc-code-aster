#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pruebas unitarias para el postproceso y la geometría de la Práctica 10."""

import io
import math
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import postproceso_p10 as p10
import viga_armada_geom_smesh as geom10


class TestNumeroGordoP10(unittest.TestCase):
    """Comprueba las fórmulas analíticas de referencia de la viga armada."""

    def setUp(self):
        self.ref = p10.calcular_numero_gordo()

    def test_propiedades_seccion(self):
        self.assertAlmostEqual(self.ref["esbeltez_alma"], 200.0, places=6)
        self.assertAlmostEqual(self.ref["esbeltez_ala"], 7.5, places=6)
        self.assertAlmostEqual(self.ref["I_z_m4"], 0.005184, places=9)
        self.assertAlmostEqual(self.ref["A_w_cm2"], 72.0, places=6)
        self.assertAlmostEqual(self.ref["W_el_cm3"], 8640.0, places=4)
        self.assertAlmostEqual(self.ref["W_pl_cm3"], 9360.0, places=4)

    def test_timoshenko_y_tensiones_lineales(self):
        self.assertAlmostEqual(self.ref["w_flex_mm"], 1.65344, places=4)
        self.assertAlmostEqual(self.ref["w_cort_mm"], 1.03175, places=4)
        self.assertAlmostEqual(self.ref["w_tim_mm"], 2.68519, places=4)
        self.assertAlmostEqual(self.ref["sigma_xx_ala_MPa"], 69.4444, places=3)
        self.assertAlmostEqual(self.ref["tau_med_MPa"], 27.7778, places=3)
        self.assertAlmostEqual(self.ref["tau_max_jour_MPa"], 30.0926, places=3)

    def test_bryan_timoshenko_y_capacidad_plastica(self):
        sr = self.ref["sin_rig"]
        cr = self.ref["con_rig"]

        self.assertAlmostEqual(sr["alpha"], 2.50, places=6)
        self.assertAlmostEqual(sr["k_tau_art"], 5.98, places=6)
        self.assertAlmostEqual(sr["tau_cr_art_MPa"], 28.3751, places=3)
        self.assertAlmostEqual(sr["V_cr_art_kN"], 204.3008, places=2)
        self.assertAlmostEqual(sr["P_cr_art_kN"], 408.6016, places=2)

        self.assertAlmostEqual(cr["alpha"], 1.25, places=6)
        self.assertAlmostEqual(cr["k_tau_art"], 7.90, places=6)
        self.assertAlmostEqual(cr["tau_cr_art_MPa"], 37.4855, places=3)
        self.assertAlmostEqual(cr["V_cr_art_kN"], 269.8957, places=2)
        self.assertAlmostEqual(cr["P_cr_art_kN"], 539.7914, places=2)

        # Ganancia por rigidizadores intermedios ~ +32,1 %
        self.assertAlmostEqual(self.ref["ganancia_rig_pct"], 32.107, places=2)

        # Capacidad plástica a cortante V_pl ~ 1475,7 kN (P_pl ~ 2951,4 kN)
        self.assertAlmostEqual(self.ref["V_pl_kN"], 1475.7066, places=2)
        self.assertAlmostEqual(self.ref["P_pl_V_kN"], 2951.4132, places=2)
        self.assertLess(sr["ratio_Vcr_Vpl"], 0.15)
        self.assertLess(cr["ratio_Vcr_Vpl"], 0.20)

        # Cota superior empotrada siempre mayor que articulada
        self.assertGreater(sr["P_cr_emp_kN"], sr["P_cr_art_kN"])
        self.assertGreater(cr["P_cr_emp_kN"], cr["P_cr_art_kN"])


class TestParseoCodeAsterCSV(unittest.TestCase):
    """Valida el lector tolerante de tablas UNITE=26 de Code_Aster."""

    def test_parsear_lineal_multitabla(self):
        contenido = """#--------------------------------------------------------------------------------
#ASTER 16.05.00 CONCEPT tab_depl CALCULE LE 07/12/2026
#
INTITULE          , RESU , NOM_CHAM , NUME_ORDRE , INST , NOEUD , DX , DY , DZ
flecha_ctr_inf , resu , DEPL     ,          1 , 0.0  , N10   , 0.0, -2.67000E-03, 0.0
flecha_ctr_alm, resu , DEPL     ,          1 , 0.0  , N11   , 0.0, -2.66000D-03, 0.0

#--------------------------------------------------------------------------------
#ASTER 16.05.00 CONCEPT tab_reac
INTITULE       , RESU , NOM_CHAM  , NUME_ORDRE , INST , DX , DY , DZ
reac_apoyo_izq , resu , REAC_NODA ,          1 , 0.0  , 0.0, 2.00000E+05, 0.0
reac_apoyo_der , resu , REAC_NODA ,          1 , 0.0  , 0.0, 2.00000E+05, 0.0

#--------------------------------------------------------------------------------
#ASTER 16.05.00 CONCEPT tab_alma_ctrl
INTITULE       , RESU     , NOM_CHAM  , NUME_ORDRE , INST , NOEUD , SIXX , SIYY , SIXY
sigm_alma_ctrl , resu_moy , SIGM_NOEU ,          1 , 0.0  , N50   , 1.0E+05, 0.0, -2.99000E+07

#--------------------------------------------------------------------------------
#ASTER 16.05.00 CONCEPT tab_ext
INTITULE  , NOM_CHAM  , NUME_ORDRE , INST , EXTREMA , NOEUD , CMP  , VALE
sixy_alma , SIGM_NOEU ,          1 , 0.0  , MAX     , N51   , SIXY ,  3.12000E+07
sixy_alma , SIGM_NOEU ,          1 , 0.0  , MIN     , N52   , SIXY , -3.14000E+07
sixx_alas , SIGM_NOEU ,          1 , 0.0  , MAX     , N60   , SIXX ,  7.05000E+07
vmis_alma , SIEQ_NOEU ,          1 , 0.0  , MAX     , N51   , VMIS ,  5.51000E+07
vmis_alas , SIEQ_NOEU ,          1 , 0.0  , MAX     , N60   , VMIS ,  7.08000E+07
"""
        with tempfile.TemporaryDirectory() as tmp:
            ruta = Path(tmp) / "resultados_viga_lineal.csv"
            ruta.write_text(contenido, encoding="utf-8")
            res = p10.parsear_lineal(ruta)

        self.assertAlmostEqual(res["flecha_ctr_inf_mm"], 2.67, places=4)
        self.assertAlmostEqual(res["flecha_ctr_alm_mm"], 2.66, places=4)
        self.assertAlmostEqual(res["reac_total_kN"], 400.0, places=4)
        self.assertAlmostEqual(res["tau_alma_ctrl_MPa"], 29.9, places=4)
        self.assertAlmostEqual(res["tau_alma_max_MPa"], 31.4, places=4)
        self.assertAlmostEqual(res["sigx_alas_max_MPa"], 70.5, places=4)
        self.assertAlmostEqual(res["vmis_alma_max_MPa"], 55.1, places=4)

    def test_parsear_pandeo_filtra_positivos_y_ordena(self):
        contenido = """#ASTER 16.05.00 CONCEPT tab_flamb
NUME_MODE , CHAR_CRIT
        1 , -1.25000E+00
        2 ,  1.25500E+00
        3 ,  1.61000E+00
        4 , -1.60500E+00
        5 ,  1.28000E+00
        6 ,  1.90000E+00
#ASTER 16.05.00 CONCEPT tab_mod_dz
INTITULE          , NOM_CHAM , NUME_ORDRE , EXTREMA , NOEUD , CMP , VALE
dz_alma_ext_mod , DEPL     ,          2 , MAX     , N88   , DZ  , 1.00000E+00
"""
        with tempfile.TemporaryDirectory() as tmp:
            ruta = Path(tmp) / "resultados_pandeo_sin_rig.csv"
            ruta.write_text(contenido, encoding="utf-8")
            res = p10.parsear_pandeo(ruta)

        self.assertEqual(res["n_autovalores_totales"], 6)
        self.assertEqual(res["n_positivos"], 4)
        self.assertAlmostEqual(res["lambda_1"], 1.255, places=6)
        self.assertAlmostEqual(res["P_cr_1_kN"], 502.0, places=4)
        # Orden ascendente estricto de los modos positivos
        lams = [m["char_crit"] for m in res["modos_positivos"]]
        self.assertEqual(lams, sorted(lams))
        self.assertAlmostEqual(res["modos_positivos"][0]["dz_max_alma"], 1.0, places=6)

    def test_parsear_gmni_curva_y_rigidez(self):
        contenido = """#ASTER 16.05.00 CONCEPT tab_curva
INTITULE                , NOM_CHAM , NUME_ORDRE , INST    , NOEUD , DX , DY           , DZ
nl_flecha_ctr    , DEPL     ,          1 , 0.00    , N1    , 0.0,  0.00000E+00 , 0.0
nl_flecha_ctr    , DEPL     ,          2 , 0.20    , N1    , 0.0, -1.34000E-03 , 0.0
nl_flecha_ctr    , DEPL     ,          3 , 1.00    , N1    , 0.0, -8.50000E-03 , 0.0
nl_dz_ctrl , DEPL     ,          1 , 0.00    , N2    , 0.0,  0.00000E+00 , 0.0
nl_dz_ctrl , DEPL     ,          2 , 0.20    , N2    , 0.0, -1.00000E-03 , 3.00000E-04
nl_dz_ctrl , DEPL     ,          3 , 1.00    , N2    , 0.0, -6.00000E-03 , 1.80000E-02
#ASTER 16.05.00 CONCEPT tab_ext_nl
INTITULE         , NOM_CHAM  , NUME_ORDRE , INST , EXTREMA , NOEUD , CMP  , VALE
dz_alma_ext_nl   , DEPL      ,          3 , 1.00 , MAX     , N20   , DZ   , 2.10000E-02
vmis_alma_ext_nl , SIEQ_NOEU ,          3 , 1.00 , MAX     , N20   , VMIS , 3.60000E+08
vmis_alas_ext_nl , SIEQ_NOEU ,          3 , 1.00 , MAX     , N30   , VMIS , 1.75000E+08
epsp_alma_ext_nl , VARI_NOEU ,          3 , 1.00 , MAX     , N20   , V1   , 2.50000E-03
#ASTER 16.05.00 CONCEPT tab_reac_nl
INTITULE    , NOM_CHAM  , NUME_ORDRE , INST , DY
reac_izq_nl , REAC_NODA ,          3 , 1.00 , 5.00000E+05
reac_der_nl , REAC_NODA ,          3 , 1.00 , 5.00000E+05
"""
        with tempfile.TemporaryDirectory() as tmp:
            ruta = Path(tmp) / "curva_gmni_viga.csv"
            ruta.write_text(contenido, encoding="utf-8")
            res = p10.parsear_gmni(ruta)

        self.assertEqual(res["n_pasos"], 3)
        self.assertAlmostEqual(res["P_max_kN"], 1000.0, places=4)
        self.assertAlmostEqual(res["flecha_max_mm"], 8.5, places=4)
        self.assertAlmostEqual(res["dz_alma_max_mm"], 21.0, places=4)
        self.assertAlmostEqual(res["ratio_dz_tw"], 3.5, places=4)
        self.assertAlmostEqual(res["vmis_alma_max_MPa"], 360.0, places=4)
        self.assertAlmostEqual(res["epsp_max_alma"], 0.0025, places=6)
        self.assertAlmostEqual(res["reac_total_fin_kN"], 1000.0, places=4)
        self.assertGreater(res["perdida_rigidez_pct"], 15.0)


class TestCLIDemoYGeometria(unittest.TestCase):
    """Comprueba modo --demo y la verificación geométrica en Python puro."""

    def test_cli_demo(self):
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = p10.main(["--demo"])
        salida = buf.getvalue()
        self.assertEqual(rc, 0)
        self.assertIn("MODO DEMO", salida)
        self.assertIn("MODE_FLAMB", salida)
        self.assertIn("GMNIA", salida)
        self.assertIn("408.6", salida)
        self.assertIn("539.8", salida)

    def test_verificar_geometria_puro(self):
        datos = geom10.verificar_geometria()
        self.assertEqual(int(datos["sin_rig"]["n_quad_total"]), 1728)
        self.assertEqual(int(datos["con_rig"]["n_quad_total"]), 1856)
        self.assertLessEqual(datos["sin_rig"]["aspect_ratio_max"], 1.25 + 1.0e-9)
        self.assertLessEqual(datos["con_rig"]["aspect_ratio_max"], 1.25 + 1.0e-9)

    def test_compatibilidad_python36_geom_smesh(self):
        fuente = (SCRIPTS_DIR / "viga_armada_geom_smesh.py").read_text(encoding="utf-8")
        self.assertNotIn("from __future__ import annotations", fuente)
        self.assertNotIn(":=", fuente)
        self.assertNotIn("list[", fuente)
        self.assertNotIn("dict[", fuente)
        self.assertNotIn("tuple[", fuente)


if __name__ == "__main__":
    unittest.main()
