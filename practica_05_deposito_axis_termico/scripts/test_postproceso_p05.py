# -*- coding: utf-8 -*-
"""Pruebas unitarias del postproceso y geometria de la Practica 5 (deposito AXIS)."""

import io
import math
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import deposito_geom_smesh as geom_p05
import postproceso_p05 as pp


class TestGeometriaDeposito(unittest.TestCase):
    """Comprueba la verificacion geometrica pura (sin Salome)."""

    def test_verificar_geometria_cotas_y_malla(self):
        res = geom_p05.verificar_geometria()
        self.assertAlmostEqual(res["r_int_m"], 6.0, places=9)
        self.assertAlmostEqual(res["espesor_m"], 0.30, places=9)
        self.assertAlmostEqual(res["r_ext_m"], 6.30, places=9)
        self.assertAlmostEqual(res["r_medio_m"], 6.15, places=9)
        self.assertAlmostEqual(res["altura_m"], 5.0, places=9)
        self.assertAlmostEqual(res["area_meridiana_m2"], 1.50, places=9)
        self.assertEqual(res["n_elem_quad4"], 300)
        self.assertEqual(res["n_nodos"], 357)
        self.assertAlmostEqual(res["razon_aspecto"], 2.0, places=9)
        self.assertEqual(res["nodo_pie_int"], (6.0, 0.0, 0.0))
        self.assertEqual(res["nodo_pie_ext"], (6.30, 0.0, 0.0))
        self.assertEqual(res["nodo_media_ext"], (6.30, 2.5, 0.0))


class TestNumeroGordoAnalitico(unittest.TestCase):
    """Verifica todas las formulas analiticas de la Practica 5."""

    def setUp(self):
        self.ng = pp.calcular_numero_gordo()

    def test_membrana_y_lame(self):
        self.assertAlmostEqual(self.ng["p_max_Pa"], 49050.0, places=6)
        self.assertAlmostEqual(self.ng["N_theta_0_N_m"], 301657.5, places=4)
        self.assertAlmostEqual(self.ng["sigma_mem_0_Pa"] / 1e6, 1.005525, places=6)
        self.assertAlmostEqual(self.ng["u_r_mem_0_m"] * 1e3, 0.2061326, places=5)
        self.assertAlmostEqual(self.ng["sigma_lame_int_0_Pa"] / 1e6, 1.00612, places=4)
        self.assertAlmostEqual(self.ng["sigma_lame_ext_0_Pa"] / 1e6, 0.95707, places=4)

    def test_borde_elastico_timoshenko(self):
        self.assertAlmostEqual(self.ng["D_flex_Nm"] / 1e6, 70.3125, places=6)
        self.assertAlmostEqual(self.ng["beta_m_inv"], 0.959069, places=5)
        self.assertAlmostEqual(self.ng["L_c_m"], math.pi / self.ng["beta_m_inv"], places=9)
        self.assertAlmostEqual(self.ng["M0_hidro_Nm_m"] / 1e3, 21.1028, places=3)
        self.assertAlmostEqual(self.ng["sigma_flex_hidro_0_Pa"] / 1e6, 1.4069, places=3)

    def test_conduccion_y_tension_termica(self):
        self.assertAlmostEqual(pp.temperatura_estacionaria(6.0), 20.0, places=9)
        self.assertAlmostEqual(pp.temperatura_estacionaria(6.30), 0.0, places=9)
        self.assertGreater(self.ng["T_media_log_C"], 9.85)
        self.assertLess(self.ng["T_media_log_C"], 10.0)
        self.assertAlmostEqual(self.ng["sigma_th_grad_Pa"] / 1e6, 3.75, places=9)
        self.assertGreater(self.ng["ratio_th_fctm"], 1.25)
        self.assertGreater(self.ng["ratio_th_mem0"], 3.70)

    def test_constantes_relajacion_lemaitre(self):
        self.assertAlmostEqual(self.ng["tau_uni"], 25.0, places=6)
        self.assertAlmostEqual(self.ng["tau_biax"], 40.0, places=6)
        self.assertAlmostEqual(self.ng["factor_relaj_biax"], math.exp(-99.0 / 40.0), places=9)
        self.assertGreater(self.ng["pct_relaj_biax"], 90.0)


class TestParserYPostprocesoCSV(unittest.TestCase):
    """Comprueba el parseo tolerante de CSVs de Code_Aster y el flujo completo."""

    def test_parser_multitabla_comentarios_y_espacios(self):
        texto = "\n".join([
            "#-----------------------------------------------------------",
            "# ASTER 16.5.0 : TABLA DE PRUEBA",
            "#",
            "INTITULE , RESU , NOM_CHAM , NUME_ORDRE , EXTREMA , NOEUD , CMP , VALE",
            "  mem_sizz_ext , resu , SIGM_NOEU , 1 , MAX , N1 , SIZZ , 1.00612D+06 ",
            "  mem_sizz_ext , resu , SIGM_NOEU , 1 , MIN , N51 , SIZZ , 0.00000D+00 ",
            "",
            "# SEGUNDA TABLA CONCATENADA",
            "INTITULE, ABSC_CURV, COOR_X, COOR_Y, SIZZ",
            "rad_test, 0.0, 6.0, 2.5, 5.0e5",
            "rad_test, 0.3, 6.3, 2.5, 5.0e5",
        ])
        tablas = pp.parsear_csv_code_aster(texto)
        self.assertIn("mem_sizz_ext", tablas)
        self.assertIn("rad_test", tablas)
        self.assertAlmostEqual(pp.extraer_extremo(tablas, "mem_sizz_ext", "MAX"), 1.00612e6, places=2)
        self.assertAlmostEqual(pp.extraer_extremo(tablas, "mem_sizz_ext", "MIN"), 0.0, places=9)
        n_th = pp.integrar_resultante_aro(tablas["rad_test"])
        self.assertAlmostEqual(n_th, 1.5e5, places=6)

    def test_evaluacion_demo_e_invarianza_equilibrio(self):
        csvs = pp.generar_csvs_demo()
        t_mem = pp.parsear_csv_code_aster(csvs["resultados_membrana.csv"])
        t_termo_r = pp.parsear_csv_code_aster(csvs["resultados_termoelastico.csv"])
        t_termo_p = pp.parsear_csv_code_aster(csvs["perfil_termoelastico.csv"])
        t_flu_h = pp.parsear_csv_code_aster(csvs["historia_fluencia.csv"])
        t_flu_p = pp.parsear_csv_code_aster(csvs["perfil_fluencia_final.csv"])

        metricas = pp.evaluar_resultados(t_mem, t_termo_r, t_termo_p, t_flu_h, t_flu_p)

        # Etapa 2: error membrana < 1 % y Lame ~ 0 %
        self.assertLess(abs(metricas["membrana"]["error_vs_membrana_pct"]), 1.0)
        self.assertAlmostEqual(metricas["membrana"]["error_vs_lame_pct"], 0.0, places=3)

        # Etapa 3: resultante hidrostatica a media altura exacta
        self.assertAlmostEqual(metricas["termoelastico"]["err_N_theta_y25_pct"], 0.0, places=3)

        # Etapa 4: relajacion > 90 % en SIYY termica pura e invarianza de N_theta
        self.assertGreater(metricas["fluencia"]["relajacion_siyy_media_pct"], 90.0)
        self.assertAlmostEqual(metricas["fluencia"]["variacion_N_theta_relaj_pct"], 0.0, places=4)
        # SIZZ a media altura permanece por encima del equilibrio hidrostatico (~0.50 MPa)
        self.assertGreater(metricas["fluencia"]["media_ext_sizz_t100_Pa"] / 1e6, 0.50)
        # pie_ext invierte signo desde traccion termica hacia compresion hidrostatica
        self.assertGreater(metricas["fluencia"]["pie_ext_siyy_t1_Pa"], 0.0)
        self.assertLess(metricas["fluencia"]["pie_ext_siyy_t100_Pa"], 0.0)

    def test_cli_demo_y_directorio_real(self):
        buf_demo = io.StringIO()
        with redirect_stdout(buf_demo):
            rc = pp.main(["--demo"])
        self.assertEqual(rc, 0)
        salida = buf_demo.getvalue()
        self.assertIn("NUMERO GORDO ANALITICO", salida)
        self.assertIn("RELAJACION POR FLUENCIA", salida)

        # Prueba con ficheros reales en directorio temporal
        csvs = pp.generar_csvs_demo()
        with tempfile.TemporaryDirectory() as tmpdir:
            for nombre, contenido in csvs.items():
                (Path(tmpdir) / nombre).write_text(contenido, encoding="utf-8")
            buf_dir = io.StringIO()
            with redirect_stdout(buf_dir):
                rc_dir = pp.main(["--dir", tmpdir])
            self.assertEqual(rc_dir, 0)
            self.assertIn("RESULTADOS CODE_ASTER", buf_dir.getvalue())


if __name__ == "__main__":
    unittest.main()
