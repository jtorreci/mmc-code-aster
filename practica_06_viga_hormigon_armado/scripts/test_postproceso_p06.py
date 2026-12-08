# -*- coding: utf-8 -*-
"""Pruebas unitarias para el postprocesador y la geometría de la Práctica 6."""

import io
import tempfile
import unittest
from contextlib import redirect_stdout, redirect_stderr
from pathlib import Path

import postproceso_p06 as pp
import viga_ha_geom_smesh as geom_script

CARPETA_SCRIPTS = Path(__file__).resolve().parent


class TestNumeroGordoP06(unittest.TestCase):
    """Comprueba las magnitudes analíticas de referencia de la viga de HA."""

    def setUp(self):
        self.ng = pp.calcular_numero_gordo()

    def test_geometria_y_esfuerzos_basicos(self):
        self.assertAlmostEqual(pp.A_S, 3.60e-3, places=9)
        self.assertAlmostEqual(self.ng["I_g_m4"], 1.0 * 0.50 ** 3 / 12.0, places=9)
        self.assertAlmostEqual(self.ng["M_max_Nm"], 315.0e3, places=3)
        self.assertAlmostEqual(self.ng["V_max_N"], 210.0e3, places=3)

    def test_fisuracion_y_capacidad_ultima(self):
        # M_fis = 2,9e6 * (1 * 0,50^2 / 6) = 120,833 kN*m/m
        self.assertAlmostEqual(self.ng["M_fis_Nm"], 120833.333333, places=2)
        self.assertAlmostEqual(self.ng["q_fis_Pa"], 26851.85185, places=2)
        self.assertAlmostEqual(self.ng["t_fis"], 26851.85185 / 70000.0, places=5)
        self.assertGreater(self.ng["M_sobre_Mfis"], 2.5)
        # Capacidad última alrededor de 760 kN*m/m -> servicio al ~41,5 %
        self.assertAlmostEqual(self.ng["M_u_085_Nm"] / 1.0e3, 759.85, delta=0.1)
        self.assertAlmostEqual(self.ng["q_u_085_Pa"] / 1.0e3, 168.85, delta=0.1)

    def test_flechas_y_tensiones_cuatro_etapas(self):
        # Etapa 1: w_1d_EB = 3,4573 mm, sigma_bruta = 7,560 MPa
        self.assertAlmostEqual(self.ng["w_1d_eb_m"] * 1.0e3, 3.4573, delta=0.002)
        self.assertAlmostEqual(self.ng["sigma_bruta_Pa"] / 1.0e6, 7.560, delta=0.005)
        # Etapa 2: sección homogeneizada ligeramente más rígida que la bruta
        self.assertLess(self.ng["w_hom_eb_m"], self.ng["w_1d_eb_m"])
        self.assertAlmostEqual(self.ng["sigma_c_inf_hom_Pa"] / 1.0e6, 6.878, delta=0.01)
        self.assertAlmostEqual(self.ng["sigma_s_hom_Pa"] / 1.0e6, 33.31, delta=0.05)
        # Etapa 3: sección fisurada instantánea (fuerte salto de flecha y acero)
        self.assertAlmostEqual(self.ng["x_cr_0_m"] * 1.0e3, 120.31, delta=0.1)
        self.assertAlmostEqual(self.ng["sigma_s_cr_0_Pa"] / 1.0e6, 213.47, delta=0.2)
        self.assertGreater(self.ng["w_ec2_0_m"] / self.ng["w_hom_eb_m"], 3.0)
        # Etapa 4: fluencia phi = 2,0 -> acero coarta parcialmente la fluencia
        self.assertGreater(self.ng["w_ec2_inf_m"], self.ng["w_ec2_0_m"])
        self.assertLess(self.ng["ratio_dif_ec2"], 1.0 + pp.PHI_FLUENCIA)
        self.assertGreater(self.ng["x_cr_inf_m"], self.ng["x_cr_0_m"])


class TestLecturaCsvYPostprocesoP06(unittest.TestCase):
    """Comprueba la lectura de CSV reales de Code_Aster y el modo --demo."""

    def test_demo_cli_completo(self):
        buf = io.StringIO()
        with redirect_stdout(buf):
            codigo = pp.main(["--demo"])
        self.assertEqual(codigo, 0)
        salida = buf.getvalue()
        self.assertIn("MODO DEMO", salida)
        self.assertIn("1. 1D POU_D_E lineal", salida)
        self.assertIn("2. 2D C_PLAN+BARRE lineal", salida)
        self.assertIn("3. 2D MAZARS instantáneo", salida)
        self.assertIn("4. 2D MAZARS diferido", salida)
        self.assertIn("y_NA =", salida)

    def test_lectura_carpeta_y_equilibrio_perfil(self):
        ng = pp.calcular_numero_gordo()
        with tempfile.TemporaryDirectory(prefix="test_p06_") as tmp:
            carpeta = Path(tmp)
            rutas = pp._escribir_demo_csvs(carpeta, ng)

            e1 = pp.parsear_etapa1_1d(rutas["etapa1"])
            self.assertAlmostEqual(e1["flecha_m"], ng["w_1d_eb_m"], delta=1.0e-7)
            self.assertAlmostEqual(e1["suma_reac_N"], pp.Q_CARGA * pp.L_VIGA, delta=1.0)

            e2 = pp.parsear_etapa2_2d_lineal(rutas["etapa2"])
            self.assertAlmostEqual(e2["sigma_s_Pa"], ng["sigma_s_hom_Pa"], delta=50.0)

            e3 = pp.parsear_etapa_nolineal(rutas["etapa3"])
            self.assertEqual(e3["n_pasos"], 26)
            self.assertAlmostEqual(float(e3["flecha_m"]), ng["w_ec2_0_m"], delta=1.0e-6)
            self.assertIsNotNone(e3["t_fis_num"])
            self.assertFalse(bool(e3["acero_plastificado"]))

            e4 = pp.parsear_etapa_nolineal(rutas["etapa4"])
            self.assertGreater(float(e4["flecha_m"]), float(e3["flecha_m"]))

            perf = pp.analizar_perfil_centro(rutas["perfil3"])
            self.assertAlmostEqual(perf["y_na_m"], ng["y_na_0_m"], delta=0.01)
            # Equilibrio de momentos respecto al eje de la armadura: M_c ~ 315 kN*m/m
            self.assertAlmostEqual(
                perf["M_hormigon_sobre_arm_Nm"], ng["M_max_Nm"], delta=12.0e3
            )

            buf = io.StringIO()
            with redirect_stdout(buf):
                codigo = pp.main(["--carpeta", str(carpeta)])
            self.assertEqual(codigo, 0)
            self.assertIn("relación diferida", buf.getvalue())

    def test_error_fichero_inexistente_devuelve_2(self):
        buf_err = io.StringIO()
        with redirect_stderr(buf_err):
            codigo = pp.main(["--etapa1", "/ruta/que/no/existe/p06.csv"])
        self.assertEqual(codigo, 2)
        self.assertIn("Error en postproceso_p06", buf_err.getvalue())

    def test_parser_tolera_comentarios_crlf_y_espacios(self):
        contenido = (
            "#\r\n"
            "#-------------------------------------------\r\n"
            "##ASTER 16.05.00 CONCEPT 00000001\r\n"
            "INTITULE, NOEUD , RESU , NOM_CHAM , NUME_ORDRE , DY\r\n"
            "dy_centro   , N31   , resu , DEPL     , 1          , -3.45730E-03 \r\n"
            "\r\n"
            "# segundo bloque\r\n"
            "INTITULE , RESU , NOM_CHAM , NUME_ORDRE , EXTREMA , NOEUD , CMP , VALE\r\n"
            "mfz_ext  , resu , EFGE_NOEU, 1          , MAXI_ABS, N31   , MFZ , 3.15000D+05\r\n"
        )
        with tempfile.TemporaryDirectory(prefix="test_p06_crlf_") as tmp:
            ruta = Path(tmp) / "crlf.csv"
            ruta.write_text(contenido, encoding="utf-8")
            res = pp.parsear_etapa1_1d(ruta)
            self.assertAlmostEqual(res["flecha_m"], 3.4573e-3, places=7)
            self.assertAlmostEqual(res["M_max_Nm"], 315.0e3, places=2)


class TestGeometriaYScriptsCommP06(unittest.TestCase):
    """Comprueba el script geométrico y las reglas de los ficheros .comm."""

    def test_verificar_geometria_pura(self):
        resumen = geom_script.verificar_geometria()
        self.assertEqual(resumen["elem_1d_seg2"], 60)
        self.assertEqual(resumen["nodos_1d"], 61)
        self.assertEqual(resumen["elem_2d_quad4"], 600)
        self.assertEqual(resumen["elem_2d_armadura"], 60)
        self.assertEqual(resumen["nodos_2d"], 671)
        self.assertAlmostEqual(resumen["aspect_ratio"], 2.0, places=6)

        buf = io.StringIO()
        with redirect_stdout(buf):
            codigo = geom_script.main(["--verificar-geometria"])
        self.assertEqual(codigo, 0)
        self.assertIn("OK", buf.getvalue())

    def test_reglas_code_aster_en_todos_los_comm(self):
        ficheros_comm = [
            "viga_ha_1d_lineal.comm",
            "viga_ha_2d_lineal.comm",
            "viga_ha_2d_mazars.comm",
            "viga_ha_2d_diferido.comm",
        ]
        for nombre in ficheros_comm:
            ruta = CARPETA_SCRIPTS / nombre
            self.assertTrue(ruta.is_file(), "Falta {}".format(nombre))
            texto = ruta.read_text(encoding="utf-8")
            self.assertIn("DEBUT()", texto)
            self.assertIn("FIN()", texto)
            self.assertNotIn("DEFI_FICHIER", texto)
            self.assertIn("UNITE=26", texto)
            self.assertIn("UNITE=80", texto)
            # Cada POST_RELEVE_T debe usar ACTION=_F(
            n_post = texto.count("POST_RELEVE_T(")
            n_action = texto.count("ACTION=_F(")
            self.assertGreater(n_post, 0)
            self.assertEqual(n_post, n_action, "POST_RELEVE_T sin ACTION=_F en " + nombre)
            if "VARI_NOEU" in texto:
                self.assertIn("IMPR_NOM_VARI='NON'", texto)


if __name__ == "__main__":
    unittest.main()
