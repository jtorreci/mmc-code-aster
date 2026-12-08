#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pruebas unitarias para la Practica 4 (portico metalico: pandeo y P-Delta)."""

import contextlib
import io
import math
import tempfile
import unittest
from pathlib import Path

import portico_geom_smesh as geom_mod
import postproceso_p04 as pp


class TestAnaliticoPortico(unittest.TestCase):
    """Comprueba formulas analiticas de numero gordo (Etapas 1 a 4)."""

    def test_lineal_equilibrio_y_tension_servicio(self):
        an = pp.calcular_analitico_lineal()
        # Relacion de rigidez dintel/pilar
        self.assertAlmostEqual(an["rho"], 1.9343936, places=5)
        # Equilibrio de columna: M_base + M_nudo = (F_H / 2) * H = 45,0 kN*m
        self.assertAlmostEqual(
            an["m_base"] + an["m_nudo"],
            0.5 * pp.F_H_VIENTO * pp.ALTURA_H,
            places=6,
        )
        # Flecha lineal ~ 52,74 mm y momento base ~ 24,28 kN*m
        self.assertAlmostEqual(an["delta_0"] * 1.0e3, 52.7396, places=2)
        self.assertAlmostEqual(an["m_base"] / 1.0e3, 24.2848, places=2)
        # Seguridad aparente en calculo lineal: sigma_max < fy
        self.assertLess(an["sigma_max"], pp.FY_ACERO)
        self.assertGreater(an["ratio_plast"], 0.70)
        self.assertLess(an["ratio_plast"], 0.85)

    def test_pandeo_modos_1_y_2(self):
        pan = pp.calcular_analitico_pandeo()
        # Residuo de la ecuacion trascendente del modo 1 (traslacional)
        mu1 = pan["mu_1"]
        res1 = mu1 * math.cos(mu1) + 6.0 * pan["rho"] * math.sin(mu1)
        self.assertAlmostEqual(res1, 0.0, places=10)
        # Factor de longitud de pandeo traslacional entre 1 y 2
        self.assertGreater(pan["beta_1"], 1.0)
        self.assertLess(pan["beta_1"], 2.0)
        # Pandeo elastico claramente por debajo de la carga de plastificacion
        self.assertLess(pan["p_cr1_tim"], pan["p_cr1_eb"])
        self.assertLess(pan["p_cr1_eb"], pan["n_pl"])
        self.assertGreater(pan["lambda_bar"], 1.2)
        # Criterio EC3: alpha_cr << 10 exige calculo de 2.o orden
        self.assertLess(pan["alpha_cr_serv"], 2.0)
        # Modo 2 intraslacional muy superior al modo 1 traslacional
        self.assertGreater(pan["p_cr2_tim"], 3.0 * pan["p_cr1_tim"])
        self.assertAlmostEqual(pan["p_cr1_eb"] / 1.0e3, 738.75, places=1)
        self.assertAlmostEqual(pan["p_cr2_tim"] / 1.0e3, 2427.37, places=1)

    def test_segundo_orden_equilibrio_y_amplificacion(self):
        an_lin = pp.calcular_analitico_lineal()
        # Limite P = 0 coincide exactamente con el calculo lineal
        sol0 = pp.solucion_segundo_orden(0.0, pp.F_H_VIENTO)
        self.assertAlmostEqual(sol0["delta_exact"], an_lin["delta_0"], places=10)
        self.assertAlmostEqual(sol0["m_base"], an_lin["m_base"], places=6)

        # Equilibrio exacto de columna deformada en varios niveles de carga:
        # M_base + M_nudo = (F_H_eq / 2) * H + P * delta
        for p_kn in (150.0, 300.0, 450.0, 600.0):
            p = p_kn * 1.0e3
            f_h_eq = pp.F_H_VIENTO + 2.0 * pp.PHI_0_EC3 * p
            sol = pp.solucion_segundo_orden(p, f_h_eq)
            lhs = sol["m_base"] + sol["m_nudo"]
            rhs = 0.5 * f_h_eq * pp.ALTURA_H + p * sol["delta_exact"]
            self.assertAlmostEqual(lhs, rhs, places=5)
            # La solucion exacta concuerda en < 3% con 1/(1 - P/P_cr)
            err_rel = abs(sol["delta_exact"] - sol["delta_ec3"]) / sol["delta_exact"]
            self.assertLess(err_rel, 0.03)

        # En servicio (450 kN) + imperfeccion EC3 se supera claramente fy = 275 MPa
        sol_serv = pp.solucion_segundo_orden(
            pp.P_SERV, pp.F_H_VIENTO + 2.0 * pp.PHI_0_EC3 * pp.P_SERV
        )
        self.assertGreater(sol_serv["sigma_max"], 1.4 * pp.FY_ACERO)

        # Rechaza P >= P_cr1
        pan = pp.calcular_analitico_pandeo()
        with self.assertRaises(ValueError):
            pp.solucion_segundo_orden(pan["p_cr1_eb"], pp.F_H_VIENTO)

    def test_mapeo_instante_cargas(self):
        p0, fh0, himp0 = pp.instante_a_cargas(0.0)
        self.assertEqual((p0, fh0, himp0), (0.0, 0.0, 0.0))

        pv, fhv, himpv = pp.instante_a_cargas(pp.T_FIN_VIENTO)
        self.assertAlmostEqual(pv, 0.0, places=9)
        self.assertAlmostEqual(fhv, pp.F_H_VIENTO, places=9)
        self.assertAlmostEqual(himpv, 0.0, places=9)

        ps, fhs, himps = pp.instante_a_cargas(pp.T_SERV_NL)
        self.assertAlmostEqual(ps, pp.P_SERV, places=6)
        self.assertAlmostEqual(fhs, pp.F_H_VIENTO, places=6)
        self.assertAlmostEqual(himps, 3.0e3, places=6)

        pm, fhm, himpm = pp.instante_a_cargas(1.0)
        self.assertAlmostEqual(pm, pp.P_MAX_NL, places=6)
        self.assertAlmostEqual(fhm, pp.F_H_VIENTO, places=6)
        self.assertAlmostEqual(himpm, 4.0e3, places=6)


class TestParserAsterYDemo(unittest.TestCase):
    """Comprueba el lector tolerante de CSV Code_Aster y los modos CLI."""

    def test_parser_comentarios_espacios_y_crlf(self):
        muestra = (
            "#\r\n"
            "#-------------------------------------------\r\n"
            "##ASTER 16.05.00 CONCEPT 0000001a\r\n"
            "NUME_ORDRE , NUME_MODE , CHAR_CRIT\r\n"
            "         1 ,         1 , -7.32259E+00\r\n"
            "         2 ,         2 , -2.42666E+01\r\n"
            "\r\n"
            "# Segunda tabla\r\n"
            "INTITULE , RESU , NOM_CHAM , NUME_ORDRE , COOR_X , COOR_Y , DX\r\n"
            "modos_nudos , mod , DEPL , 1 , 0.000 , 6.000 ,  1.000E+00\r\n"
            "modos_nudos , mod , DEPL , 1 , 8.000 , 6.000 ,  1.000E+00\r\n"
            "modos_nudos , mod , DEPL , 2 , 0.000 , 6.000 ,  0.000E+00\r\n"
            "modos_nudos , mod , DEPL , 2 , 8.000 , 6.000 ,  0.000E+00\r\n"
        )
        modos = pp.extraer_resultados_pandeo_texto(muestra)
        self.assertEqual(len(modos), 2)
        self.assertAlmostEqual(modos[0]["p_cr"] / 1.0e3, 732.259, places=2)
        self.assertEqual(modos[0]["tipo"], "traslacional (sway)")
        self.assertAlmostEqual(modos[1]["p_cr"] / 1.0e3, 2426.66, places=1)
        self.assertEqual(modos[1]["tipo"], "intraslacional (no-sway)")

    def test_lectura_ficheros_csv_y_cli_dir(self):
        txt_lin, txt_pan, txt_nl = pp.generar_csv_demo()
        with tempfile.TemporaryDirectory() as tmpdir:
            carpeta = Path(tmpdir)
            (carpeta / "resultados_portico_lineal.csv").write_text(txt_lin, encoding="utf-8")
            (carpeta / "resultados_portico_pandeo.csv").write_text(txt_pan, encoding="utf-8")
            (carpeta / "resultados_portico_nolineal.csv").write_text(txt_nl, encoding="utf-8")

            res_lin = pp.extraer_resultados_lineal(carpeta / "resultados_portico_lineal.csv")
            res_pan = pp.extraer_resultados_pandeo(carpeta / "resultados_portico_pandeo.csv")
            res_nl = pp.extraer_resultados_nolineal(carpeta / "resultados_portico_nolineal.csv")

            self.assertAlmostEqual(res_lin["dx_nudo_izq"] * 1.0e3, 53.32, places=1)
            self.assertEqual(len(res_pan), 4)
            self.assertEqual(res_pan[0]["tipo"], "traslacional (sway)")
            self.assertEqual(len(res_nl), 27)
            # La flecha crece monotonicamente con P durante la Fase 2
            fase2 = [r["dx_nudo_izq"] for r in res_nl if r["inst"] >= pp.T_FIN_VIENTO]
            self.assertEqual(fase2, sorted(fase2))
            self.assertGreater(fase2[-1] / fase2[0], 6.0)

            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = pp.main(["--dir", str(carpeta)])
            self.assertEqual(rc, 0)
            salida = buf.getvalue()
            self.assertIn("ETAPA 3: PANDEO LINEAL", salida)
            self.assertIn("Conclusion critica en servicio", salida)

    def test_cli_demo_exit_0(self):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = pp.main(["--demo"])
        self.assertEqual(rc, 0)
        self.assertIn("[MODO DEMO]", buf.getvalue())


class TestGeometriaPortico(unittest.TestCase):
    """Comprueba verificacion geometrica pura de portico_geom_smesh.py."""

    def test_verificar_geometria(self):
        datos = geom_mod.verificar_geometria()
        self.assertEqual(datos["total_elementos_seg2"], 80)
        self.assertEqual(datos["total_nodos"], 81)
        self.assertEqual(len(datos["grupos_aristas"]), 3)
        self.assertEqual(len(datos["grupos_vertices"]), 5)

    def test_rechaza_arista_fuera_de_plano(self):
        with self.assertRaises(RuntimeError):
            geom_mod.clasificar_aristas_por_centroide([(0.0, 3.0, 0.5)])

    def test_cli_verificar_geometria_exit_0(self):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = geom_mod.main(["--verificar-geometria"])
        self.assertEqual(rc, 0)
        self.assertIn("VERIFICACION OK", buf.getvalue())


if __name__ == "__main__":
    unittest.main()
