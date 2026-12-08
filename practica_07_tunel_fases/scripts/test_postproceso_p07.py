# -*- coding: utf-8 -*-
"""Pruebas unitarias para el postproceso y geometria de la Practica 7."""

import io
import math
from contextlib import redirect_stdout
from pathlib import Path
import tempfile
import unittest

import postproceso_p07 as p07
import tunel_geom_smesh as geom_p07


class TestAnaliticoP07(unittest.TestCase):
    """Comprueba las soluciones analiticas del numero gordo."""

    def test_kirsch_elastico(self):
        el = p07.kirsch_elastico()
        self.assertAlmostEqual(el["G_roca_Pa"], 800.0e6, places=2)
        self.assertAlmostEqual(el["u_r_el_m"] * 1e3, 7.500, places=4)
        self.assertAlmostEqual(el["u_r_geo_m"] * 1e3, 3.750, places=4)
        self.assertAlmostEqual(el["sigma_theta_pared_Pa"] / 1e6, 6.000, places=4)
        sr, st = p07.tensiones_kirsch_radial(p07.R_TUNEL)
        self.assertAlmostEqual(sr, 0.0, places=6)
        self.assertAlmostEqual(st, 6.0e6, places=2)

    def test_parametros_mohr_coulomb(self):
        mc = p07.parametros_mohr_coulomb()
        self.assertAlmostEqual(mc["N_phi"], 3.0, places=6)
        self.assertAlmostEqual(mc["sigma_cm_Pa"] / 1e6, 2.0 * 0.45 * math.sqrt(3.0), places=6)
        self.assertAlmostEqual(mc["p_i_cr_Pa"] / 1e6, 1.11028857, places=5)
        self.assertAlmostEqual(mc["lambda_cr"], 0.62990381, places=5)
        self.assertAlmostEqual(mc["u_r_cr_m"] * 1e3, 4.72427858, places=4)

    def test_radio_plastico_y_convergencia_no_asociada(self):
        rp = p07.radio_plastico(0.0)
        self.assertGreater(rp / p07.R_TUNEL, 1.50)
        self.assertLess(rp / p07.R_TUNEL, 1.70)
        self.assertAlmostEqual(rp, 6.22830, places=4)

        # Contraste directo con integracion numerica de Simpson de la EDO de flujo
        u_ana = p07.convergencia_no_asociada(0.0)
        mc = p07.parametros_mohr_coulomb()
        n_phi = mc["N_phi"]
        n_psi = mc["N_psi"]
        cot_phi = p07.C_ROCA / math.tan(math.radians(p07.PHI_DEG))
        n = 1000
        dr = (rp - p07.R_TUNEL) / n
        suma = 0.0
        for i in range(n + 1):
            r = p07.R_TUNEL + i * dr
            w = 1.0 if i in (0, n) else (4.0 if i % 2 == 1 else 2.0)
            sr = cot_phi * ((r / p07.R_TUNEL) ** (n_phi - 1.0) - 1.0)
            st = n_phi * sr + mc["sigma_cm_Pa"]
            dsr = sr - p07.P0
            dst = st - p07.P0
            er = (1.0 + p07.NU_ROCA) / p07.E_ROCA * ((1.0 - p07.NU_ROCA) * dsr - p07.NU_ROCA * dst)
            et = (1.0 + p07.NU_ROCA) / p07.E_ROCA * ((1.0 - p07.NU_ROCA) * dst - p07.NU_ROCA * dsr)
            suma += w * (r ** n_psi) * (er + n_psi * et)
        u_rp = (1.0 + p07.NU_ROCA) / p07.E_ROCA * (p07.P0 - mc["p_i_cr_Pa"]) * rp
        u_num = ((rp ** n_psi) * u_rp - suma * dr / 3.0) / (p07.R_TUNEL ** n_psi)

        self.assertAlmostEqual(u_ana, u_num, places=7)
        self.assertAlmostEqual(u_ana * 1e3, 15.2556, places=3)

        # La dilatancia psi=10 deg incrementa la convergencia respecto a psi=0
        df = p07.convergencia_duncan_fama(0.0)
        self.assertGreater(u_ana, df["u_psi0_exacta_m"])
        self.assertGreater(df["u_psi0_exacta_m"], df["u_clasica_m"])

    def test_perfil_tensiones_mc_continuo_en_Rp(self):
        rp = p07.radio_plastico(0.0)
        sr_izq, st_izq = p07.tensiones_mc_radial(rp - 1.0e-7, p_i=0.0)
        sr_der, st_der = p07.tensiones_mc_radial(rp + 1.0e-7, p_i=0.0)
        self.assertAlmostEqual(sr_izq, sr_der, delta=10.0)
        self.assertAlmostEqual(st_izq, st_der, delta=10.0)
        mc = p07.parametros_mohr_coulomb()
        self.assertAlmostEqual(sr_izq, mc["p_i_cr_Pa"], delta=50.0)
        self.assertAlmostEqual(st_izq, 2.0 * p07.P0 - mc["p_i_cr_Pa"], delta=50.0)

    def test_rigidez_y_equilibrios_convergencia_confinamiento(self):
        rig = p07.rigidez_sostenimiento()
        self.assertAlmostEqual(rig["ks_lame_Pa_m"] / 1e6, 516.5844, places=3)
        self.assertAlmostEqual(rig["ks_delgado_Pa_m"] / 1e6, 488.2812, places=3)

        # Verificacion limite de anillo delgado (e / R -> 0)
        rig_fino = p07.rigidez_sostenimiento(espesor=1.0e-4)
        self.assertAlmostEqual(rig_fino["relacion_delgado_lame"], 1.0, places=4)

        eq_inm = p07.equilibrio_convergencia_confinamiento(0.00)
        eq_dif = p07.equilibrio_convergencia_confinamiento(0.50)

        # En equilibrio: p_eq == ks * (u_eq - u_0)
        self.assertAlmostEqual(
            eq_inm["p_eq_Pa"],
            rig["ks_lame_Pa_m"] * eq_inm["delta_u_rev_m"],
            delta=1.0,
        )
        self.assertAlmostEqual(
            eq_dif["p_eq_Pa"],
            rig["ks_lame_Pa_m"] * eq_dif["delta_u_rev_m"],
            delta=1.0,
        )

        # Inmediato: elastico, carga elevada; diferido: menor axil (~48% ahorro)
        self.assertFalse(eq_inm["plastifica"])
        self.assertTrue(eq_dif["plastifica"])
        self.assertAlmostEqual(eq_inm["p_eq_Pa"] / 1e6, 1.6908, places=3)
        self.assertAlmostEqual(eq_dif["p_eq_Pa"] / 1e6, 0.8788, places=3)
        reduccion = 100.0 * (1.0 - eq_dif["N_eq_N_m"] / eq_inm["N_eq_N_m"])
        self.assertGreater(reduccion, 45.0)
        self.assertLess(reduccion, 52.0)


class TestParserYEtapasCSV(unittest.TestCase):
    """Comprueba la lectura de tablas CSV con formato real de Code_Aster."""

    def test_lectura_csv_con_comentarios_y_tablas_multiples(self):
        contenido = """
#--------------------------------------------------------------------------------
#ASTER 16.05.00 CONCEPT tab_ext CALCULE LE 07/12/2026
#
INTITULE ,  NOM_CHAM , EXTREMA ,  INST ,    VALE
v2_max   , VARI_NOEU , MAX     , 0.200 , 0.00000E+00
v2_max   , VARI_NOEU , MAX     , 1.000 , 2.45000E-03
#
# Segunda tabla concatenada en la misma unidad 26
INTITULE    , NOEUD , INST  , COOR_X , COOR_Y ,     DX       ,    DY
grc_hastial , N1    , 0.200 , 4.000  , 0.000  , -3.75000E-03 , 0.00000E+00
grc_hastial , N1    , 0.600 , 4.000  , 0.000  , -7.50000E-03 , 0.00000E+00
grc_hastial , N1    , 1.000 , 4.000  , 0.000  , -1.90056E-02 , 0.00000E+00
"""
        with tempfile.TemporaryDirectory() as tmp:
            ruta = Path(tmp) / "tabla_test.csv"
            ruta.write_text(contenido, encoding="utf-8")
            tablas = p07.leer_tablas_code_aster(ruta)
            self.assertIn("v2_max", tablas)
            self.assertIn("grc_hastial", tablas)
            self.assertEqual(len(tablas["v2_max"]), 2)
            self.assertAlmostEqual(tablas["v2_max"][1]["VALE"], 2.45e-3)
            self.assertEqual(len(tablas["grc_hastial"]), 3)
            self.assertAlmostEqual(tablas["grc_hastial"][2]["DX"], -1.90056e-2)

    def test_flujo_completo_cuatro_etapas_sinteticas(self):
        ref = p07.resumen_analitico_completo()
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)

            # Etapa 1
            (d / "resultados_tunel_elastico.csv").write_text(
                "# Etapa 1\n"
                "INTITULE, NOEUD, DX, DY\n"
                "geo_hastial, N1, -3.750e-3, 0.0\n"
                "geo_clave,   N2,  0.0,     -3.750e-3\n"
                "exc_hastial, N1, -1.125e-2, 0.0\n"
                "exc_clave,   N2,  0.0,     -1.125e-2\n"
                "INTITULE, NOEUD, SIXX, SIYY, SIZZ\n"
                "sig_hastial_exc, N1, 0.0, -6.000e6, -1.500e6\n",
                encoding="utf-8",
            )
            (d / "perfil_radial_elastico.csv").write_text(
                "INTITULE, ABSC_CURV, COOR_X, COOR_Y, SIXX, SIYY, SIZZ\n"
                "perf_el_sigm, 0.0, 4.0, 0.0, 0.0, -6.000e6, -1.500e6\n"
                "perf_el_sigm, 4.0, 8.0, 0.0, -2.250e6, -3.750e6, -1.500e6\n",
                encoding="utf-8",
            )

            # Etapa 2
            (d / "resultados_curva_caracteristica.csv").write_text(
                "INTITULE, EXTREMA, INST, VALE\n"
                "v1_max, MAX, 1.0, 1.2e-3\n"
                "v2_max, MAX, 1.0, 4.5e-3\n"
                "INTITULE, INST, DX, DY\n"
                "grc_hastial, 0.2, -3.7500e-3, 0.0\n"
                "grc_hastial, 0.6, -7.5000e-3, 0.0\n"
                "grc_hastial, 1.0, -1.90056e-2, 0.0\n",
                encoding="utf-8",
            )
            (d / "perfil_radial_mc.csv").write_text(
                "INTITULE, ABSC_CURV, COOR_X, COOR_Y, SIXX, SIYY, SIZZ\n"
                "perfil_mc_sigm, 0.0, 4.0, 0.0, 0.0, -1.559e6, -0.390e6\n"
                "perfil_mc_sigm, 2.2, 6.2, 0.0, -1.110e6, -4.890e6, -1.500e6\n"
                "INTITULE, ABSC_CURV, COOR_X, COOR_Y, V1, V2, V3\n"
                "perfil_mc_vari, 0.0, 4.0, 0.0, 1.2e-3, 4.5e-3, 1.0\n"
                "perfil_mc_vari, 2.2, 6.2, 0.0, 1.0e-5, 2.0e-5, 1.0\n"
                "perfil_mc_vari, 2.5, 6.5, 0.0, 0.0, 0.0, 0.0\n",
                encoding="utf-8",
            )

            # Etapa 3 (inmediato)
            eq_inm = ref["equilibrio_inmediato"]
            (d / "resultados_rev_inmediato.csv").write_text(
                "INTITULE, EXTREMA, INST, VALE\n"
                "mac_v2, MAX, 1.0, 0.0\n"
                "INTITULE, INST, DX, DY\n"
                "inm_hastial, 0.2, 0.0, 0.0\n"
                "inm_hastial, 1.0, {:.8e}, 0.0\n".format(-eq_inm["u_eq_m"]),
                encoding="utf-8",
            )
            (d / "perfil_radial_rev_inmediato.csv").write_text(
                "INTITULE, ABSC_CURV, COOR_X, COOR_Y, SIXX, SIYY, SIZZ\n"
                "perf_inm_rev_s, 0.0, 3.705, 0.0, 0.0, {:.6e}, -4.5e6\n"
                "perf_inm_rev_s, 0.29, 3.995, 0.0, {:.6e}, {:.6e}, -4.5e6\n".format(
                    -eq_inm["sigma_theta_media_Pa"],
                    -eq_inm["p_eq_Pa"],
                    -eq_inm["sigma_theta_media_Pa"],
                ),
                encoding="utf-8",
            )

            # Etapa 4 (diferido lambda_0 = 0.50)
            eq_dif = ref["equilibrio_diferido"]
            (d / "resultados_sostenimiento_fases.csv").write_text(
                "INTITULE, EXTREMA, INST, VALE\n"
                "mac_v2, MAX, 1.0, 2.1e-4\n"
                "INTITULE, INST, DX, DY\n"
                "f1_hastial, 0.2, -3.7500e-3, 0.0\n"
                "f1_hastial, 0.6, {:.8e}, 0.0\n"
                "f2_hastial, 0.6, 0.0, 0.0\n"
                "f2_hastial, 1.0, {:.8e}, 0.0\n".format(
                    -(3.7500e-3 + eq_dif["u_0_m"]),
                    -eq_dif["delta_u_rev_m"],
                ),
                encoding="utf-8",
            )
            (d / "perfil_radial_sostenimiento_fases.csv").write_text(
                "INTITULE, ABSC_CURV, COOR_X, COOR_Y, SIXX, SIYY, SIZZ\n"
                "perf_fas_rev_s, 0.0, 3.705, 0.0, 0.0, {:.6e}, -2.3e6\n"
                "perf_fas_rev_s, 0.29, 3.995, 0.0, {:.6e}, {:.6e}, -2.3e6\n"
                "INTITULE, ABSC_CURV, COOR_X, COOR_Y, V1, V2, V3\n"
                "perf_fas_roc_v, 0.0, 4.005, 0.0, 5.0e-5, 2.0e-4, 1.0\n"
                "perf_fas_roc_v, 0.25, 4.255, 0.0, 1.0e-6, 5.0e-6, 1.0\n"
                "perf_fas_roc_v, 0.50, 4.505, 0.0, 0.0, 0.0, 0.0\n".format(
                    -eq_dif["sigma_theta_media_Pa"],
                    -eq_dif["p_eq_Pa"],
                    -eq_dif["sigma_theta_media_Pa"],
                ),
                encoding="utf-8",
            )

            e1, e2, e3, e4 = p07._cargar_desde_directorio(d)
            self.assertAlmostEqual(e1["u_r_el_hastial_m"] * 1e3, 7.500, places=3)
            self.assertAlmostEqual(e1["err_max_perfil_st_pct"], 0.0, places=4)
            self.assertAlmostEqual(e2["u_r_pl_m"] * 1e3, 15.2556, places=3)
            self.assertAlmostEqual(e2["Rp_m"], 6.2, places=3)
            self.assertAlmostEqual(e3["N_eq_N_m"], eq_inm["N_eq_N_m"], delta=10.0)
            self.assertAlmostEqual(e4["u_0_m"], eq_dif["u_0_m"], places=6)
            self.assertAlmostEqual(e4["u_eq_m"], eq_dif["u_eq_m"], places=6)
            self.assertAlmostEqual(e4["N_eq_N_m"], eq_dif["N_eq_N_m"], delta=10.0)
            self.assertAlmostEqual(e4["Rp_m"], 4.255, places=3)

            buf = io.StringIO()
            with redirect_stdout(buf):
                rc = p07.main(["--dir-resultados", str(d)])
            self.assertEqual(rc, 0)
            self.assertIn("Reduccion de axil diferido/inmed.", buf.getvalue())

    def test_cli_demo_y_verificacion_geometria(self):
        res_geom = geom_p07.verificar_geometria()
        self.assertEqual(res_geom["segmentos_contorno_tunel"], 48)
        self.assertAlmostEqual(res_geom["relacion_L_R"], 8.0, places=6)

        buf = io.StringIO()
        with redirect_stdout(buf):
            rc_geom = geom_p07.main(["--verificar-geometria"])
            rc_demo = p07.main(["--demo"])
        self.assertEqual(rc_geom, 0)
        self.assertEqual(rc_demo, 0)
        self.assertIn("Verificacion OK.", buf.getvalue())
        self.assertIn("Curva caracteristica analitica muestreada", buf.getvalue())


if __name__ == "__main__":
    unittest.main()
