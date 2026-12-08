#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pruebas unitarias para el postproceso y la geometria de la Practica 11."""

import io
import math
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import pasarela_geom_smesh as geom_p11
import postproceso_p11 as pp


class TestAnaliticoPractica11(unittest.TestCase):
    """Comprueba las formulas analiticas y el dimensionamiento fisico."""

    def setUp(self) -> None:
        self.ana = pp.calcular_analitico()

    def test_coherencia_con_script_geometria(self) -> None:
        g = geom_p11.verificar_geometria()
        self.assertAlmostEqual(g["A_viga"], self.ana["A_viga"], places=10)
        self.assertAlmostEqual(g["IY_viga"], self.ana["IY_viga"], places=10)
        self.assertAlmostEqual(g["m_tot"], self.ana["m_tot"], places=8)
        self.assertAlmostEqual(g["M1_star"], self.ana["M1_star"], places=8)
        self.assertAlmostEqual(g["EI_tot"], self.ana["EI_tot"], places=4)
        self.assertAlmostEqual(g["f1_eb"], self.ana["f1_eb"], places=8)
        self.assertAlmostEqual(g["f1_timo"], self.ana["f1_timo"], places=8)

    def test_frecuencia_en_banda_critica_peatonal(self) -> None:
        self.assertGreaterEqual(self.ana["f1_timo"], 1.95)
        self.assertLessEqual(self.ana["f1_timo"], 2.10)
        self.assertAlmostEqual(self.ana["M1_star"], 0.5 * self.ana["M_tot"], places=6)

    def test_flecha_estatica_cumple_l_500(self) -> None:
        self.assertLess(self.ana["w_sc_eb"], self.ana["w_lim_500"])
        self.assertLess(self.ana["w_sc_timo"], self.ana["w_lim_500"])
        self.assertAlmostEqual(self.ana["w_lim_500"], 0.064, places=9)
        # Tension maxima en acero S355 ampliamente por debajo de fy = 355 MPa
        self.assertLess(self.ana["sigma_viga_max"], 200.0e6)

    def test_rayleigh_code_aster_exacto_en_f1(self) -> None:
        w1 = self.ana["omega1"]
        alpha_ca = self.ana["AMOR_ALPHA"]
        beta_ca = self.ana["AMOR_BETA"]
        # En Code_Aster: C = AMOR_ALPHA * K + AMOR_BETA * M -> xi(w) = 0.5*(alpha*w + beta/w)
        xi_calc = 0.5 * (alpha_ca * w1 + beta_ca / w1)
        self.assertAlmostEqual(xi_calc, pp.XI_ESTRUCT, places=10)

    def test_resonancia_inaceptable_sin_tmd_y_confort_con_tmd(self) -> None:
        self.assertGreater(self.ana["a_res_sin_tmd"], 4.5)
        self.assertLess(self.ana["a_max_con_tmd"], pp.LIM_EUROCODE_VERT)
        self.assertGreater(self.ana["factor_reduccion"], 7.0)
        self.assertIn("Inaceptable", pp.clasificar_confort_setra(self.ana["a_res_sin_tmd"]))
        self.assertIn("Aceptable", pp.clasificar_confort_setra(self.ana["a_max_con_tmd"]))

    def test_den_hartog_formulas_y_desdoblamiento(self) -> None:
        mu = pp.MU_TMD
        self.assertAlmostEqual(self.ana["m_tmd"], mu * self.ana["M1_star"], places=8)
        self.assertAlmostEqual(
            self.ana["f_tmd"], self.ana["f1_timo"] / (1.0 + mu), places=8
        )
        xi_opt = math.sqrt(3.0 * mu / (8.0 * (1.0 + mu)))
        self.assertAlmostEqual(self.ana["xi_tmd"], xi_opt, places=10)
        self.assertLess(self.ana["f_split_1"], self.ana["f1_timo"])
        self.assertGreater(self.ana["f_split_2"], self.ana["f1_timo"])


class TestLecturaCSVCodeAster(unittest.TestCase):
    """Comprueba la lectura tolerante de tablas exportadas por IMPR_TABLE."""

    def test_parseo_completo_desde_directorio_temporal(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            carpeta = Path(tmp)

            # 1. resultados_pasarela_estatico.csv (multiples bloques con comentarios #)
            (carpeta / "resultados_pasarela_estatico.csv").write_text(
                "\n".join([
                    "#--------------------------------------------------------------------------------",
                    "#ASTER 16.05.00 CONCEPT tab_flecha",
                    "#",
                    "INTITULE     , NOEUD , RESU    , NOM_CHAM , NUME_ORDRE , COOR_X , COOR_Y , COOR_Z , DZ",
                    "centro_sc    , N116  , resu_sc , DEPL     , 1          , 16.0   , 1.5    , 0.0    , -6.185D-02",
                    "centro_tot   , N116  , resu_tot, DEPL     , 1          , 16.0   , 1.5    , 0.0    , -1.379D-01",
                    "",
                    "#ASTER 16.05.00 CONCEPT tab_ext",
                    "INTITULE      , RESU    , NOM_CHAM  , NUME_ORDRE , EXTREMA , CMP , VALE",
                    "dz_ext_sc     , resu_sc , DEPL      , 1          , MIN     , DZ  , -6.185E-02",
                    "dz_ext_sc     , resu_sc , DEPL      , 1          , MAX     , DZ  ,  0.000E+00",
                    "dz_ext_tot    , resu_tot, DEPL      , 1          , MIN     , DZ  , -1.379E-01",
                    "mfy_vigas_tot , resu_tot, EFGE_NOEU , 1          , MAX     , MFY ,  1.705E+06",
                    "",
                    "#ASTER 16.05.00 CONCEPT tab_reac",
                    "INTITULE     , RESU     , NOM_CHAM  , NUME_ORDRE , DZ",
                    "reac_izq_tot , resu_tot , REAC_NODA , 1          , 4.288E+05",
                    "reac_der_tot , resu_tot , REAC_NODA , 1          , 4.288E+05",
                ]),
                encoding="utf-8",
            )

            # 2. modos_sin_tmd.csv
            (carpeta / "modos_sin_tmd.csv").write_text(
                "\n".join([
                    "#ASTER 16.05.00 CONCEPT tab_modos",
                    "NUME_ORDRE , FREQ       , MASS_GENE",
                    "1          , 2.0410E+00 , 2.4150E+04",
                    "2          , 3.4820E+00 , 1.2400E+04",
                ]),
                encoding="utf-8",
            )

            # 3. frf_sin_tmd.csv
            (carpeta / "frf_sin_tmd.csv").write_text(
                "\n".join([
                    "#ASTER 16.05.00 CONCEPT tab_frf",
                    "INTITULE        , NOEUD , NOM_CHAM , FREQ   , DZ",
                    "frf_acce_centro , N116  , ACCE     , 1.50   , 0.220",
                    "frf_acce_centro , N116  , ACCE     , 2.04   , 5.120",
                    "frf_acce_centro , N116  , ACCE     , 2.50   , 0.310",
                    "frf_depl_centro , N116  , DEPL     , 2.04   , 0.0311",
                ]),
                encoding="utf-8",
            )

            # 4. modos_con_tmd.csv
            (carpeta / "modos_con_tmd.csv").write_text(
                "\n".join([
                    "#ASTER 16.05.00 CONCEPT tab_modos",
                    "NUME_ORDRE , FREQ       , MASS_GENE",
                    "1          , 1.7810E+00 , 2.7100E+04",
                    "2          , 2.2260E+00 , 2.1900E+04",
                ]),
                encoding="utf-8",
            )

            # 5. frf_con_tmd.csv (probando variante de columna DZ_M)
            (carpeta / "frf_con_tmd.csv").write_text(
                "\n".join([
                    "#ASTER 16.05.00 CONCEPT tab_frf",
                    "INTITULE        , NOEUD , NOM_CHAM , FREQ   , DZ_M",
                    "frf_acce_centro , N116  , ACCE     , 1.78   , 0.640",
                    "frf_acce_centro , N116  , ACCE     , 2.18   , 0.668",
                    "frf_depl_centro , N116  , DEPL     , 1.78   , 0.0051",
                    "frf_depl_tmd    , N232  , DEPL     , 1.94   , 0.0145",
                ]),
                encoding="utf-8",
            )

            datos = pp.cargar_desde_directorio(carpeta)
            self.assertAlmostEqual(datos["estatico"]["w_sc_centro"], 0.06185, places=6)
            self.assertAlmostEqual(datos["estatico"]["mfy_viga_max"], 1.705e6, places=1)
            self.assertAlmostEqual(datos["estatico"]["reac_izq_tot"], 4.288e5, places=1)
            self.assertAlmostEqual(datos["modos_sin"][0]["freq"], 2.041, places=5)
            self.assertAlmostEqual(datos["frf_sin"]["a_max"], 5.120, places=5)
            self.assertAlmostEqual(datos["modos_con"][0]["freq"], 1.781, places=5)
            self.assertAlmostEqual(datos["modos_con"][1]["freq"], 2.226, places=5)
            self.assertAlmostEqual(datos["frf_con"]["a_max"], 0.668, places=5)
            self.assertAlmostEqual(datos["frf_con"]["u_tmd_max"], 0.0145, places=6)

            # Ejecucion CLI sobre la carpeta temporal
            buf = io.StringIO()
            with redirect_stdout(buf):
                rc = pp.main(["--dir", str(carpeta)])
            self.assertEqual(rc, 0)
            salida = buf.getvalue()
            self.assertIn("EFICACIA DEL TMD", salida)
            self.assertIn("CUMPLE", salida)

    def test_cli_modo_demo(self) -> None:
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = pp.main(["--demo"])
        self.assertEqual(rc, 0)
        salida = buf.getvalue()
        self.assertIn("MODO DEMO", salida)
        self.assertIn("PRACTICA 11", salida)
        self.assertIn("EFICACIA DEL TMD", salida)


if __name__ == "__main__":
    unittest.main()
