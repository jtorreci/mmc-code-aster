#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pruebas unitarias para el postproceso y verificación geométrica de la Práctica 8."""

import io
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import postproceso_p08 as pp
import presa_geom_smesh as geom_mod


CSV_EXTREMOS_Y_CORONACION = """#
#--------------------------------------------------------------------------------
##ASTER 16.05.00 CONCEPT 00000021 CALCULE LE 07/12/2026 A 18:00:00 DE TYPE
#TABLE_SDASTER
INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,EXTREMA,NOEUD,CMP,VALE
siyy_presa      ,00000009,SIGM_NOEU       ,           1, 1.00000E+00,MAX     ,N12     ,SIYY    , 4.50000E+04
siyy_presa      ,00000009,SIGM_NOEU       ,           1, 1.00000E+00,MIN     ,N88     ,SIYY    ,-1.12000E+06
vmis_presa      ,00000009,SIEQ_NOEU       ,           1, 1.00000E+00,MAX     ,N88     ,VMIS    , 1.05000E+06

#
#--------------------------------------------------------------------------------
##ASTER 16.05.00 CONCEPT 00000022 CALCULE LE 07/12/2026 A 18:00:00 DE TYPE
#TABLE_SDASTER
INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,INST,ABSC_CURV,COOR_X,COOR_Y,COOR_Z,DX,DY
coronacion      ,N4      ,00000009,DEPL            ,           1, 0.00000E+00, 0.00000E+00, 0.00000E+00, 4.00000E+01, 0.00000E+00, 0.00000E+00, 0.00000E+00
coronacion      ,N4      ,00000009,DEPL            ,           2, 4.00000E-01, 0.00000E+00, 0.00000E+00, 4.00000E+01, 0.00000E+00,-1.35000E-03,-1.80000E-03
coronacion      ,N4      ,00000009,DEPL            ,           3, 1.00000E+00, 0.00000E+00, 0.00000E+00, 4.00000E+01, 0.00000E+00, 1.42000E-02,-1.50000E-03
"""


CSV_CONTACTO_BASE = """#
##ASTER 16.05.00 TABLE_SDASTER
INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,INST,ABSC_CURV,COOR_X,COOR_Y,COOR_Z,DX,DY,LAGS_C
contacto_depl   ,N10     ,00000009,DEPL            ,          14, 1.00000E+00, 0.00000E+00, 0.00000E+00, 0.00000E+00, 0.00000E+00, 2.00E-03, 3.50E-04, 0.00000E+00
contacto_depl   ,N11     ,00000009,DEPL            ,          14, 1.00000E+00, 4.00000E+00, 4.00000E+00, 0.00000E+00, 0.00000E+00, 2.00E-03, 1.20E-04, 0.00000E+00
contacto_depl   ,N12     ,00000009,DEPL            ,          14, 1.00000E+00, 8.00000E+00, 8.00000E+00, 0.00000E+00, 0.00000E+00, 2.00E-03,-1.00E-04,-1.50000E+05
contacto_depl   ,N13     ,00000009,DEPL            ,          14, 1.00000E+00, 1.80000E+01, 1.80000E+01, 0.00000E+00, 0.00000E+00, 2.00E-03,-6.00E-04,-5.00000E+05
contacto_depl   ,N14     ,00000009,DEPL            ,          14, 1.00000E+00, 2.80000E+01, 2.80000E+01, 0.00000E+00, 0.00000E+00, 2.00E-03,-1.10E-03,-9.00000E+05

#
##ASTER 16.05.00 TABLE_SDASTER
INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,INST,ABSC_CURV,COOR_X,COOR_Y,COOR_Z,CONT,JEU
contacto_estado ,N10     ,00000009,CONT_NOEU       ,          14, 1.00000E+00, 0.00000E+00, 0.00000E+00, 0.00000E+00, 0.00000E+00, 0.00000E+00, 3.50000E-04
contacto_estado ,N11     ,00000009,CONT_NOEU       ,          14, 1.00000E+00, 4.00000E+00, 4.00000E+00, 0.00000E+00, 0.00000E+00, 0.00000E+00, 1.20000E-04
contacto_estado ,N12     ,00000009,CONT_NOEU       ,          14, 1.00000E+00, 8.00000E+00, 8.00000E+00, 0.00000E+00, 0.00000E+00, 2.00000E+00, 0.00000E+00
contacto_estado ,N13     ,00000009,CONT_NOEU       ,          14, 1.00000E+00, 1.80000E+01, 1.80000E+01, 0.00000E+00, 0.00000E+00, 1.00000E+00, 0.00000E+00
contacto_estado ,N14     ,00000009,CONT_NOEU       ,          14, 1.00000E+00, 2.80000E+01, 2.80000E+01, 0.00000E+00, 0.00000E+00, 1.00000E+00, 0.00000E+00
"""


class TestNumeroGordoPresa(unittest.TestCase):
    """Comprueba exactitud del cálculo analítico de la Práctica 8."""

    def setUp(self):
        self.ref = pp.calcular_numero_gordo()

    def test_geometria_y_acciones(self):
        geom = self.ref["geometria"]
        acc = self.ref["acciones"]
        self.assertAlmostEqual(geom["area_m2"], 640.0, places=6)
        self.assertAlmostEqual(geom["x_W_m"], 9.5, places=6)
        self.assertAlmostEqual(geom["talud_ab"], 0.60, places=6)
        self.assertAlmostEqual(acc["W_N_m"], 2400.0 * 9.81 * 640.0, places=2)
        self.assertAlmostEqual(acc["F_w_N_m"], 0.5 * 9810.0 * 39.0 ** 2, places=2)
        self.assertAlmostEqual(acc["y_w_m"], 13.0, places=6)
        self.assertAlmostEqual(acc["u0_Pa"], 382590.0, places=2)

    def test_identidad_terzaghi_navier_subpresion_triangular(self):
        """Con u(x) lineal, Navier con subpresión = Navier total + u(x)."""
        sin = self.ref["escenarios"]["sin_subpresion"]
        plena = self.ref["escenarios"]["subpresion_plena"]
        u0 = self.ref["acciones"]["u0_Pa"]
        self.assertAlmostEqual(
            plena["sigma_pie_aa_Pa"], sin["sigma_pie_aa_Pa"] + u0, places=3
        )
        # En el pie de aguas abajo u(B) = 0, por lo que coincide exactamente
        self.assertAlmostEqual(
            plena["sigma_pie_ab_Pa"], sin["sigma_pie_ab_Pa"], places=3
        )

    def test_regla_tercio_central_y_efecto_drenaje(self):
        sin = self.ref["escenarios"]["sin_subpresion"]
        dren = self.ref["escenarios"]["drenada_tercio"]
        plena = self.ref["escenarios"]["subpresion_plena"]

        # Sin subpresión y con drenaje en B/3: pie aguas arriba en compresión
        self.assertLess(sin["sigma_pie_aa_Pa"], 0.0)
        self.assertEqual(sin["en_tercio_central"], 1.0)
        self.assertLess(dren["sigma_pie_aa_Pa"], 0.0)
        self.assertEqual(dren["en_tercio_central"], 1.0)

        # Con subpresión plena: tracción clara en pie AA y salida del tercio central
        self.assertGreater(plena["sigma_pie_aa_Pa"], 60.0e3)
        self.assertEqual(plena["en_tercio_central"], 0.0)
        self.assertGreater(plena["l_grieta_m"], 2.5)

        # Estabilidad al deslizamiento: seguro con mu=0.95, falla con mu=0.75 sin drenaje
        self.assertGreater(plena["FS_desl_caract"], 1.15)
        self.assertLess(plena["FS_desl_diseno"], 1.00)
        self.assertGreater(dren["FS_desl_diseno"], 1.15)

    def test_grieta_usbr_convergida(self):
        usbr = self.ref["grieta_usbr"]
        self.assertGreater(usbr["L_grieta_m"], 5.0)
        self.assertLess(usbr["L_grieta_m"], 7.5)
        self.assertLess(usbr["sigma_pie_ab_Pa"], -770.0e3)


class TestParserCodeAster(unittest.TestCase):
    """Comprueba la lectura tolerante de tablas CSV de Code_Aster v16.5."""

    def test_parseo_multi_tabla_extremos_y_coronacion(self):
        tablas = pp.leer_tablas_code_aster(CSV_EXTREMOS_Y_CORONACION, es_texto=True)
        self.assertEqual(len(tablas), 2)
        res = pp.extraer_extremos_y_coronacion(tablas)
        self.assertAlmostEqual(res["extremos"]["siyy_presa"]["MIN"], -1.12e6, places=1)
        self.assertAlmostEqual(res["extremos"]["vmis_presa"]["MAX"], 1.05e6, places=1)
        self.assertEqual(len(res["coronacion"]), 3)
        self.assertAlmostEqual(res["coronacion"][-1]["INST"], 1.0, places=6)
        self.assertAlmostEqual(res["coronacion"][-1]["DX"], 0.0142, places=6)

    def test_analisis_perfil_base(self):
        # Perfil lineal exacto igual a Navier sin subpresión sobre [0, 28] m
        ref = pp.calcular_numero_gordo()
        s0 = ref["escenarios"]["sin_subpresion"]["sigma_pie_aa_Pa"]
        sB = ref["escenarios"]["sin_subpresion"]["sigma_pie_ab_Pa"]
        lineas = [
            "# Perfil sintético",
            "INTITULE,ABSC_CURV,COOR_X,COOR_Y,SIXX,SIYY,SIXY",
        ]
        for i in range(29):
            x = float(i)
            siyy = s0 + (sB - s0) * (x / 28.0)
            lineas.append(
                "perfil , {:8.3f} , {:8.3f} , 0.200 , 0.0 , {:12.3f} , 266446.607".format(
                    x, x, siyy
                )
            )
        tablas = pp.leer_tablas_code_aster("\n".join(lineas), es_texto=True)
        perf = pp.analizar_perfil_base(tablas)
        self.assertAlmostEqual(perf["N_total_integrada_N_m"], ref["acciones"]["W_N_m"], delta=10.0)
        self.assertAlmostEqual(perf["SIYY_eff_pie_aa_Pa"], s0 + ref["acciones"]["u0_Pa"], delta=10.0)
        self.assertGreater(perf["L_traccion_efectiva_m"], 2.0)

    def test_analisis_contacto_base(self):
        tablas = pp.leer_tablas_code_aster(CSV_CONTACTO_BASE, es_texto=True)
        cont = pp.analizar_contacto_base(tablas)
        self.assertEqual(cont["n_nodos"], 5)
        self.assertEqual(cont["n_abiertos"], 2)
        self.assertEqual(cont["n_adheridos"], 2)
        self.assertEqual(cont["n_deslizantes"], 1)
        # Último abierto en x=4, primer cerrado en x=8 -> L_grieta = 6.0 m
        self.assertAlmostEqual(cont["L_grieta_contacto_m"], 6.0, places=5)
        self.assertAlmostEqual(cont["max_apertura_JEU_m"], 3.5e-4, places=8)
        self.assertAlmostEqual(cont["LAGS_C_min_Pa"], -9.0e5, places=1)
        # Integral por trapecios de -LAGS_C:
        # [0,4]:0; [4,8]:0.5*150e3*4=300e3; [8,18]:0.5*650e3*10=3250e3; [18,28]:0.5*1400e3*10=7000e3
        self.assertAlmostEqual(cont["N_eff_contacto_N_m"], 10550.0e3, places=1)


class TestIntegracionYGeometria(unittest.TestCase):
    """Pruebas de integración CLI, lectura en directorio y verificación geométrica."""

    def test_verificacion_geometria_pura(self):
        datos = geom_mod.verificar_geometria()
        self.assertAlmostEqual(datos["area_presa_m2"], 640.0, places=6)
        self.assertAlmostEqual(datos["area_cimiento_m2"], 2700.0, places=6)
        self.assertEqual(int(datos["aristas_presa"]), 4)
        self.assertEqual(int(datos["aristas_cimiento"]), 6)
        self.assertEqual(int(datos["aristas_conforme"]), 9)

    def test_cli_demo(self):
        buf = io.StringIO()
        with redirect_stdout(buf):
            codigo = pp.main(["--demo"])
        self.assertEqual(codigo, 0)
        salida = buf.getvalue()
        self.assertIn("MODO DEMO", salida)
        self.assertIn("DIAGNOSTICO DE CONTACTO UNILATERAL", salida)

    def test_cargar_resultados_reales_desde_directorio(self):
        with tempfile.TemporaryDirectory() as tmp:
            carpeta = Path(tmp)
            (carpeta / "resultados_presa_contacto.csv").write_text(
                CSV_EXTREMOS_Y_CORONACION, encoding="utf-8"
            )
            (carpeta / "contacto_base_presa.csv").write_text(
                CSV_CONTACTO_BASE, encoding="utf-8"
            )
            datos = pp.cargar_resultados_reales(carpeta)
            self.assertIn("etapa3_res", datos)
            self.assertIn("etapa3_contacto", datos)
            informe = pp.formatear_informe(pp.calcular_numero_gordo(), datos)
            self.assertIn("Longitud de grieta abierta: L_grieta = 6.00 m", informe)


if __name__ == "__main__":
    unittest.main()
