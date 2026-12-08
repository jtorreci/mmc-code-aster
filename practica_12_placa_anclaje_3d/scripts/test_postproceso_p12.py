#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pruebas unitarias para el postproceso y la geometría de la Práctica 12."""

import io
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import anclaje_geom_smesh as geom_p12
import postproceso_p12 as post_p12


class TestGeometriaP12(unittest.TestCase):
    """Verifica la geometría 3D, volúmenes y clasificadores de anclaje_geom_smesh."""

    def test_verificar_geometria_ok(self) -> None:
        datos = geom_p12.verificar_geometria()
        self.assertTrue(datos["clasificadores_ok"])

    def test_volumenes_exactos(self) -> None:
        vols = geom_p12.volumenes_exactos()
        self.assertAlmostEqual(vols["vol_pedestal_semi_m3"], 0.112, places=9)
        self.assertAlmostEqual(vols["vol_placa_semi_m3"], 0.0020, places=9)
        self.assertAlmostEqual(vols["vol_pilar_semi_m3"], 0.0046, places=9)
        self.assertAlmostEqual(vols["vol_pedestal_completo_m3"], 0.224, places=9)

    def test_tracciones_cabeza_pilar(self) -> None:
        tr = geom_p12.tensiones_cabeza_pilar()
        self.assertAlmostEqual(tr["fy_unif_pa"], -10.0e6, places=2)
        self.assertAlmostEqual(tr["pendiente_fy_pa_m"], -900.0e6, places=2)
        self.assertAlmostEqual(tr["fy_borde_comp_pa"], -100.0e6, places=2)
        self.assertAlmostEqual(tr["fy_borde_trac_pa"], +80.0e6, places=2)
        self.assertAlmostEqual(tr["fx_cortante_pa"], 1.50e6, places=2)
        self.assertAlmostEqual(tr["mz_base_total_nm"], 135.0e3, places=2)

    def test_cli_verificar_geometria(self) -> None:
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = geom_p12.main(["--verificar-geometria"])
        self.assertEqual(rc, 0)
        salida = buf.getvalue()
        self.assertIn("Práctica 12", salida)
        self.assertIn("verificados", salida)


class TestAnaliticaP12(unittest.TestCase):
    """Verifica las fórmulas analíticas del número gordo (Navier y bloque fisurado)."""

    def test_navier_y_equilibrio_cabeza_120(self) -> None:
        r = post_p12.calcular_referencia_analitica(120.0e3)
        self.assertAlmostEqual(r.excentricidad_m, 0.3000, places=6)
        self.assertAlmostEqual(r.limite_nucleo_m, 0.50 / 6.0, places=6)
        self.assertAlmostEqual(r.navier_comp_mpa, -9.20, places=4)
        self.assertAlmostEqual(r.navier_trac_mpa, +5.20, places=4)
        # Equilibrio exacto de axil y momento del bloque triangular
        self.assertAlmostEqual(r.tri_comp_kn - r.tri_t_total_kn, 400.0, places=4)
        m_res = (
            r.tri_comp_kn * (0.25 - r.tri_c_m / 3.0)
            + r.tri_t_total_kn * post_p12.X_PERNO
        )
        self.assertAlmostEqual(m_res, 120.0, places=4)
        # Equilibrio exacto del bloque rectangular
        self.assertAlmostEqual(r.rect_comp_kn - r.rect_t_total_kn, 400.0, places=4)
        m_rect = (
            r.rect_comp_kn * (0.25 - 0.5 * r.rect_y_c_m)
            + r.rect_t_total_kn * post_p12.X_PERNO
        )
        self.assertAlmostEqual(m_rect, 120.0, places=4)
        self.assertGreater(r.tri_fs_deslizamiento, 3.0)

    def test_navier_y_equilibrio_base_135(self) -> None:
        r = post_p12.calcular_referencia_analitica(135.0e3)
        self.assertAlmostEqual(r.excentricidad_m, 0.3375, places=6)
        self.assertAlmostEqual(r.navier_comp_mpa, -10.10, places=4)
        self.assertAlmostEqual(r.navier_trac_mpa, +6.10, places=4)
        self.assertAlmostEqual(r.tri_comp_kn - r.tri_t_total_kn, 400.0, places=4)
        m_res = (
            r.tri_comp_kn * (0.25 - r.tri_c_m / 3.0)
            + r.tri_t_total_kn * post_p12.X_PERNO
        )
        self.assertAlmostEqual(m_res, 135.0, places=4)
        self.assertAlmostEqual(r.tri_t_perno_kn, 71.03, places=2)
        self.assertGreater(r.sig_flex_placa_trac_mpa, post_p12.SY_PLACA / 1.0e6)


class TestParserYPostprocesoP12(unittest.TestCase):
    """Verifica el lector CSV de Code_Aster, perfiles, equilibrio y --demo."""

    def test_parser_multibloque_ultimo_instante(self) -> None:
        contenido = (
            "# comentario inicial\n"
            "##ASTER 16.05.00 CONCEPT 00000010\n"
            "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,EXTREMA,NOEUD,CMP,VALE\n"
            "siyy_pedestal ,0001,SIGM_NOEU , 1, 2.50000E-01, MIN , N1 , SIYY , -2.50000E+06\n"
            "siyy_pedestal ,0001,SIGM_NOEU , 1, 2.50000E-01, MAX , N2 , SIYY ,  1.00000E+04\n"
            "siyy_pedestal ,0001,SIGM_NOEU , 2, 1.00000E+00, MIN , N1 , SIYY , -1.80000E+07\n"
            "siyy_pedestal ,0001,SIGM_NOEU , 2, 1.00000E+00, MAX , N2 , SIYY ,  3.00000E+04\n"
            "vmis_pedestal ,0001,SIEQ_NOEU , 2, 1.00000E+00, MAX , N1 , VMIS ,  1.85000E+07\n"
            "vmis_placa    ,0001,SIEQ_NOEU , 2, 1.00000E+00, MAX , N3 , VMIS ,  2.82000E+08\n"
            "v1_placa      ,0001,VARI_NOEU , 2, 1.00000E+00, MAX , N3 , V1   ,  3.50000E-03\n"
            "axil_perno_trac,0001,SIEF_ELGA, 2, 1.00000E+00, MAX , M1 , N    ,  9.00000E+04\n"
            "axil_perno_comp,0001,SIEF_ELGA, 2, 1.00000E+00, MIN , M2 , N    , -1.00000E+04\n"
            "\n"
            "# segundo bloque: reacciones\n"
            "INTITULE,RESU,NOM_CHAM,NUME_ORDRE,INST,DX,DY,DZ\n"
            "reac_base     ,0001,REAC_NODA , 2, 1.00000E+00, -3.00000E+04, 2.80000E+05, 0.0\n"
            "\n"
            "# tercer bloque: desplazamientos\n"
            "INTITULE,NOEUD,RESU,NOM_CHAM,NUME_ORDRE,INST,DX,DY,DZ\n"
            "borde_trac    ,N10 ,0001,DEPL , 2, 1.00000E+00, 1.0E-4,  1.40000E-03, 0.0\n"
            "borde_comp    ,N11 ,0001,DEPL , 2, 1.00000E+00, 1.0E-4, -2.00000E-04, 0.0\n"
            "cabeza_centro ,N12 ,0001,DEPL , 2, 1.00000E+00, 2.1E-3, -1.00000E-04, 0.0\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            ruta = Path(tmp) / "res.csv"
            ruta.write_text(contenido, encoding="utf-8")
            et = post_p12.parsear_resumen_etapa(ruta, "Prueba")

        self.assertAlmostEqual(et.siyy_ped_min_mpa, -18.0, places=4)
        self.assertAlmostEqual(et.siyy_ped_max_mpa, 0.03, places=4)
        self.assertAlmostEqual(et.vmis_placa_max_mpa, 282.0, places=4)
        self.assertAlmostEqual(et.v1_placa_max, 0.0035, places=6)
        self.assertAlmostEqual(et.axil_perno_trac_kn, 90.0, places=4)
        self.assertAlmostEqual(et.axil_perno_comp_kn, -10.0, places=4)
        self.assertAlmostEqual(et.dy_borde_trac_mm, 1.4, places=4)

        eq = post_p12.comprobar_equilibrio_semimodelo(et)
        self.assertAlmostEqual(eq["error_vertical_kn"], 0.0, places=6)
        self.assertAlmostEqual(eq["error_horizontal_kn"], 0.0, places=6)
        self.assertAlmostEqual(eq["fs_friccion_fe"], 0.40 * 280.0 / 30.0, places=6)

        k_pal = post_p12.factor_efecto_palanca(90.0, 71.03)
        self.assertGreater(k_pal, 1.2)

    def test_perfil_apoyo_monolitico_vs_contacto(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            p_mono = Path(tmp) / "p_mono.csv"
            p_cont = Path(tmp) / "p_cont.csv"
            post_p12._escribir_csv_demo_perfil(p_mono, "apoyo_mono", False, -10.1e6)
            post_p12._escribir_csv_demo_perfil(p_cont, "apoyo_cont", True, -18.0e6)

            r_mono = post_p12.analizar_perfil_apoyo(p_mono)
            r_cont = post_p12.analizar_perfil_apoyo(p_cont)

        self.assertTrue(r_mono.tiene_traccion_irreal)
        self.assertGreater(r_mono.siyy_max_mpa, 5.0)
        self.assertFalse(r_cont.tiene_traccion_irreal)
        self.assertAlmostEqual(r_cont.siyy_max_mpa, 0.0, places=6)
        self.assertAlmostEqual(r_cont.ancho_comprimido_m, 0.19, places=2)

    def test_fichero_inexistente_lanza_tabla_error(self) -> None:
        with self.assertRaises(post_p12.TablaError):
            post_p12.leer_bloques_csv_aster(Path("/ruta/que/no/existe/p12.csv"))

    def test_cli_demo(self) -> None:
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = post_p12.main(["--demo"])
        self.assertEqual(rc, 0)
        salida = buf.getvalue()
        self.assertIn("PRÁCTICA 12", salida)
        self.assertIn("k_palanca", salida)
        self.assertIn("TRACCIÓN IRREAL", salida)
        self.assertIn("sin tracción (contacto unilateral)", salida)


if __name__ == "__main__":
    unittest.main()
