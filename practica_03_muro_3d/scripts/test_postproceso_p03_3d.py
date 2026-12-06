#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Suite de regresión de la Práctica 3 (muro 3D con relleno parabólico).

Ejecución desde la raíz del libro:

    python3 -m unittest discover -s MMC/code_aster/practica_03_muro_3d/scripts -p "test_*.py"

Cobertura:
- Perfil parabólico h(z) en z = 0, 6.0, 11.5, 12.0 m y altura media h_bar.
- Referencias exactas por franjas 2D independientes y totales en semimuro
  (12 m) y muro completo (24 m).
- Verificación geométrica en Python puro de muro_3d_geom_smesh.py
  (--verificar-geometria), volúmenes exactos y clasificador de caras 3D.
- Lectura multi-sección de cortes 3D, efecto arco, integración total y
  relación de desplazamientos u_x(z=0) / u_x(z=12).
- Validación sintáctica (ast.parse) y grupos 3D de muro_3d_lineal.comm,
  muro_3d_mohr_coulomb.comm y extraer_cuna_3d_paravis.py.
- Modo --demo (exit 0) y errores controlados (exit 2 sin traceback).
"""

import ast
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
POSTPROCESO = SCRIPTS / "postproceso_p03_3d.py"
GEOM_SCRIPT = SCRIPTS / "muro_3d_geom_smesh.py"
PARAVIS_SCRIPT = SCRIPTS / "extraer_cuna_3d_paravis.py"
FICHEROS_COMM = (
    SCRIPTS / "muro_3d_lineal.comm",
    SCRIPTS / "muro_3d_mohr_coulomb.comm",
)

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import muro_3d_geom_smesh as geom3d  # noqa: E402
import postproceso_p03_3d as pp3  # noqa: E402

TOL_REL = 2.0e-4


def casi_igual(test, obtenido, esperado, tol=TOL_REL):
    test.assertAlmostEqual(obtenido, esperado, delta=abs(esperado) * tol)


class TestPerfilYFranjas3D(unittest.TestCase):
    """Comprueba h(z), franjas 2D en estaciones clave y totales exactos."""

    def test_altura_parabolica_y_media(self):
        casi_igual(self, pp3.altura_relleno(0.0), 6.0)
        casi_igual(self, pp3.altura_relleno(6.0), 5.125)
        casi_igual(self, pp3.altura_relleno(11.5), 2.7855903)
        casi_igual(self, pp3.altura_relleno(12.0), 2.5)
        casi_igual(self, pp3.altura_media_relleno(), 29.0 / 6.0)

    def test_referencias_por_franja(self):
        r0 = pp3.referencia_franja_2d(0.0)
        r6 = pp3.referencia_franja_2d(6.0)
        r115 = pp3.referencia_franja_2d(11.5)
        casi_igual(self, r0.ea_gran_kn_m, 151.834)
        casi_igual(self, r0.e0_kn_m, 227.751)
        casi_igual(self, r0.ea_coh_kn_m, 57.0454)

        casi_igual(self, r6.ea_gran_kn_m, 115.7608)
        casi_igual(self, r6.e0_kn_m, 173.6412)
        casi_igual(self, r6.ea_coh_kn_m, 36.1276)

        casi_igual(self, r115.ea_gran_kn_m, 42.6755)
        casi_igual(self, r115.e0_kn_m, 64.0133)
        casi_igual(self, r115.ea_coh_kn_m, 3.5621)

    def test_totales_semimuro_y_muro_completo(self):
        tot = pp3.totales_franjas_2d()
        casi_igual(self, tot.semi_ea_gran_kn, 1298.11)
        casi_igual(self, tot.semi_e0_kn, 1947.17)
        casi_igual(self, tot.semi_ea_coh_kn, 403.14)
        casi_igual(self, tot.full_ea_gran_kn, 2.0 * tot.semi_ea_gran_kn)
        casi_igual(self, tot.full_e0_kn, 2.0 * tot.semi_e0_kn)
        casi_igual(self, tot.full_ea_coh_kn, 2.0 * tot.semi_ea_coh_kn)


class TestGeometriaVerificacionPura(unittest.TestCase):
    """Comprueba muro_3d_geom_smesh.py en Python puro sin Salome."""

    def test_volumenes_exactos(self):
        vols = geom3d.volumenes_exactos()
        casi_igual(self, vols["vol_hormigon_m3"], 83.52)
        casi_igual(self, vols["vol_cim_neta_m3"], 1687.68)
        casi_igual(self, vols["vol_relleno_m3"], 823.60)
        casi_igual(self, vols["vol_suelo_m3"], 2511.28)

    def test_cli_verificar_geometria_exit_0(self):
        proc = subprocess.run(
            [sys.executable, str(GEOM_SCRIPT), "--verificar-geometria"],
            capture_output=True,
            text=True,
            timeout=120,
        )
        self.assertEqual(proc.returncode, 0)
        self.assertNotIn("Traceback", proc.stderr)
        for texto in ("83.52 m3", "2511.28 m3", "1298.11", "1947.17", "403.14"):
            self.assertIn(texto, proc.stdout)


class TestCortesYGlobales3D(unittest.TestCase):
    """Lectura de cortes 3D, efecto arco y relación u_x(0)/u_x(12)."""

    def test_corte_exacto_reproduce_franja_2d(self):
        z = 6.0
        h = pp3.altura_relleno(z)
        gam = pp3.gamma_suelo()
        ka = pp3.ka_rankine()
        lineas = ["COOR_Y,COOR_Z,SIXX,SIYY"]
        for i in range(26):
            y = h * i / 25.0
            prof = h - y
            sv = -(gam * prof + pp3.Q_SUP)
            sh = ka * sv
            lineas.append(f"{y:.6f},{z:.6f},{sh:.6e},{sv:.6e}")
        with tempfile.TemporaryDirectory() as tmp:
            ruta = Path(tmp) / "corte_z6.csv"
            ruta.write_text("\n".join(lineas) + "\n", encoding="utf-8")
            res = pp3.analizar_seccion_3d(str(ruta))
        casi_igual(self, res.eh_comp_kn_m, 115.760)
        casi_igual(self, res.razon_vs_gran, 1.0, tol=1.0e-4)

    def test_cli_cortes_y_globales_sinteticos(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            g_el = d / "g_el.csv"
            g_mc = d / "g_mc.csv"
            g_el.write_text(pp3._csv_global_sintetico_3d(False), encoding="utf-8")
            g_mc.write_text(pp3._csv_global_sintetico_3d(True), encoding="utf-8")
            cortes_mc = []
            for z, npts in ((0.0, 31), (6.0, 26), (11.5, 16)):
                ruta = d / f"mc_z{str(z).replace('.', '')}.csv"
                ruta.write_text(
                    pp3._csv_corte_sintetico_3d(z, True, npts), encoding="utf-8"
                )
                cortes_mc.append(str(ruta))
            proc = subprocess.run(
                [
                    sys.executable,
                    str(POSTPROCESO),
                    "--lineal",
                    str(g_el),
                    "--mc",
                    str(g_mc),
                    "--cortes-mc",
                    *cortes_mc,
                ],
                capture_output=True,
                text=True,
                timeout=120,
            )
        self.assertEqual(proc.returncode, 0)
        self.assertNotIn("Traceback", proc.stderr)
        for texto in ("efecto arco 3D", "u_x(0)/u_x(12)", "1298.11", "403.14"):
            self.assertIn(texto, proc.stdout)


class TestDemoErroresYComm3D(unittest.TestCase):
    """Modo --demo, errores controlados y validación AST de scripts 3D."""

    def test_demo_exit_0(self):
        proc = subprocess.run(
            [sys.executable, str(POSTPROCESO), "--demo"],
            capture_output=True,
            text=True,
            timeout=120,
        )
        self.assertEqual(proc.returncode, 0)
        self.assertNotIn("Traceback", proc.stderr)
        self.assertIn("13/13 referencias de franjas 2D", proc.stdout)

    def test_errores_controlados_exit_2(self):
        proc_vacio = subprocess.run(
            [sys.executable, str(POSTPROCESO)],
            capture_output=True,
            text=True,
            timeout=120,
        )
        self.assertEqual(proc_vacio.returncode, 2)
        self.assertNotIn("Traceback", proc_vacio.stderr)

        proc_inex = subprocess.run(
            [sys.executable, str(POSTPROCESO), "--mc", "/no/existe_3d.csv"],
            capture_output=True,
            text=True,
            timeout=120,
        )
        self.assertEqual(proc_inex.returncode, 2)
        self.assertNotIn("Traceback", proc_inex.stderr)

    def test_comm_3d_y_paravis_parsean_y_cumplen_contrato(self):
        grupos_esperados = {
            "hormigon",
            "suelo",
            "base",
            "laterales_x",
            "simetria_z",
            "extremo_z",
            "sobrecarga_3d",
            "coronacion_centro",
            "coronacion_extremo",
            "3D",
        }
        for ruta in FICHEROS_COMM:
            with self.subTest(comm=ruta.name):
                texto = ruta.read_text(encoding="utf-8")
                arbol = ast.parse(texto)
                cadenas = {
                    n.value
                    for n in ast.walk(arbol)
                    if isinstance(n, ast.Constant) and isinstance(n.value, str)
                }
                self.assertTrue(grupos_esperados.issubset(cadenas))
                self.assertIn("MACR_LIGN_COUPE", texto)
                self.assertIn("FORCE_FACE", texto)
                self.assertIn("IMPR_NOM_VARI='NON'", texto)

        arbol_pv = ast.parse(PARAVIS_SCRIPT.read_text(encoding="utf-8"))
        self.assertIsNotNone(arbol_pv)


if __name__ == "__main__":
    unittest.main()
