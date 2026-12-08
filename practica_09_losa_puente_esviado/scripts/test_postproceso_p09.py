#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Suite de pruebas unitarias de la Práctica 9 (losa de puente esviado).

Python 3 puro (solo librería estándar). Valida:
- Magnitudes analíticas ("número gordo") de la losa esviada 16 x 10 m, 40 deg.
- Verificación geométrica pura y compatibilidad Python 3.6 de losa_geom_smesh.py.
- Lectura de tablas CSV multi-bloque Code_Aster (UNITE=26) y perfiles diagonales
  MACR_LIGN_COUPE (UNITE=27), incluyendo comentarios '#' y espacios alrededor de comas.
- Modo --demo (código 0) y errores controlados (código 2 sin traceback).
- Sintaxis AST y reglas obligatorias de Code_Aster v16.5 en los 5 ficheros .comm.
"""

import ast
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
POSTPROCESO = SCRIPTS / "postproceso_p09.py"
GEOM_SCRIPT = SCRIPTS / "losa_geom_smesh.py"
FICHEROS_COMM = (
    SCRIPTS / "losa_puntual_gruesa.comm",
    SCRIPTS / "losa_puntual_fina.comm",
    SCRIPTS / "losa_capitel_lineal.comm",
    SCRIPTS / "losa_capitel_elastico.comm",
    SCRIPTS / "losa_unilateral.comm",
)

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import losa_geom_smesh as geom  # noqa: E402
import postproceso_p09 as pp  # noqa: E402

TOL_REL = 1.0e-4


def casi_igual(test, obtenido, esperado, tol=TOL_REL):
    test.assertAlmostEqual(obtenido, esperado, delta=max(abs(esperado) * tol, 1.0e-9))


class TestReferenciasAnaliticas(unittest.TestCase):
    """Comprueba todas las magnitudes del número gordo."""

    def test_cargas_y_geometria(self):
        ref = pp.calcular_referencias()
        casi_igual(self, ref.area_m2, 160.0)
        casi_igual(self, ref.dx_esviaje_m, 8.3909963)
        casi_igual(self, ref.gamma_kn_m3, 24.525)
        casi_igual(self, ref.g_propio_kn_m2, 15.94125)
        casi_igual(self, ref.p_total_kn_m2, 30.94125)
        casi_igual(self, ref.q_total_kn, 4950.60)
        casi_igual(self, ref.reaccion_media_kn, 825.10)

    def test_rigidez_momentos_y_flechas(self):
        ref = pp.calcular_referencias()
        casi_igual(self, ref.rigidez_d_mnm, 762.847222)
        casi_igual(self, ref.m0_orto_knm_m, 990.1200)
        casi_igual(self, ref.w0_orto_mm, 34.6114)
        casi_igual(self, ref.m0_apoyos_knm_m, 893.5833)
        casi_igual(self, ref.w0_apoyos_mm, 28.1912)
        casi_igual(self, ref.l_perp_m, 12.256711)
        casi_igual(self, ref.l_diag_obtusa_m, 12.087144)
        self.assertLess(ref.l_diag_obtusa_m, ref.l_diag_aguda_m)


class TestGeometriaPython36(unittest.TestCase):
    """Valida losa_geom_smesh.py fuera de Salome y su compatibilidad Python 3.6."""

    def test_verificar_geometria_cli(self):
        proc = subprocess.run(
            [sys.executable, str(GEOM_SCRIPT), "--verificar-geometria"],
            capture_output=True,
            text=True,
            timeout=60,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertIn("OK", proc.stdout)
        self.assertIn("160.00 m2", proc.stdout)

    def test_funciones_puras_y_clasificacion(self):
        info = geom.verificar_geometria()
        casi_igual(self, info["area_losa_m2"], 160.0)
        casi_igual(self, info["area_pad_m2"], 0.64)
        apoyos = info["apoyos"]
        self.assertEqual(len(apoyos), 6)
        for nom_ap, nom_pad in zip(geom.NOMBRES_APOYOS, geom.NOMBRES_PADS):
            xa, ya, _, _ = apoyos[nom_ap]
            self.assertEqual(geom.clasificar_cara_en_pad(xa, ya, apoyos), nom_pad)
        xc, yc = info["centro_xy"]
        self.assertIsNone(geom.clasificar_cara_en_pad(xc, yc, apoyos))

    def test_compatibilidad_python36(self):
        codigo = GEOM_SCRIPT.read_text(encoding="utf-8")
        self.assertNotIn("from __future__ import annotations", codigo)
        self.assertNotIn(":=", codigo)
        arbol = ast.parse(codigo)
        # No debe usar PEP 585 (list[...], dict[...], tuple[...]) en anotaciones
        for nodo in ast.walk(arbol):
            if isinstance(nodo, ast.Subscript) and isinstance(nodo.value, ast.Name):
                self.assertNotIn(
                    nodo.value.id,
                    ("list", "dict", "tuple", "set"),
                    msg="Anotación PEP 585 incompatible con Python 3.6 detectada.",
                )


class TestLecturaCSVYPerfiles(unittest.TestCase):
    """Comprueba la lectura tolerante de UNITE=26 y UNITE=27."""

    def test_lectura_cuatro_etapas_y_perfiles_demo(self):
        with tempfile.TemporaryDirectory() as tmp:
            rutas = pp.generar_csvs_demo(Path(tmp))
            eg = pp.leer_resultado_etapa(str(rutas["gruesa"]), "Puntual gruesa")
            ef = pp.leer_resultado_etapa(str(rutas["fina"]), "Puntual fina")
            ec = pp.leer_resultado_etapa(str(rutas["capitel"]), "Capitel rígido")
            eu = pp.leer_resultado_etapa(str(rutas["unilateral"]), "Unilateral")
            pc = pp.leer_perfil_diagonal(str(rutas["perfil_capitel"]), "Capitel rígido")
            pu = pp.leer_perfil_diagonal(str(rutas["perfil_unilateral"]), "Unilateral")

        ref = pp.calcular_referencias()
        for et in (eg, ef, ec, eu):
            casi_igual(self, et.suma_reacciones_kn, ref.q_total_kn, tol=1.0e-3)

        # Singularidad puntual y regularización con capitel
        self.assertGreater(ef.pico_momento_abs_knm_m, eg.pico_momento_abs_knm_m)
        self.assertLess(ec.pico_momento_abs_knm_m, ef.pico_momento_abs_knm_m)

        # Levantamiento lineal vs unilateral
        self.assertEqual(ec.apoyos_negativos, ["ap_i2", "ap_d2"])
        self.assertEqual(eu.apoyos_negativos, [])
        self.assertEqual(eu.apoyos_levantados, ["ap_i2", "ap_d2"])
        self.assertGreater(eu.dz_apoyos_mm["i2"], 0.0)

        # Perfiles diagonales
        self.assertEqual(pc.n_puntos, 41)
        self.assertEqual(pu.n_puntos, 41)
        casi_igual(self, pc.longitud_m, ref.l_diag_obtusa_m, tol=1.0e-3)

    def test_csv_con_espacios_comentarios_y_notacion_fortran(self):
        contenido = "\n".join([
            "# comentario inicial de Code_Aster",
            "   # segunda línea comentada",
            "  INTITULE , RESU , NOM_CHAM , NUME_ORDRE , DZ  ",
            " reac_i1 , resu , REAC_NODA , 1 ,  7.14500D+05 ",
            " reac_i2 , resu , REAC_NODA , 1 , -2.18400D+05 ",
            " reac_i3 , resu , REAC_NODA , 1 ,  1.97920D+06 ",
            " reac_d1 , resu , REAC_NODA , 1 ,  1.97920D+06 ",
            " reac_d2 , resu , REAC_NODA , 1 , -2.18400D+05 ",
            " reac_d3 , resu , REAC_NODA , 1 ,  7.14500D+05 ",
            "INTITULE, NOEUD, RESU, NOM_CHAM, NUME_ORDRE, DZ",
            "dz_centro, N1, resu, DEPL, 1, -1.50200D-02",
            "INTITULE, RESU, NOM_CHAM, NUME_ORDRE, EXTREMA, NOEUD, CMP, VALE",
            "mxx_ext, resu, EFGE_NOEU, 1, MAX, N1, MXX, 5.20D+05",
            "mxx_ext, resu, EFGE_NOEU, 1, MIN, N2, MXX, -7.80D+05",
            "myy_ext, resu, EFGE_NOEU, 1, MAX, N1, MYY, 2.40D+05",
            "myy_ext, resu, EFGE_NOEU, 1, MIN, N2, MYY, -7.10D+05",
            "mxy_ext, resu, EFGE_NOEU, 1, MAX, N1, MXY, 3.10D+05",
            "mxy_ext, resu, EFGE_NOEU, 1, MIN, N2, MXY, -3.90D+05",
        ]) + "\n"
        with tempfile.TemporaryDirectory() as tmp:
            ruta = Path(tmp) / "aster_real.csv"
            ruta.write_text(contenido, encoding="utf-8")
            et = pp.leer_resultado_etapa(str(ruta), "Test")
        casi_igual(self, et.reacciones_kn["i2"], -218.4)
        casi_igual(self, et.dz_centro_mm, -15.02)
        casi_igual(self, et.mxx_min_knm_m, -780.0)


class TestCLIYErrores(unittest.TestCase):
    """Verifica ejecución CLI de postproceso_p09.py."""

    def test_demo_exit_0(self):
        proc = subprocess.run(
            [sys.executable, str(POSTPROCESO), "--demo"],
            capture_output=True,
            text=True,
            timeout=60,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertNotIn("Traceback", proc.stderr)
        self.assertIn("4950.60 kN", proc.stdout)
        self.assertIn("6/6 magnitudes analíticas y flujo OK", proc.stdout)

    def test_sin_argumentos_exit_2(self):
        proc = subprocess.run(
            [sys.executable, str(POSTPROCESO)],
            capture_output=True,
            text=True,
            timeout=60,
        )
        self.assertEqual(proc.returncode, 2)
        self.assertNotIn("Traceback", proc.stderr)

    def test_fichero_inexistente_exit_2(self):
        proc = subprocess.run(
            [sys.executable, str(POSTPROCESO), "--capitel", "/no/existe_p09.csv"],
            capture_output=True,
            text=True,
            timeout=60,
        )
        self.assertEqual(proc.returncode, 2)
        self.assertNotIn("Traceback", proc.stderr)


class TestFicherosCommP9(unittest.TestCase):
    """Valida sintaxis AST y reglas Code_Aster v16.5 en los 5 ficheros .comm."""

    def test_reglas_comunes_code_aster_v165(self):
        for ruta in FICHEROS_COMM:
            with self.subTest(comm=ruta.name):
                texto = ruta.read_text(encoding="utf-8")
                ast.parse(texto)
                self.assertIn("DEBUT()", texto)
                self.assertIn("FIN()", texto)
                self.assertNotIn("DEFI_FICHIER", texto)
                self.assertIn("MODELISATION='DKT'", texto)
                self.assertIn("DIRECTION=(0.0, 0.0, -1.0)", texto)
                self.assertIn("ACTION=(", texto)
                self.assertIn("FORMAT='TABLEAU'", texto)
                self.assertIn("SEPARATEUR=','", texto)
                self.assertIn("UNITE=26", texto)
                self.assertIn("UNITE=80", texto)
                self.assertIn("NOM_CHAM=('DEPL', 'EFGE_NOEU', 'REAC_NODA')", texto)
                if "VARI_" in texto:
                    self.assertIn("IMPR_NOM_VARI='NON'", texto)

    def test_reglas_especificas_capitel_y_unilateral(self):
        cap = (SCRIPTS / "losa_capitel_lineal.comm").read_text(encoding="utf-8")
        self.assertIn("LIAISON_SOLIDE", cap)
        self.assertIn("MACR_LIGN_COUPE", cap)
        self.assertIn("UNITE=27", cap)
        self.assertIn("GROUP_NO='npad_i1'", cap)

        cap_el = (SCRIPTS / "losa_capitel_elastico.comm").read_text(encoding="utf-8")
        self.assertNotIn("LIAISON_SOLIDE=", cap_el)
        self.assertIn("MODELISATION='DIS_T'", cap_el)
        self.assertIn("CARA='K_T_D_N'", cap_el)
        self.assertIn("K_PILA / n_nodos", cap_el)
        self.assertIn("UNITE=27", cap_el)

        unil = (SCRIPTS / "losa_unilateral.comm").read_text(encoding="utf-8")
        self.assertIn("STAT_NON_LINE", unil)
        self.assertIn("LIAISON_SOLIDE", unil)
        self.assertIn("FORMULATION='LIAISON_UNIL'", unil)
        self.assertIn("DEFI_CONSTANTE(VALE=0.0)", unil)
        self.assertIn("DEFI_CONSTANTE(VALE=-1.0)", unil)
        self.assertIn("COEF_IMPO=cero", unil)
        self.assertIn("COEF_MULT=menos_uno", unil)
        self.assertNotIn("MATR_RIGI_SYME='OUI'", unil)
        self.assertIn("GROUP_NO='npad_i1'", unil)
        self.assertIn("UNITE=27", unil)


if __name__ == "__main__":
    unittest.main()


class TestCapitelElastico(unittest.TestCase):
    """La etapa de capitel elástico entra por CLI y se compara en el informe."""

    def test_cli_capitel_elastico_en_informe(self):
        import contextlib
        import io

        with tempfile.TemporaryDirectory() as tmp:
            rutas = pp.generar_csvs_demo(Path(tmp))
            salida = io.StringIO()
            with contextlib.redirect_stdout(salida):
                rc = pp.main([
                    "--fina", str(rutas["fina"]),
                    "--capitel", str(rutas["capitel"]),
                    "--capitel-elastico", str(rutas["capitel"]),
                    "--perfil-capitel-elastico", str(rutas["perfil_capitel"]),
                ])
        texto = salida.getvalue()
        self.assertEqual(rc, 0)
        self.assertIn("Capitel elástico", texto)
        self.assertIn("frente a", texto)
        self.assertIn("en puntual fina", texto)
        self.assertIn("en capitel rígido", texto)
        self.assertNotIn("Regularización", texto)
