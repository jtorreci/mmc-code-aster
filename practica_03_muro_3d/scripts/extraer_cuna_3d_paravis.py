#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Macro ParaVis (paraview.simple) para extraer la cuña plástica 3D del muro.

Carga el fichero MED de resultados ``muro_3d_mc.rmed`` generado por
``muro_3d_mohr_coulomb.comm`` (semimodelo simétrico z en [0.0, 12.0] m),
reconstruye el muro completo de 24.0 m mediante reflexión respecto al plano
Z = 0, aísla la cuña tridimensional de plastificación mediante un filtro
``Threshold`` sobre la componente ``V2`` de ``VARI_NOEU`` (deformación
plástica desviadora acumulada) y exporta una captura isométrica y la malla
de la cuña en formato VTU para inspección posterior.

Uso desde ParaVis (Salome-Meca) o pvpython:

    pvpython extraer_cuna_3d_paravis.py --rmed muro_3d_mc.rmed --umbral 1e-4

También puede ejecutarse directamente en la consola Python de ParaVis o
mediante ``Tools -> Run Script`` editando las constantes por defecto.
"""

import argparse
import sys
from pathlib import Path
from typing import Optional, Sequence

# Valores por defecto configurables para ejecución directa desde GUI ParaVis
RMED_POR_DEFECTO = "muro_3d_mc.rmed"
CAMPO_VARI_POR_DEFECTO = "resu____VARI_NOEU"
COMPONENTE_V2_POR_DEFECTO = "V2"
UMBRAL_V2_POR_DEFECTO = 1.0e-4
SALIDA_PNG_POR_DEFECTO = "cuna_plastica_3d.png"
SALIDA_VTU_POR_DEFECTO = "cuna_plastica_3d.vtu"
RESOLUCION_PNG = (1600, 1000)


def _aplicar_threshold_v2(fuente, campo: str, componente: str, umbral: float):
    """Aplica Threshold sobre campo/componente compatible con ParaView 5.8-5.12."""
    from paraview.simple import Threshold

    umbral_filtro = Threshold(registrationName="CunaPlasticaV2", Input=fuente)
    umbral_filtro.Scalars = ["POINTS", campo]
    if hasattr(umbral_filtro, "ComponentMode"):
        umbral_filtro.ComponentMode = "Selected"
    if hasattr(umbral_filtro, "SelectedComponent"):
        # Con IMPR_NOM_VARI='NON', V1=0, V2=1, V3=2
        indice = {"V1": 0, "V2": 1, "V3": 2}.get(componente.upper(), 1)
        umbral_filtro.SelectedComponent = indice

    # Compatibilidad ParaView >= 5.10 (LowerThreshold / ThresholdMethod) y <= 5.9
    if hasattr(umbral_filtro, "LowerThreshold"):
        umbral_filtro.LowerThreshold = umbral
        umbral_filtro.UpperThreshold = 1.0e6
        if hasattr(umbral_filtro, "ThresholdMethod"):
            umbral_filtro.ThresholdMethod = "Above Upper Threshold"
            # Usar rango [umbral, 1e6] mediante método 'Between' si existe
            try:
                umbral_filtro.ThresholdMethod = "Between"
            except Exception:
                umbral_filtro.ThresholdMethod = "Above Upper Threshold"
                umbral_filtro.UpperThreshold = umbral
    elif hasattr(umbral_filtro, "ThresholdRange"):
        umbral_filtro.ThresholdRange = [umbral, 1.0e6]
    return umbral_filtro


def extraer_cuna_3d(
    ruta_rmed: str = RMED_POR_DEFECTO,
    umbral_v2: float = UMBRAL_V2_POR_DEFECTO,
    campo_vari: str = CAMPO_VARI_POR_DEFECTO,
    componente_v2: str = COMPONENTE_V2_POR_DEFECTO,
    salida_png: Optional[str] = SALIDA_PNG_POR_DEFECTO,
    salida_vtu: Optional[str] = SALIDA_VTU_POR_DEFECTO,
) -> None:
    """Ejecuta el pipeline ParaVis: MEDReader -> Reflect(Z=0) -> Threshold(V2)."""
    try:
        import paraview.simple as pvs
    except ImportError as exc:
        raise RuntimeError(
            "Este script requiere el entorno ParaVis/pvpython de Salome-Meca "
            "(módulo 'paraview.simple' no disponible en Python estándar)."
        ) from exc

    path_rmed = Path(ruta_rmed)
    if not path_rmed.is_file():
        raise FileNotFoundError(f"No se encuentra el fichero MED: {path_rmed}")

    pvs._DisableFirstRenderCameraReset()

    # 1. Carga del archivo .rmed y selección del instante final (t = 1.0)
    lector = pvs.MEDReader(registrationName="Muro3D_MC", FileNames=[str(path_rmed)])
    lector.UpdatePipeline()
    tiempos = getattr(lector, "TimestepValues", [])
    vista = pvs.GetActiveViewOrCreate("RenderView")
    if tiempos:
        vista.ViewTime = float(tiempos[-1])
        lector.UpdatePipeline(time=float(tiempos[-1]))

    # 2. Reconstrucción del muro completo de 24 m por simetría en Z = 0
    muro_completo = pvs.Reflect(registrationName="MuroCompleto24m", Input=lector)
    muro_completo.Plane = "Z Min"
    muro_completo.Center = 0.0
    muro_completo.CopyInput = 1
    muro_completo.UpdatePipeline()

    # 3. Aislamiento de la cuña tridimensional de plastificación (V2 >= umbral)
    cuna = _aplicar_threshold_v2(
        muro_completo, campo_vari, componente_v2, umbral_v2
    )
    cuna.UpdatePipeline()

    # 4. Cortes transversales de inspección en z = 0, z = 6 y z = 11.5 m
    for z_corte, etiqueta in ((0.0, "Corte_z0"), (6.0, "Corte_z6"), (11.5, "Corte_z115")):
        corte = pvs.Slice(registrationName=etiqueta, Input=lector)
        corte.SliceType = "Plane"
        corte.SliceType.Origin = [1.85, 3.0, z_corte]
        corte.SliceType.Normal = [0.0, 0.0, 1.0]
        corte.UpdatePipeline()

    # 5. Visualización: dominio completo semitransparente + cuña coloreada por V2
    disp_dom = pvs.Show(muro_completo, vista)
    disp_dom.Representation = "Surface"
    disp_dom.Opacity = 0.18

    disp_cuna = pvs.Show(cuna, vista)
    disp_cuna.Representation = "Surface"
    pvs.ColorBy(disp_cuna, ("POINTS", campo_vari, componente_v2))
    lut = pvs.GetColorTransferFunction(campo_vari)
    try:
        lut.ApplyPreset("Plasma (matplotlib)", True)
    except Exception:
        pass
    disp_cuna.SetScalarBarVisibility(vista, True)

    # Cámara isométrica mirando el trasdós parabólico y la cuña central
    vista.ViewSize = list(RESOLUCION_PNG)
    vista.CameraPosition = [-18.0, 16.0, 22.0]
    vista.CameraFocalPoint = [3.0, 1.5, 0.0]
    vista.CameraViewUp = [0.0, 1.0, 0.0]
    vista.ResetCamera()
    pvs.Render()

    if salida_png:
        pvs.SaveScreenshot(str(salida_png), vista, ImageResolution=list(RESOLUCION_PNG))
        print(f"Captura isométrica guardada en: {salida_png}")

    if salida_vtu:
        pvs.SaveData(str(salida_vtu), proxy=cuna)
        print(f"Cuña plástica 3D exportada en: {salida_vtu}")


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Macro ParaVis para reconstruir el muro completo de 24 m (Reflect "
            "Z=0) y aislar la cuña 3D de plastificación (Threshold V2)."
        )
    )
    parser.add_argument("--rmed", default=RMED_POR_DEFECTO, help="fichero .rmed de entrada")
    parser.add_argument(
        "--umbral",
        type=float,
        default=UMBRAL_V2_POR_DEFECTO,
        help="umbral inferior de V2 para aislar la cuña (por defecto 1e-4)",
    )
    parser.add_argument(
        "--campo",
        default=CAMPO_VARI_POR_DEFECTO,
        help="nombre del campo MED de variables internas",
    )
    parser.add_argument(
        "--png",
        default=SALIDA_PNG_POR_DEFECTO,
        help="ruta de la captura PNG isométrica",
    )
    parser.add_argument(
        "--vtu",
        default=SALIDA_VTU_POR_DEFECTO,
        help="ruta de exportación VTU de la cuña aislada",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _parser().parse_args(argv)
    try:
        extraer_cuna_3d(
            ruta_rmed=args.rmed,
            umbral_v2=args.umbral,
            campo_vari=args.campo,
            salida_png=args.png,
            salida_vtu=args.vtu,
        )
    except (RuntimeError, FileNotFoundError) as exc:
        print(f"extraer_cuna_3d_paravis: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
