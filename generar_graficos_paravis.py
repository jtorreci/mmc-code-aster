# -*- coding: utf-8 -*-
"""Generador unificado de gráficos ParaVis / ParaView para las prácticas MMC.

Vuelca automáticamente a PNG en alta resolución tanto las vistas de PREPROCESO
(mallas conformes 2D y 3D en Surface With Edges) como los resultados clave de:
- Práctica 1: mallas maciza y con agujero, tensión elástica y bandas plásticas V1.
- Práctica 2: malla conforme bimaterial (general y zoom), SIXX elástico vs. MC,
  plastificación V2 y dilatancia V1.
- Práctica 3: malla tetraédrica 3D parabólica, deformada reflejada a 24 m,
  campo V2 con paleta clara (Cool to Warm), extracción de la cuña 3D con
  Threshold y cortes transversales en z = 0, 6 y 11.5 m.

Compatible con Python 3.6+ y ParaView 5.11 (Salome-Meca v2023 Windows/Linux).
Uso en modo batch:
    pvbatch generar_graficos_paravis.py --work-dir D:\\v2023\\WORK\\mmc_practicas
"""

from __future__ import print_function

import argparse
import os
import sys

try:
    import paraview.simple as pvs
except ImportError:
    pvs = None


def _require_paraview():
    if pvs is None:
        print("ERROR: este script debe ejecutarse con pvbatch / pvpython / ParaVis.", file=sys.stderr)
        sys.exit(2)


def _open_med(path):
    """Abre un fichero .med o .rmed con MEDReader (o OpenDataFile) y actualiza."""
    if not os.path.isfile(path):
        raise FileNotFoundError("No existe el fichero MED: {}".format(path))
    try:
        reader = pvs.MEDReader(FileNames=[path])
    except Exception:
        reader = pvs.OpenDataFile(path)
    if reader is None:
        raise RuntimeError("No se pudo abrir con ParaView: {}".format(path))
    for prop in ("AllArrays", "AllTimeSteps"):
        if hasattr(reader, prop):
            try:
                setattr(reader, prop, 1)
            except Exception:
                pass
    if hasattr(reader, "GenerateVectors"):
        try:
            reader.GenerateVectors = 1
        except Exception:
            pass
    reader.UpdatePipeline()
    return reader


def _go_last_timestep(reader, view):
    times = []
    try:
        times = list(reader.TimestepValues)
    except Exception:
        times = []
    if times:
        view.ViewTime = times[-1]
        reader.UpdatePipeline(time=times[-1])
        return times[-1]
    return 0.0


def _find_array(source, suffixes):
    info = source.GetDataInformation()
    for loc, data_info in (("POINTS", info.GetPointDataInformation()),
                           ("CELLS", info.GetCellDataInformation())):
        if data_info is None:
            continue
        n = data_info.GetNumberOfArrays()
        names = [data_info.GetArrayInformation(i).GetName() for i in range(n)]
        for suf in suffixes:
            for name in names:
                if name == suf or name.endswith("____" + suf) or name.endswith("_" + suf) or suf in name:
                    return loc, name
    return None, None


def _get_array_range(source, location, array_name, component=None):
    info = source.GetDataInformation()
    dinfo = info.GetPointDataInformation() if location == "POINTS" else info.GetCellDataInformation()
    arr = dinfo.GetArrayInformation(array_name)
    if arr is None:
        return (0.0, 1.0)
    if component is None or component == "Magnitude":
        return arr.GetComponentRange(-1)
    ncomp = arr.GetNumberOfComponents()
    for i in range(ncomp):
        if arr.GetComponentName(i) == component:
            return arr.GetComponentRange(i)
    std_map = {
        "SIXX": 0, "SIYY": 1, "SIZZ": 2, "SIXY": 3, "SIXZ": 4, "SIYZ": 5,
        "EPXX": 0, "EPYY": 1, "EPZZ": 2, "EPXY": 3,
        "VMIS": 0,
        "V1": 0, "V2": 1, "V3": 2,
        "DX": 0, "DY": 1, "DZ": 2,
    }
    idx = std_map.get(component, 0)
    if idx < ncomp:
        return arr.GetComponentRange(idx)
    return arr.GetComponentRange(0)


def _new_view(width, height, is_3d=False):
    view = pvs.CreateView("RenderView")
    view.ViewSize = [width, height]
    view.Background = [1.0, 1.0, 1.0]
    if hasattr(view, "UseColorPaletteForBackground"):
        view.UseColorPaletteForBackground = 0
    view.OrientationAxesVisibility = 1
    if not is_3d:
        view.InteractionMode = "2D"
    return view


def _style_colorbar(disp, view, title):
    disp.SetScalarBarVisibility(view, True)
    lut = pvs.GetColorTransferFunction(disp.ColorArrayName[1])
    bar = pvs.GetScalarBar(lut, view)
    bar.Title = title
    bar.ComponentTitle = ""
    bar.TitleColor = [0.05, 0.05, 0.05]
    bar.LabelColor = [0.05, 0.05, 0.05]
    bar.TitleFontSize = 22
    bar.LabelFontSize = 18
    bar.ScalarBarThickness = 22
    bar.ScalarBarLength = 0.70
    return lut, bar


def _apply_preset(lut, preset_name):
    for candidate in (preset_name, "Cool to Warm", "Blue to Red Rainbow"):
        try:
            if lut.ApplyPreset(candidate, True):
                return
        except Exception:
            pass


def _color_display(disp, view, location, array_name, component, title, preset="Cool to Warm", clim=None):
    if component and component != "Magnitude":
        pvs.ColorBy(disp, (location, array_name, component))
    else:
        pvs.ColorBy(disp, (location, array_name))
    lut, _bar = _style_colorbar(disp, view, title)
    _apply_preset(lut, preset)
    if clim is not None:
        lut.RescaleTransferFunction(clim[0], clim[1])
    else:
        disp.RescaleTransferFunctionToDataRange(True, False)
    return lut


def _set_camera_2d(view, bounds, pad=1.08, right_shift=0.07):
    dx = max(bounds[1] - bounds[0], 1e-6)
    dy = max(bounds[3] - bounds[2], 1e-6)
    cx = 0.5 * (bounds[0] + bounds[1]) + right_shift * dx
    cy = 0.5 * (bounds[2] + bounds[3])
    dist = max(dx, dy) * 2.2
    view.CameraPosition = [cx, cy, dist]
    view.CameraFocalPoint = [cx, cy, 0.0]
    view.CameraViewUp = [0.0, 1.0, 0.0]
    view.CameraParallelProjection = 1
    aspect = float(view.ViewSize[0]) / float(max(view.ViewSize[1], 1))
    view.CameraParallelScale = 0.5 * max(dy, dx / aspect) * pad


def _set_camera_3d_iso(view, bounds, pos_dir=(-1.25, 0.78, 1.25), zoom=0.66):
    cx = 0.5 * (bounds[0] + bounds[1])
    cy = 0.5 * (bounds[2] + bounds[3])
    cz = 0.5 * (bounds[4] + bounds[5])
    diag = ((bounds[1] - bounds[0]) ** 2 + (bounds[3] - bounds[2]) ** 2 + (bounds[5] - bounds[4]) ** 2) ** 0.5
    view.CameraFocalPoint = [cx, cy, cz]
    view.CameraPosition = [cx + pos_dir[0] * diag * zoom,
                           cy + pos_dir[1] * diag * zoom,
                           cz + pos_dir[2] * diag * zoom]
    view.CameraViewUp = [0.0, 1.0, 0.0]


def _save_png(view, out_path, width, height):
    pvs.Render(view)
    pvs.SaveScreenshot(out_path, view, ImageResolution=[width, height])
    print("  [PNG] {}".format(out_path))


def _clear_scene():
    for proxy in list(pvs.GetSources().values()):
        try:
            pvs.Delete(proxy)
        except Exception:
            pass
    for view in list(pvs.GetViews()):
        try:
            pvs.Delete(view)
        except Exception:
            pass


def _make_warp(source, scale_factor, is_3d=True):
    loc, depl_arr = _find_array(source, ("DEPL",))
    if not depl_arr or loc != "POINTS" or not is_3d:
        return source
    warp = pvs.WarpByVector(Input=source)
    warp.Vectors = ["POINTS", depl_arr]
    warp.ScaleFactor = scale_factor
    warp.UpdatePipeline()
    return warp


def _render_mesh_2d(med_path, out_path, width, height, bounds=None, edge_width=1.0, pad=1.06):
    if not os.path.isfile(med_path):
        print("  [OMITIDO] No encontrada malla: {}".format(med_path))
        return None
    _clear_scene()
    view = _new_view(width, height, is_3d=False)
    src = _open_med(med_path)
    disp = pvs.Show(src, view)
    disp.Representation = "Surface With Edges"
    disp.DiffuseColor = [0.85, 0.93, 0.93]
    disp.EdgeColor = [0.02, 0.28, 0.28]
    if hasattr(disp, "LineWidth"):
        disp.LineWidth = edge_width
    b = bounds if bounds is not None else src.GetDataInformation().GetBounds()
    _set_camera_2d(view, b, pad=pad, right_shift=0.0)
    _save_png(view, out_path, width, height)
    return out_path


def _render_mesh_3d(med_path, out_path, width, height, pos_dir=(-1.20, 0.72, 1.18), zoom=0.62):
    if not os.path.isfile(med_path):
        print("  [OMITIDO] No encontrada malla 3D: {}".format(med_path))
        return None
    _clear_scene()
    view = _new_view(width, height, is_3d=True)
    src = _open_med(med_path)
    disp = pvs.Show(src, view)
    disp.Representation = "Surface With Edges"
    disp.DiffuseColor = [0.85, 0.93, 0.93]
    disp.EdgeColor = [0.03, 0.28, 0.28]
    if hasattr(disp, "LineWidth"):
        disp.LineWidth = 0.8
    _set_camera_3d_iso(view, src.GetDataInformation().GetBounds(), pos_dir=pos_dir, zoom=zoom)
    _save_png(view, out_path, width, height)
    return out_path


# ---------------------------------------------------------------------------
# PRÁCTICA 1: Mallas + resultados elásticos y plásticos
# ---------------------------------------------------------------------------
def render_p1(work_dir, out_dir, width, height):
    print("\n=== Práctica 1: Mallas y resultados (sigma_0 = 120 MPa) ===")
    p1_dir = os.path.join(work_dir, "p1")
    generated = []

    # Preproceso: mallas maciza y con agujero
    for med_rel, png_name in (
        (os.path.join("med", "Mesh1_maciza.med"), "p01_0_malla_maciza.png"),
        (os.path.join("med", "Mesh1_agujero.med"), "p01_0_malla_agujero.png"),
    ):
        res = _render_mesh_2d(os.path.join(p1_dir, med_rel), os.path.join(out_dir, png_name),
                              width, height, edge_width=1.1, pad=1.08)
        if res:
            generated.append(res)

    cases = [
        ("res_1a_maciza.rmed", "p01_1a_maciza_sixx.png", ("SIGM_NOEU",), "SIXX",
         "SIXX [Pa] (1A maciza)", "Cool to Warm", (0.0, 4.5e8)),
        ("res_1b_agujero_lineal.rmed", "p01_1b_agujero_elastico_sixx.png", ("SIGM_NOEU",), "SIXX",
         "SIXX [Pa] (1B elastico)", "Cool to Warm", (0.0, 4.5e8)),
        ("res_2_agujero_plastico.rmed", "p01_2_plastico_vmis.png", ("SIEQ_NOEU",), "VMIS",
         "Von Mises [Pa] (plastico)", "Cool to Warm", (0.0, 3.0e8)),
        ("res_2_agujero_plastico.rmed", "p01_2_plastico_zona_v1.png", ("VARI_NOEU",), "V1",
         "V1 (def. plastica eq.)", "Cool to Warm", None),
    ]
    for rmed_name, png_name, arr_sufs, comp, title, preset, clim in cases:
        rmed_path = os.path.join(p1_dir, rmed_name)
        if not os.path.isfile(rmed_path):
            print("  [OMITIDO] No encontrado: {}".format(rmed_path))
            continue
        _clear_scene()
        view = _new_view(width, height, is_3d=False)
        src = _open_med(rmed_path)
        _go_last_timestep(src, view)
        loc, aname = _find_array(src, arr_sufs)
        if not aname:
            continue
        disp = pvs.Show(src, view)
        disp.Representation = "Surface"
        if clim is None:
            vmin, vmax = _get_array_range(src, loc, aname, comp)
            clim_use = (max(0.0, vmin), max(vmax, 1e-6))
        else:
            clim_use = clim
        _color_display(disp, view, loc, aname, comp, title, preset=preset, clim=clim_use)
        _set_camera_2d(view, src.GetDataInformation().GetBounds(), pad=1.12, right_shift=0.07)
        out_path = os.path.join(out_dir, png_name)
        _save_png(view, out_path, width, height)
        generated.append(out_path)
    return generated


# ---------------------------------------------------------------------------
# PRÁCTICA 2: Mallas conformes + resultados 2D
# ---------------------------------------------------------------------------
def render_p2(work_dir, out_dir, width, height):
    print("\n=== Práctica 2: Mallas conformes y resultados 2D ===")
    p2_dir = os.path.join(work_dir, "p2")
    generated = []

    # Preproceso: malla global y zoom sobre la interfaz conforme muro-suelo
    med_p2 = os.path.join(p2_dir, "med", "Mesh1_muro.med")
    r1 = _render_mesh_2d(med_p2, os.path.join(out_dir, "p02_0_malla_muro.png"),
                         width, height, bounds=[-8.0, 16.0, -6.0, 6.0], edge_width=0.8, pad=1.06)
    r2 = _render_mesh_2d(med_p2, os.path.join(out_dir, "p02_0_malla_zoom_muro.png"),
                         width, height, bounds=[-2.2, 6.2, -2.5, 6.2], edge_width=1.1, pad=1.05)
    for r in (r1, r2):
        if r:
            generated.append(r)

    cases = [
        ("res_muro_lineal.rmed", "p02_1_elastico_sixx.png", ("SIGM_NOEU",), "SIXX",
         "SIXX [Pa] (elastico)", "Cool to Warm", (-2.0e5, 6.0e4)),
        ("res_muro_mc.rmed", "p02_2_mc_sixx.png", ("SIGM_NOEU",), "SIXX",
         "SIXX [Pa] (Mohr-Coulomb)", "Cool to Warm", (-2.0e5, 6.0e4)),
        ("res_muro_mc.rmed", "p02_2_mc_cuna_v2.png", ("VARI_NOEU",), "V2",
         "V2 (def. plast. desv.)", "Cool to Warm", (0.0, 5.0e-3)),
        ("res_muro_mc.rmed", "p02_2_mc_dilatancia_v1.png", ("VARI_NOEU",), "V1",
         "V1 (dilatancia plastica)", "Cool to Warm", (0.0, 1.5e-3)),
    ]
    for rmed_name, png_name, arr_sufs, comp, title, preset, clim in cases:
        rmed_path = os.path.join(p2_dir, rmed_name)
        if not os.path.isfile(rmed_path):
            continue
        _clear_scene()
        view = _new_view(width, height, is_3d=False)
        src = _open_med(rmed_path)
        _go_last_timestep(src, view)
        loc, aname = _find_array(src, arr_sufs)
        if not aname:
            continue
        disp = pvs.Show(src, view)
        disp.Representation = "Surface"
        _color_display(disp, view, loc, aname, comp, title, preset=preset, clim=clim)
        _set_camera_2d(view, [-4.5, 11.0, -5.2, 6.3], pad=1.10, right_shift=0.09)
        out_path = os.path.join(out_dir, png_name)
        _save_png(view, out_path, width, height)
        generated.append(out_path)
    return generated


# ---------------------------------------------------------------------------
# PRÁCTICA 3: Malla 3D + resultados 3D con paleta clara (Cool to Warm)
# ---------------------------------------------------------------------------
def _apply_reflect_z0(source):
    ref = pvs.Reflect(Input=source)
    ref.Plane = "Z Min"
    ref.CopyInput = 1
    ref.UpdatePipeline()
    return ref


def render_p3(work_dir, out_dir, width, height, threshold_v2=1.0e-4):
    print("\n=== Práctica 3: Malla 3D y resultados 3D (paleta clara) ===")
    p3_dir = os.path.join(work_dir, "p3")
    generated = []

    # Preproceso: malla tetraédrica 3D del semimodelo (muestra el plano de simetría z=0 y la parábola)
    r_mesh = _render_mesh_3d(os.path.join(p3_dir, "med", "Mesh1_muro_3d.med"),
                             os.path.join(out_dir, "p03_0_malla_3d.png"),
                             width, height, pos_dir=(-1.15, 0.70, 1.15), zoom=0.60)
    if r_mesh:
        generated.append(r_mesh)

    rmed_path = os.path.join(p3_dir, "res_muro_3d_mc.rmed")
    if not os.path.isfile(rmed_path):
        print("  [OMITIDO] No encontrado: {}".format(rmed_path))
        return generated

    # 1) Vista 3D completa (Reflect Z=0) con desplazamientos y deformada
    _clear_scene()
    view = _new_view(width, height, is_3d=True)
    src = _open_med(rmed_path)
    _go_last_timestep(src, view)
    full = _apply_reflect_z0(src)
    loc_d, arr_d = _find_array(full, ("DEPL",))
    if arr_d:
        warped = _make_warp(full, 20.0, is_3d=True)
        disp = pvs.Show(warped, view)
        disp.Representation = "Surface"
        _color_display(disp, view, loc_d, arr_d, "Magnitude", "Desplazamiento |u| [m] (x20)",
                       preset="Cool to Warm")
        _set_camera_3d_iso(view, warped.GetDataInformation().GetBounds(),
                           pos_dir=(-1.20, 0.72, 1.22), zoom=0.64)
        out_path = os.path.join(out_dir, "p03_3d_deformada_depl.png")
        _save_png(view, out_path, width, height)
        generated.append(out_path)

    # 2) Campo V2 sobre el dominio completo reflejado (paleta clara Cool to Warm)
    _clear_scene()
    view = _new_view(width, height, is_3d=True)
    src = _open_med(rmed_path)
    _go_last_timestep(src, view)
    full = _apply_reflect_z0(src)
    loc_v, arr_v = _find_array(full, ("VARI_NOEU",))
    if arr_v:
        vmin, vmax = _get_array_range(full, loc_v, arr_v, "V2")
        clim_v2 = (0.0, min(max(vmax, 1e-6), 5.0e-3))

        disp = pvs.Show(full, view)
        disp.Representation = "Surface"
        _color_display(disp, view, loc_v, arr_v, "V2", "V2 (def. plast. desv.)",
                       preset="Cool to Warm", clim=clim_v2)
        _set_camera_3d_iso(view, full.GetDataInformation().GetBounds(),
                           pos_dir=(-1.20, 0.72, 1.22), zoom=0.64)
        out_path = os.path.join(out_dir, "p03_3d_v2_superficie.png")
        _save_png(view, out_path, width, height)
        generated.append(out_path)

        # 3) Extracción de la CUÑA TRIDIMENSIONAL (Reflect + Threshold V2 > 1e-4, paleta Cool to Warm)
        _clear_scene()
        view = _new_view(width, height, is_3d=True)
        src = _open_med(rmed_path)
        _go_last_timestep(src, view)
        full = _apply_reflect_z0(src)

        disp_ref = pvs.Show(full, view)
        disp_ref.Representation = "Surface"
        disp_ref.Opacity = 0.16
        disp_ref.DiffuseColor = [0.65, 0.72, 0.75]

        thr_val = min(threshold_v2, 0.08 * max(vmax, 1e-8))
        if thr_val <= 0.0:
            thr_val = 1.0e-6
        thresh = pvs.Threshold(Input=full)
        thresh.Scalars = [loc_v, arr_v]
        if hasattr(thresh, "LowerThreshold"):
            thresh.LowerThreshold = thr_val
            thresh.UpperThreshold = max(vmax * 1.1, thr_val * 10.0)
        elif hasattr(thresh, "ThresholdRange"):
            thresh.ThresholdRange = [thr_val, max(vmax * 1.1, thr_val * 10.0)]
        if hasattr(thresh, "ComponentMode"):
            try:
                thresh.ComponentMode = "Selected"
                thresh.SelectedComponent = 1  # V2
            except Exception:
                pass
        thresh.UpdatePipeline()
        disp_cuna = pvs.Show(thresh, view)
        disp_cuna.Representation = "Surface"
        _color_display(disp_cuna, view, loc_v, arr_v, "V2",
                       "Cuna 3D plastificada (V2 > {:.1e})".format(thr_val),
                       preset="Cool to Warm", clim=(thr_val, min(max(vmax, thr_val * 2.0), 6.0e-3)))
        _set_camera_3d_iso(view, full.GetDataInformation().GetBounds(),
                           pos_dir=(-1.05, 0.68, 1.08), zoom=0.60)
        out_path = os.path.join(out_dir, "p03_3d_cuna_extraida.png")
        _save_png(view, out_path, width, height)
        generated.append(out_path)

        # 4) Tres cortes transversales (z = 0, 6 y 11.5 m) con paleta clara + contexto translúcido
        _clear_scene()
        view = _new_view(width, height, is_3d=True)
        src = _open_med(rmed_path)
        _go_last_timestep(src, view)
        disp_ctx = pvs.Show(src, view)
        disp_ctx.Representation = "Surface"
        disp_ctx.Opacity = 0.14
        disp_ctx.DiffuseColor = [0.70, 0.76, 0.78]
        for z_val in (0.05, 6.0, 11.5):
            sl = pvs.Slice(Input=src)
            sl.SliceType = "Plane"
            sl.SliceType.Origin = [2.0, 0.0, z_val]
            sl.SliceType.Normal = [0.0, 0.0, 1.0]
            sl.UpdatePipeline()
            dsl = pvs.Show(sl, view)
            dsl.Representation = "Surface"
            _color_display(dsl, view, loc_v, arr_v, "V2",
                           "Cortes V2 (z = 0, 6 y 11.5 m)",
                           preset="Cool to Warm", clim=clim_v2)
        _set_camera_3d_iso(view, src.GetDataInformation().GetBounds(),
                           pos_dir=(-1.10, 0.66, 1.25), zoom=0.60)
        out_path = os.path.join(out_dir, "p03_3d_cortes_transversales.png")
        _save_png(view, out_path, width, height)
        generated.append(out_path)

    return generated


def main():
    parser = argparse.ArgumentParser(description="Genera gráficos PNG de ParaVis (mallas y resultados) para P1, P2 y P3 3D.")
    parser.add_argument("--work-dir", default=r"D:\v2023\WORK\mmc_practicas")
    parser.add_argument("--out-dir", default=None)
    parser.add_argument("--practica", choices=("all", "p1", "p2", "p3"), default="all")
    parser.add_argument("--res", default="1600x900")
    parser.add_argument("--threshold-v2", type=float, default=1.0e-4)
    args = parser.parse_args()

    _require_paraview()
    width, height = [int(x) for x in args.res.lower().split("x")]
    out_dir = args.out_dir or os.path.join(args.work_dir, "graficos_paravis")
    if not os.path.isdir(out_dir):
        os.makedirs(out_dir)

    all_pngs = []
    if args.practica in ("all", "p1"):
        all_pngs.extend(render_p1(args.work_dir, out_dir, width, height))
    if args.practica in ("all", "p2"):
        all_pngs.extend(render_p2(args.work_dir, out_dir, width, height))
    if args.practica in ("all", "p3"):
        all_pngs.extend(render_p3(args.work_dir, out_dir, width, height, args.threshold_v2))

    print("\nTotal gráficos ParaVis generados: {}".format(len(all_pngs)))
    for p in all_pngs:
        print("  - {}".format(p))


if __name__ == "__main__":
    main()
