# -*- coding: utf-8 -*-
"""Generador unificado en ParaVis / ParaView de las 36 figuras (P04 a P12).

Vuelca en PNG sobre fondo blanco y paleta luminosa Cool to Warm las 4 vistas
canonicas (preproceso + 3 resultados clave) de cada una de las 9 nuevas
practicas del manual MMC / TE / CAE.

Compatible con Python 3.6.5 y ParaView 5.11 (Salome-Meca v2023 Windows/Linux).
Uso en lote:
    pvbatch.exe generar_graficos_paravis_nuevas.py --work-dir D:\\v2023\\WORK\\mmc_practicas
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
        print("ERROR: ejecutar con pvbatch / pvpython / ParaVis.", file=sys.stderr)
        sys.exit(2)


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


def _select_support(reader, wanted, need_depl=False):
    """Activa el soporte (ComSup) que contiene el primer campo pedido.

    MEDReader solo admite un soporte activo; por defecto elige el primero,
    que en los resultados con barras o armaduras es el de esos elementos.
    Devuelve True si el soporte elegido contiene tambien DEPL.
    """
    try:
        tree = list(reader.GetProperty("FieldsTreeInfo"))[0::2]
    except Exception:
        return False
    sups = {}
    for key in tree:
        parts = key.split("/")
        sup = "/".join(parts[:-1])
        name = parts[-1].split("@@")[0]
        sups.setdefault(sup, []).append((key, name))
    chosen = None
    for suf in wanted:
        cands = [s for s, f in sups.items() if any(n.endswith(suf) for _, n in f)]
        if need_depl:
            both = [s for s in cands if any(n.endswith("DEPL") for _, n in sups[s])]
            cands = both or cands
        if cands:
            chosen = cands[0]
            break
    if chosen is None:
        return False
    has_depl = any(n.endswith("DEPL") for _, n in sups[chosen])
    try:
        active = set(reader.FieldsStatus)
    except Exception:
        active = set()
    if active == set(k for k, _ in sups[chosen]):
        return has_depl
    # Solo las hojas activas: si se pasan tambien las inactivas con "0",
    # MEDReader conserva la seleccion por defecto y devuelve una malla vacia.
    reader.FieldsStatus = [x for k, _ in sups[chosen] for x in (k, "1")]
    reader.UpdatePipelineInformation()
    reader.UpdatePipeline()
    return any(n.endswith("DEPL") for _, n in sups[chosen])


def _open_med(path):
    if not os.path.isfile(path):
        raise FileNotFoundError("No existe el fichero MED/RMED: {}".format(path))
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


def _set_timestep(reader, view, idx=-1):
    try:
        times = list(reader.TimestepValues)
    except Exception:
        times = []
    if not times:
        return 0.0
    if idx < 0:
        t = times[-1]
    else:
        t = times[min(idx, len(times) - 1)]
    view.ViewTime = t
    reader.UpdatePipeline(time=t)
    return t


def _list_arrays(source):
    info = source.GetDataInformation()
    out = []
    for loc, dinfo in (("POINTS", info.GetPointDataInformation()),
                       ("CELLS", info.GetCellDataInformation())):
        if dinfo is None:
            continue
        for i in range(dinfo.GetNumberOfArrays()):
            arr = dinfo.GetArrayInformation(i)
            comps = [arr.GetComponentName(k) for k in range(arr.GetNumberOfComponents())]
            out.append((loc, arr.GetName(), comps))
    return out


def _find_array(source, suffixes, prefer_loc=None):
    arrays = _list_arrays(source)
    locs = (prefer_loc,) if prefer_loc else ("POINTS", "CELLS")
    for loc_want in locs:
        for suf in suffixes:
            for loc, name, comps in arrays:
                if loc != loc_want:
                    continue
                if name == suf or name.endswith("____" + suf) or name.endswith("_" + suf) or suf in name:
                    return loc, name, comps
    return None, None, []


def _get_range(source, loc, aname, comp=None):
    info = source.GetDataInformation()
    dinfo = info.GetPointDataInformation() if loc == "POINTS" else info.GetCellDataInformation()
    arr = dinfo.GetArrayInformation(aname)
    if arr is None:
        return (0.0, 1.0)
    if comp is None or comp == "Magnitude":
        return arr.GetComponentRange(-1)
    ncomp = arr.GetNumberOfComponents()
    for i in range(ncomp):
        if arr.GetComponentName(i) == comp:
            return arr.GetComponentRange(i)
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


def _apply_preset(lut, preset_name):
    for candidate in (preset_name, "Cool to Warm", "Blue to Red Rainbow"):
        try:
            if lut.ApplyPreset(candidate, True):
                return
        except Exception:
            pass


def _color_display(disp, view, loc, aname, comp, title, preset="Cool to Warm", clim=None, log_scale=False):
    if comp and comp != "Magnitude":
        pvs.ColorBy(disp, (loc, aname, comp))
    else:
        pvs.ColorBy(disp, (loc, aname))
    disp.SetScalarBarVisibility(view, True)
    lut = pvs.GetColorTransferFunction(aname)
    _apply_preset(lut, preset)
    bar = pvs.GetScalarBar(lut, view)
    bar.Title = title
    bar.ComponentTitle = ""
    bar.TitleColor = [0.05, 0.05, 0.05]
    bar.LabelColor = [0.05, 0.05, 0.05]
    bar.TitleFontSize = 22
    bar.LabelFontSize = 18
    bar.ScalarBarThickness = 22
    bar.ScalarBarLength = 0.68
    if log_scale and hasattr(lut, "UseLogScale"):
        lut.UseLogScale = 1
    if clim is not None:
        lut.RescaleTransferFunction(clim[0], clim[1])
    else:
        disp.RescaleTransferFunctionToDataRange(True, False)
    return lut


def _set_cam_2d(view, bounds, pad=1.10, right_shift=0.06):
    dx = max(bounds[1] - bounds[0], 1e-6)
    dy = max(bounds[3] - bounds[2], 1e-6)
    cx = 0.5 * (bounds[0] + bounds[1]) + right_shift * dx
    cy = 0.5 * (bounds[2] + bounds[3])
    dist = max(dx, dy) * 2.5
    view.CameraPosition = [cx, cy, dist]
    view.CameraFocalPoint = [cx, cy, 0.0]
    view.CameraViewUp = [0.0, 1.0, 0.0]
    view.CameraParallelProjection = 1
    aspect = float(view.ViewSize[0]) / float(max(view.ViewSize[1], 1))
    view.CameraParallelScale = 0.5 * max(dy, dx / aspect) * pad


def _set_cam_top(view, bounds, pad=1.10, right_shift=0.06):
    _set_cam_2d(view, bounds, pad=pad, right_shift=right_shift)


def _set_cam_iso(view, bounds, pos_dir=(-1.20, 0.72, 1.18), view_up=(0.0, 1.0, 0.0), zoom=0.64):
    cx = 0.5 * (bounds[0] + bounds[1])
    cy = 0.5 * (bounds[2] + bounds[3])
    cz = 0.5 * (bounds[4] + bounds[5])
    diag = ((bounds[1] - bounds[0]) ** 2 + (bounds[3] - bounds[2]) ** 2 + (bounds[5] - bounds[4]) ** 2) ** 0.5
    diag = max(diag, 1.0)
    view.CameraFocalPoint = [cx, cy, cz]
    view.CameraPosition = [
        cx + pos_dir[0] * diag * zoom,
        cy + pos_dir[1] * diag * zoom,
        cz + pos_dir[2] * diag * zoom,
    ]
    view.CameraViewUp = list(view_up)


def _warp_safe(source, scale_factor):
    """Construye un campo vectorial 3D con Calculator si DEPL no tiene 3 componentes."""
    loc, aname, comps = _find_array(source, ("DEPL",), prefer_loc="POINTS")
    if not aname:
        return source
    if len(comps) == 3:
        warp = pvs.WarpByVector(Input=source)
        warp.Vectors = ["POINTS", aname]
        warp.ScaleFactor = scale_factor
        warp.UpdatePipeline()
        return warp
    # Construir vector 3D para campos 2D (2 comp) o vigas/placas (6 comp)
    has_dz = any((c or "").upper().startswith("DZ") for c in comps)
    calc = pvs.Calculator(Input=source)
    calc.AttributeType = "Point Data"
    calc.ResultArrayName = "DEPL_VEC3"
    if has_dz:
        calc.Function = "{0}_DX*iHat + {0}_DY*jHat + {0}_DZ*kHat".format(aname)
    else:
        calc.Function = "{0}_DX*iHat + {0}_DY*jHat + 0.0*kHat".format(aname)
    try:
        calc.UpdatePipeline()
        warp = pvs.WarpByVector(Input=calc)
        warp.Vectors = ["POINTS", "DEPL_VEC3"]
        warp.ScaleFactor = scale_factor
        warp.UpdatePipeline()
        return warp
    except Exception:
        return source


def _pick_positive_buckling_idx(reader):
    """Selecciona el primer modo con desplazamiento real no trivial o primer indice positivo."""
    try:
        times = list(reader.TimestepValues)
    except Exception:
        times = []
    if not times:
        return 0
    # En Code_Aster MODE_FLAMB, CHAR_CRIT suele alternar o estar ordenado por |lambda|.
    # Probamos primero la lista y elegimos el primer paso positivo (>0) o indice 0.
    best = 0
    for idx, t in enumerate(times):
        if t > 0.0:
            best = idx
            break
    return best


def _save(view, out_dir, fname, width, height):
    out_path = os.path.join(out_dir, fname)
    pvs.Render(view)
    pvs.SaveScreenshot(out_path, view, ImageResolution=[width, height])
    print("  [PNG] {}".format(out_path))
    return out_path


def _mesh_2d(med_path, out_dir, fname, width, height, bounds=None, edge_width=1.0, pad=1.08, line_mode=False):
    if not os.path.isfile(med_path):
        print("  [OMITIDO] Falta {}".format(med_path))
        return None
    _clear_scene()
    view = _new_view(width, height, is_3d=False)
    src = _open_med(med_path)
    disp = pvs.Show(src, view)
    if line_mode:
        disp.Representation = "Wireframe"
        disp.DiffuseColor = [0.02, 0.35, 0.35]
        disp.AmbientColor = [0.02, 0.35, 0.35]
        disp.LineWidth = 5.0
    else:
        disp.Representation = "Surface With Edges"
        disp.DiffuseColor = [0.85, 0.93, 0.93]
        disp.EdgeColor = [0.02, 0.28, 0.28]
        if hasattr(disp, "LineWidth"):
            disp.LineWidth = edge_width
    b = bounds if bounds is not None else src.GetDataInformation().GetBounds()
    _set_cam_2d(view, b, pad=pad, right_shift=0.0)
    return _save(view, out_dir, fname, width, height)


def _mesh_3d(med_path, out_dir, fname, width, height, pos_dir=(-1.20, 0.72, 1.18), view_up=(0.0, 1.0, 0.0), zoom=0.64):
    if not os.path.isfile(med_path):
        print("  [OMITIDO] Falta {}".format(med_path))
        return None
    _clear_scene()
    view = _new_view(width, height, is_3d=True)
    src = _open_med(med_path)
    disp = pvs.Show(src, view)
    disp.Representation = "Surface With Edges"
    disp.DiffuseColor = [0.85, 0.93, 0.93]
    disp.EdgeColor = [0.02, 0.28, 0.28]
    if hasattr(disp, "LineWidth"):
        disp.LineWidth = 1.0
    _set_cam_iso(view, src.GetDataInformation().GetBounds(), pos_dir=pos_dir, view_up=view_up, zoom=zoom)
    return _save(view, out_dir, fname, width, height)


def _show_field_2d(rmed_path, out_dir, fname, width, height, arr_sufs, comp, title,
                   warp=0.0, bounds=None, clim=None, step_idx=-1, line_width=None, pad=1.12, right_shift=0.06):
    if not os.path.isfile(rmed_path):
        print("  [OMITIDO] Falta {}".format(rmed_path))
        return None
    _clear_scene()
    view = _new_view(width, height, is_3d=False)
    src = _open_med(rmed_path)
    has_depl = _select_support(src, arr_sufs, need_depl=(warp != 0.0))
    if warp != 0.0 and not has_depl:
        print("  [AVISO] {}: DEPL en otro soporte, sin deformada".format(fname))
        warp = 0.0
    _set_timestep(src, view, step_idx)
    if warp != 0.0:
        d_ghost = pvs.Show(src, view)
        d_ghost.Representation = "Wireframe"
        d_ghost.DiffuseColor = [0.75, 0.78, 0.80]
        if hasattr(d_ghost, "LineWidth"):
            d_ghost.LineWidth = 1.5
        target = _warp_safe(src, warp)
    else:
        target = src
    loc, aname, _ = _find_array(target, arr_sufs)
    if not aname:
        loc, aname, _ = _find_array(target, ("DEPL", "TEMP", "SIGM_NOEU", "EFGE_NOEU"))
    disp = pvs.Show(target, view)
    disp.Representation = "Surface"
    if line_width:
        disp.LineWidth = line_width
    if aname:
        _color_display(disp, view, loc, aname, comp, title, clim=clim)
    b = bounds if bounds is not None else target.GetDataInformation().GetBounds()
    _set_cam_2d(view, b, pad=pad, right_shift=right_shift)
    return _save(view, out_dir, fname, width, height)


def _show_field_3d(rmed_path, out_dir, fname, width, height, arr_sufs, comp, title,
                   warp=0.0, pos_dir=(-1.20, 0.72, 1.18), view_up=(0.0, 1.0, 0.0), zoom=0.64,
                   clim=None, step_idx=-1, ghost=False):
    if not os.path.isfile(rmed_path):
        print("  [OMITIDO] Falta {}".format(rmed_path))
        return None
    _clear_scene()
    view = _new_view(width, height, is_3d=True)
    src = _open_med(rmed_path)
    has_depl = _select_support(src, arr_sufs, need_depl=(warp != 0.0))
    if warp != 0.0 and not has_depl:
        print("  [AVISO] {}: DEPL en otro soporte, sin deformada".format(fname))
        warp = 0.0
    _set_timestep(src, view, step_idx)
    if ghost and warp != 0.0:
        dg = pvs.Show(src, view)
        dg.Representation = "Wireframe"
        dg.DiffuseColor = [0.78, 0.82, 0.84]
        dg.Opacity = 0.45
    target = _warp_safe(src, warp) if warp != 0.0 else src
    loc, aname, _ = _find_array(target, arr_sufs)
    if not aname:
        loc, aname, _ = _find_array(target, ("DEPL", "SIGM_NOEU", "EFGE_NOEU", "SIEQ_NOEU"))
    disp = pvs.Show(target, view)
    disp.Representation = "Surface"
    if aname:
        _color_display(disp, view, loc, aname, comp, title, clim=clim)
    _set_cam_iso(view, target.GetDataInformation().GetBounds(), pos_dir=pos_dir, view_up=view_up, zoom=zoom)
    return _save(view, out_dir, fname, width, height)


def render_p04(wdir, odir, w, h):
    print("\n=== P04: Portico metalico ===")
    d = os.path.join(wdir, "p04")
    return [x for x in (
        _mesh_2d(os.path.join(d, "med", "Mesh1_portico.med"), odir, "p04_1_malla_grupos.png", w, h, line_mode=True, pad=1.15),
        _show_field_2d(os.path.join(d, "portico_lineal.rmed"), odir, "p04_2_lineal_mfz.png", w, h,
                       ("EFGE_NOEU", "SIPO_NOEU"), "MFZ", "Momento flector MFZ [N.m] (x15)", warp=15.0, line_width=5.5, pad=1.16),
        _show_field_2d(os.path.join(d, "portico_pandeo.rmed"), odir, "p04_3_pandeo_modo1.png", w, h,
                       ("DEPL",), "Magnitude", "Modo 1 pandeo |u| [m]", warp=1.5, step_idx=1, line_width=5.5, pad=1.16),
        _show_field_2d(os.path.join(d, "portico_nolineal.rmed"), odir, "p04_4_nolineal_pdelta.png", w, h,
                       ("SIEF_NOEU", "EFGE_NOEU"), "MFZ", "MFZ P-Delta [N.m] (escala x2)", warp=2.0, line_width=5.5, pad=1.18),
    ) if x]


def render_p05(wdir, odir, w, h):
    print("\n=== P05: Deposito AXIS ===")
    d = os.path.join(wdir, "p05")
    b_zoom = [5.75, 6.55, -0.05, 1.95]
    return [x for x in (
        _mesh_2d(os.path.join(d, "med", "Mesh1_deposito.med"), odir, "p05_1_malla_axis.png", w, h, bounds=b_zoom, edge_width=1.2, pad=1.08),
        _show_field_2d(os.path.join(d, "deposito_membrana.rmed"), odir, "p05_2_membrana_sizz.png", w, h,
                       ("SIGM_NOEU",), "SIZZ", "SIZZ membrana [Pa]", bounds=b_zoom, clim=(0.0, 1.05e6)),
        _show_field_2d(os.path.join(d, "deposito_termoelastico.rmed"), odir, "p05_3_termoelastico_siyy.png", w, h,
                       ("SIGM_NOEU",), "SIYY", "SIYY termoelastica [Pa]", bounds=b_zoom, clim=(-4.5e6, 1.05e7)),
        _show_field_2d(os.path.join(d, "deposito_fluencia.rmed"), odir, "p05_4_fluencia_siyy_t100.png", w, h,
                       ("SIGM_NOEU",), "SIYY", "SIYY fluencia t=100 [Pa]", bounds=b_zoom, clim=(-4.5e6, 1.05e7)),
    ) if x]


def render_p06(wdir, odir, w, h):
    print("\n=== P06: Viga hormigon armado ===")
    d = os.path.join(wdir, "p06")
    b_zoom = [1.4, 4.6, -0.04, 0.54]
    return [x for x in (
        _mesh_2d(os.path.join(d, "med", "Mesh1_viga_2d.med"), odir, "p06_1_malla_armadura.png", w, h, bounds=b_zoom, edge_width=1.1, pad=1.06),
        _show_field_2d(os.path.join(d, "resu_viga_2d_lineal.rmed"), odir, "p06_2_lineal_sixx.png", w, h,
                       ("SIGM_NOEU",), "SIXX", "SIXX lineal [Pa]", clim=(-8.0e6, 8.0e6)),
        _show_field_2d(os.path.join(d, "resu_viga_2d_mazars.rmed"), odir, "p06_3_mazars_dano_v1.png", w, h,
                       ("VARI_NOEU",), "V1", "Dano Mazars V1 [-]", clim=(0.0, 0.85)),
        _show_field_2d(os.path.join(d, "resu_viga_diferido.rmed"), odir, "p06_4_diferido_sixx.png", w, h,
                       ("SIGM_NOEU",), "SIXX", "SIXX diferido [Pa] (x35)", warp=35.0, clim=(-9.0e6, 3.0e6)),
    ) if x]


def render_p07(wdir, odir, w, h):
    print("\n=== P07: Tunel por fases ===")
    d = os.path.join(wdir, "p07")
    b_malla = [-0.4, 10.5, -7.2, 7.2]
    b_rock = [-0.4, 13.5, -9.0, 9.0]
    b_rev = [-0.3, 8.0, -5.5, 5.5]
    return [x for x in (
        _mesh_2d(os.path.join(d, "med", "Mesh1_tunel_con_rev.med"), odir, "p07_1_malla_conforme.png", w, h, bounds=b_malla, edge_width=0.9, pad=1.06),
        _show_field_2d(os.path.join(d, "tunel_elastico.rmed"), odir, "p07_2_kirsch_siyy.png", w, h,
                       ("SIGM_NOEU",), "SIYY", "SIYY Kirsch [Pa]", bounds=b_rock, clim=(-6.2e6, -2.0e6)),
        _show_field_2d(os.path.join(d, "tunel_curva_caracteristica.rmed"), odir, "p07_3_halo_plastico_v2.png", w, h,
                       ("VARI_NOEU",), "V2", "Plastificacion desv. V2", bounds=b_malla, clim=(0.0, 0.015)),
        _show_field_2d(os.path.join(d, "tunel_sostenimiento_fases.rmed"), odir, "p07_4_rev_fases_vmis.png", w, h,
                       ("SIEQ_NOEU",), "VMIS", "Von Mises fases [Pa]", bounds=b_rev, clim=(0.0, 1.3e7)),
    ) if x]


def render_p08(wdir, odir, w, h):
    print("\n=== P08: Presa de gravedad ===")
    d = os.path.join(wdir, "p08")
    b_all = [-10.0, 42.0, -14.0, 41.0]
    b_pie = [-4.0, 32.0, -6.0, 14.0]
    return [x for x in (
        _mesh_2d(os.path.join(d, "med", "Mesh1_presa_contacto.med"), odir, "p08_1_malla_interfaz.png", w, h, bounds=b_pie, edge_width=1.0, pad=1.06),
        _show_field_2d(os.path.join(d, "presa_cimiento_lineal.rmed"), odir, "p08_2_cimiento_lineal_siyy.png", w, h,
                       ("SIGM_NOEU",), "SIYY", "SIYY cimiento lineal [Pa]", bounds=b_all, clim=(-1.4e6, 1.5e5)),
        _show_field_2d(os.path.join(d, "presa_contacto.rmed"), odir, "p08_3_contacto_apertura.png", w, h,
                       ("CONT_NOEU", "DEPL"), "DY", "Desplaz. DY y junta (x300)", warp=300.0, bounds=b_pie),
        _show_field_2d(os.path.join(d, "presa_contacto.rmed"), odir, "p08_4_contacto_siyy.png", w, h,
                       ("SIGM_NOEU",), "SIYY", "SIYY contacto + subpr. [Pa]", bounds=b_all, clim=(-1.4e6, 1.5e5)),
    ) if x]


def render_p09(wdir, odir, w, h):
    print("\n=== P09: Losa de puente esviado ===")
    d = os.path.join(wdir, "p09")
    return [x for x in (
        _mesh_2d(os.path.join(d, "med", "Mesh1_losa_fina.med"), odir, "p09_1_malla_esviada.png", w, h, bounds=[0.0, 24.39, 0.0, 10.0], edge_width=0.9, pad=1.08),
        _show_field_2d(os.path.join(d, "losa_puntual_fina.rmed"), odir, "p09_2_puntual_mxx.png", w, h,
                       ("EFGE_NOEU",), "MXX", "Momento MXX puntual [N.m/m]", clim=(-1.5e6, 1.2e6)),
        _show_field_2d(os.path.join(d, "losa_capitel_lineal.rmed"), odir, "p09_3_capitel_mxx.png", w, h,
                       ("EFGE_NOEU",), "MXX", "Momento MXX capitel rigido [N.m/m]", clim=(-1.5e6, 1.2e6)),
        _show_field_2d(os.path.join(d, "losa_unilateral.rmed"), odir, "p09_4_unilateral_dz.png", w, h,
                       ("DEPL",), "DZ", "DZ unilateral [m] (escala +-1 mm)", clim=(-1.0e-3, 1.0e-3)),
        _show_field_2d(os.path.join(d, "losa_capitel_elastico.rmed"), odir, "p09_5_capitel_elastico_dz.png", w, h,
                       ("DEPL",), "DZ", "DZ capitel elastico [m] (escala +-1 mm)", clim=(-1.0e-3, 1.0e-3)),
    ) if x]


def render_p10(wdir, odir, w, h):
    print("\n=== P10: Viga armada abolladura ===")
    d = os.path.join(wdir, "p10")
    iso_p10 = (-0.85, 0.55, 1.25)
    return [x for x in (
        _mesh_3d(os.path.join(d, "med", "Mesh1_viga_con_rig.med"), odir, "p10_1_malla_3d.png", w, h, pos_dir=iso_p10, zoom=0.62),
        _show_field_3d(os.path.join(d, "viga_armada_lineal.rmed"), odir, "p10_2_lineal_sixy.png", w, h,
                       ("SIGM_NOEU",), "SIXY", "Cortante SIXY [Pa] (x40)", warp=40.0, pos_dir=iso_p10, zoom=0.62),
        _show_field_3d(os.path.join(d, "viga_armada_pandeo_con_rig.rmed"), odir, "p10_3_pandeo_con_rig_dz.png", w, h,
                       ("DEPL",), "DZ", "Modo 1 abolladura DZ", warp=0.35, pos_dir=iso_p10, zoom=0.62, step_idx=1),
        _show_field_3d(os.path.join(d, "viga_armada_gmni.rmed"), odir, "p10_4_gmna_vmis.png", w, h,
                       ("SIEQ_NOEU",), "VMIS", "Von Mises postpandeo [Pa] (x15)", warp=15.0, pos_dir=iso_p10, zoom=0.62),
    ) if x]


def render_p11(wdir, odir, w, h):
    print("\n=== P11: Pasarela peatonal mixta ===")
    d = os.path.join(wdir, "p11")
    iso_p11 = (-0.80, -1.00, 0.65)
    vup = (0.0, 0.0, 1.0)
    return [x for x in (
        _mesh_3d(os.path.join(d, "med", "Mesh1_pasarela.med"), odir, "p11_1_malla_hibrida.png", w, h, pos_dir=iso_p11, view_up=vup, zoom=0.62),
        _show_field_3d(os.path.join(d, "pasarela_estatico.rmed"), odir, "p11_2_estatico_dz.png", w, h,
                       ("DEPL",), "DZ", "Flecha estatica DZ [m] (x15)", warp=15.0, pos_dir=iso_p11, view_up=vup, zoom=0.62),
        _show_field_3d(os.path.join(d, "pasarela_modal.rmed"), odir, "p11_3_modo1_flexion.png", w, h,
                       ("DEPL",), "DZ", "Modo 1 sin TMD [DZ]", warp=2.5, pos_dir=iso_p11, view_up=vup, zoom=0.62, step_idx=0),
        _show_field_3d(os.path.join(d, "pasarela_tmd.rmed"), odir, "p11_4_tmd_modo_desdoblado.png", w, h,
                       ("DEPL",), "DZ", "Modo desdoblado con TMD [DZ]", warp=2.5, pos_dir=iso_p11, view_up=vup, zoom=0.62, step_idx=0),
    ) if x]


def render_p12(wdir, odir, w, h):
    print("\n=== P12: Placa de anclaje 3D ===")
    d = os.path.join(wdir, "p12")
    iso_p12 = (-1.15, 0.85, 1.15)
    return [x for x in (
        _mesh_3d(os.path.join(d, "med", "Mesh1_anclaje_contacto.med"), odir, "p12_1_malla_contacto_3d.png", w, h, pos_dir=iso_p12, zoom=0.64),
        _show_field_3d(os.path.join(d, "anclaje_monolitico.rmed"), odir, "p12_2_monolitico_siyy.png", w, h,
                       ("SIGM_NOEU",), "SIYY", "SIYY monolitico [Pa]", pos_dir=iso_p12, zoom=0.64, clim=(-2.0e7, 2.0e7)),
        _show_field_3d(os.path.join(d, "anclaje_contacto_elastico.rmed"), odir, "p12_3_contacto_despegue.png", w, h,
                       ("DEPL",), "DY", "DY contacto [m] (deformada x40)", warp=40.0, pos_dir=iso_p12, zoom=0.64,
                       clim=(-1.0e-3, 1.0e-3), ghost=True),
        _show_field_3d(os.path.join(d, "anclaje_contacto_plastico.rmed"), odir, "p12_4_placa_plastica_vmis.png", w, h,
                       ("SIEQ_NOEU",), "VMIS", "Von Mises con plasticidad [Pa]", pos_dir=iso_p12, zoom=0.64, clim=(0.0, 2.8e8)),
    ) if x]


def main():
    parser = argparse.ArgumentParser(description="Generador ParaVis PNG para P04 a P12.")
    parser.add_argument("--work-dir", default=r"D:\v2023\WORK\mmc_practicas")
    parser.add_argument("--out-dir", default=None)
    parser.add_argument("--practica", default="all",
                        help="all o lista separada por comas (p04,p05,...,p12)")
    parser.add_argument("--res", default="1600x960")
    args = parser.parse_args()

    _require_paraview()
    w, h = [int(x) for x in args.res.lower().split("x")]
    out_dir = args.out_dir or os.path.join(args.work_dir, "graficos_paravis")
    if not os.path.isdir(out_dir):
        os.makedirs(out_dir)

    dispatch = {
        "p04": render_p04,
        "p05": render_p05,
        "p06": render_p06,
        "p07": render_p07,
        "p08": render_p08,
        "p09": render_p09,
        "p10": render_p10,
        "p11": render_p11,
        "p12": render_p12,
    }
    if args.practica == "all":
        targets = sorted(dispatch.keys())
    else:
        targets = [x.strip() for x in args.practica.split(",") if x.strip() in dispatch]

    all_pngs = []
    for pid in targets:
        all_pngs.extend(dispatch[pid](args.work_dir, out_dir, w, h))

    print("\nTotal graficos ParaVis generados (P04-P12): {}".format(len(all_pngs)))


if __name__ == "__main__":
    main()
