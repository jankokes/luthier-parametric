bl_info = {
    "name": "Luthier Parametric",
    "author": "Jan Kokeš <kokeskokeskokes@gmail.com>",
    "version": (1, 3, 7),
    "blender": (4, 2, 0),
    "location": "View3D > Sidebar > Luthier",
    "description": "Multi-neck & multi-course parametric string instrument generator",
    "category": "Add Mesh",
}

import bpy
import math
import ast
import os
import json
import bmesh
from mathutils import Vector, Matrix
from bpy.props import (
    FloatProperty, IntProperty, StringProperty, BoolProperty,
    EnumProperty, PointerProperty, CollectionProperty
)
from bpy.types import PropertyGroup, Operator, Panel, UIList

_q5 = math.pow(5.0, 0.25)
def _meantone_ratio(steps):
    freq = math.pow(_q5, steps)
    while freq >= 2.0:
        freq /= 2.0
    while freq < 1.0:
        freq *= 2.0
    return 1.0 / freq

TEMPERAMENT_RATIOS = {
    "EQUAL": [1.0 / pow(2.0, i / 12.0) for i in range(12)],
    "PYTHAGOREAN": [
        1.0, 243.0/256.0, 8.0/9.0, 27.0/32.0, 64.0/81.0, 3.0/4.0,
        512.0/729.0, 2.0/3.0, 81.0/128.0, 16.0/27.0, 9.0/16.0, 128.0/243.0
    ],
    "JUST": [
        1.0, 15.0/16.0, 8.0/9.0, 5.0/6.0, 4.0/5.0, 3.0/4.0,
        32.0/45.0, 2.0/3.0, 5.0/8.0, 3.0/5.0, 9.0/16.0, 8.0/15.0
    ],
    "MEANTONE": [
        1.0, _meantone_ratio(-5), _meantone_ratio(2), _meantone_ratio(-3),
        _meantone_ratio(4), _meantone_ratio(-1), _meantone_ratio(6), _meantone_ratio(1),
        _meantone_ratio(-4), _meantone_ratio(3), _meantone_ratio(-2), _meantone_ratio(5),
    ],
    "WERCKMEISTER": [
        1.0, 243.0/256.0, 1.0 / (math.pow(2.0, 0.25) * 9.0 / 8.0 / math.pow(2.0, 0.25)),
        27.0/32.0, 1.0 / (math.pow(2.0, 0.75) * 81.0 / 64.0 / 1.5), 3.0/4.0,
        512.0/729.0, 1.0 / math.pow(2.0, 7.0/12.0), 81.0/128.0,
        1.0 / (math.pow(2.0, 0.75) * 27.0 / 16.0 / 1.5), 9.0/16.0, 128.0/243.0
    ],
    "VALLOTTI": [
        1.0, 243.0/256.0, 1.0 / (math.pow(1.5, 2.0) / 2.0 * math.pow(81.0/80.0, 1.0/3.0)),
        27.0/32.0, 1.0 / (math.pow(1.5, 4.0) / 4.0 * math.pow(80.0/81.0, 2.0/3.0)), 3.0/4.0,
        512.0/729.0, 1.0 / (1.5 * math.pow(80.0/81.0, 1.0/6.0)), 81.0/128.0,
        1.0 / (math.pow(1.5, 3.0) / 2.0 * math.pow(80.0/81.0, 0.5)), 9.0/16.0, 128.0/243.0
    ],
}

NOTE_TO_SEMI = {
    "C": 0, "C#": 1, "DB": 1, "D": 2, "D#": 3, "EB": 3,
    "E": 4, "F": 5, "F#": 6, "GB": 6, "G": 7, "G#": 8,
    "AB": 8, "A": 9, "A#": 10, "BB": 10, "B": 11, "H": 11
}

def vec_len2(A, B):
    return math.hypot(A[0] - B[0], A[1] - B[1])

def to_rad(deg):
    return (math.pi / 180.0) * (deg % 360.0)

def line_intersection(p, q):
    A, B = p[0], p[1]
    C, D = q[0], q[1]
    denom = (B[0]*D[1] - B[0]*C[1] - A[0]*D[1] + A[0]*C[1] - B[1]*D[0] + A[1]*D[0] + B[1]*C[0] - A[1]*C[0])
    if denom == 0:
        return [A[0], A[1]]
    t = 1.0 * (A[0]*C[1] - A[0]*D[1] + C[0]*D[1] + A[1]*D[0] - C[1]*D[0] - A[1]*C[0]) / denom
    return [A[0] + (B[0] - A[0])*t, A[1] + (B[1] - A[1])*t]

def rotate_around(S, B, target_deg):
    target_deg = target_deg % 360.0
    if target_deg == 0:
        return list(B)
    vec = [B[0] - S[0], B[1] - S[1]]
    vv = vec_len2(B, S)
    if vv == 0:
        return list(B)
    cosfi = max(-1.0, min(1.0, vec[0] / vv))
    angle = (to_rad(target_deg) + math.acos(cosfi)) % (2 * math.pi)
    sign = -1 if angle >= math.pi else 1
    if angle >= math.pi:
        angle -= math.pi
    return [S[0] + math.cos(angle)*vv*sign, S[1] + math.sin(angle)*vv*sign]

def fretboard_z_at(x, y_nut, y_bridge, w_nut, w_bridge, y_cur, rad_nut, rad_bridge, romberg_m=0.0):
    t = 0.0 if y_nut == y_bridge else (y_cur - y_bridge) / (y_nut - y_bridge)
    r_cur = w_bridge + (w_nut - w_bridge) * t
    rad_cur = rad_bridge + (rad_nut - rad_bridge) * t
    if r_cur == 0 or rad_cur == 0:
        return 0.0
    z = math.sin(math.acos(min(1.0, abs(x) / r_cur))) * r_cur * rad_cur
    x_start = -0.38 * r_cur
    if romberg_m > 0.0 and x < x_start:
        bevel_cur = romberg_m * (1.0 - t * 0.85)
        k_slope = (x_start - x) / max(1e-6, (r_cur + x_start))
        z_plane = fretboard_z_at(x_start, y_nut, y_bridge, w_nut, w_bridge, y_cur, rad_nut, rad_bridge, 0.0) - bevel_cur * k_slope
        z = min(z, z_plane)
    return z

def link_mesh_to_col(col, name, verts, edges, faces):
    mesh = bpy.data.meshes.new(name)
    obj = bpy.data.objects.new(name, mesh)
    col.objects.link(obj)
    mesh.from_pydata(verts, edges, faces)
    mesh.update(calc_edges=True)
    mesh.validate(verbose=False)
    return obj
def _g(name, tuning, gauges, scale, frets, spread_n, spread_b, width_n, width_b,
       temp="EQUAL", c_nut=2.2, c_bridge=2.6, fw=2.2, rad_n=0.0, rad_b=0.0,
       fan_n=0.0, fan_b=0.0, act_b=2.5, act_t=2.0, br_b=0.0, br_t=0.0,
       fb_d=6.0, sc_style="NONE", sc_n=0.0, sc_b=0.0, nk_n=15.0, nk_b=18.0,
       asym_n=0.5, asym_b=0.5, nut_t=4.0, br_t_mm=4.0, romberg=0.0,
       has_neck=True, has_fb=True, has_frets=True, has_headstock=True, ox=0.0, oy=0.0, rz=0.0,
       heel_style="NONE", heel_shape="ELLIPSE", heel_fret=12, heel_depth=85.0, heel_w=28.0, heel_hyp=2.2, heel_len=32.0,
       hs_style="ANGLED_25D", tuners="[3, 3]", hs_len=175.0, hs_w=76.0, hs_thick=15.0,
       hs_ang=14.0, hs_step=7.0, t_ang_l=3.0, t_ang_r=3.0, t_dia=10.0,
       peg_taper=30.0, sc_turns=1.75, sc_size=38.0, eye_dia=11.0, eye_w=24.0):
    return {
        "name": name, "string_tuning": tuning, "string_gauges": gauges,
        "temperament": temp, "tones_per_octave": 12, "root_key": "E",
        "course_spacing_nut": c_nut, "course_spacing_bridge": c_bridge,
        "scale_length": scale, "fret_count": frets, "fret_width": fw,
        "fret_crown_height": 1.2, "fret_tang_width": 0.55, "fret_tang_depth": 1.6,
        "string_spread_nut": spread_n, "string_spread_bridge": spread_b,
        "neck_width_nut": width_n, "neck_width_bridge": width_b,
        "radius_ratio_nut": rad_n, "radius_ratio_bridge": rad_b, "romberg_bevel": romberg,
        "fan_angle_nut": fan_n, "fan_angle_bridge": fan_b,
        "action_bass": act_b, "action_treble": act_t,
        "bridge_height_bass": br_b, "bridge_height_treble": br_t,
        "fretboard_depth": fb_d, "scallop_style": sc_style,
        "scallop_nut": sc_n, "scallop_bridge": sc_b,
        "neck_depth_nut": nk_n, "neck_depth_bridge": nk_b,
        "neck_asym_nut": asym_n, "neck_asym_bridge": asym_b,
        "nut_thickness": nut_t, "bridge_thickness": br_t_mm,
        "has_neck": has_neck, "has_fretboard": has_fb, "has_frets": has_frets, "has_headstock": has_headstock,
        "offset_x": ox, "offset_y": oy, "rotate_z": rz,
        "heel_style": heel_style, "heel_bottom_shape": heel_shape,
        "heel_start_fret": heel_fret, "heel_depth": heel_depth,
        "heel_cap_width": heel_w, "heel_cap_length": heel_len, "heel_hyperbolicity": heel_hyp,
        "headstock_style": hs_style, "tuner_layout": tuners, "headstock_length": hs_len,
        "headstock_width_end": hs_w, "headstock_thickness": hs_thick, "headstock_angle": hs_ang,
        "headstock_step_down": hs_step, "tuner_angle_left": t_ang_l, "tuner_angle_right": t_ang_r,
        "tuner_hole_dia": t_dia,
        "peg_taper": peg_taper, "scroll_turns": sc_turns, "scroll_size": sc_size,
        "eye_diameter": eye_dia, "eye_width": eye_w,
    }

BUILTIN_PRESETS = {
    "CLASSICAL": {
        "label": "Classical Guitar",
        "groups": [_g("Classical Neck", "E, B, G, D, A, E", "[28, 32, 40, 30, 36, 44]",
                      650.0, 19, 43.0, 58.0, 52.0, 65.0, fw=2.0, act_b=3.8, act_t=3.0, fb_d=6.5, nk_n=16.0, nk_b=18.5, nut_t=5.0, br_t_mm=3.0,
                      heel_style="SPANISH", heel_shape="ELLIPSE", heel_fret=12, heel_depth=85.0, heel_w=18.0, heel_len=24.0, heel_hyp=2.4,
                      hs_style="SLOTTED_25D", tuners="[3, 3]", hs_len=185.0, hs_w=78.0, hs_thick=18.0, hs_ang=14.0, t_ang_l=2.0, t_ang_r=2.0, t_dia=9.5)],
    },
    "ELECTRIC": {
        "label": "Electric Guitar",
        "groups": [_g("Main Neck", "E, B, G, D, A, E", "[10, 13, 17, 26, 36, 46]",
                      648.0, 24, 35.5, 52.5, 42.5, 56.5, fw=2.4, rad_n=0.08, rad_b=0.06, act_b=1.9, act_t=1.5, fb_d=5.5, nk_n=14.5, nk_b=16.5, asym_n=0.45, asym_b=0.55,
                      heel_style="BOLT_ON", heel_fret=16, heel_depth=22.0,
                      hs_style="FLAT_25D", tuners="[6, 0]", hs_len=180.0, hs_w=85.0, hs_thick=14.5, hs_step=7.0, t_ang_l=4.0, t_ang_r=0.0, t_dia=10.0)],

    },
    "STEEL_STRING_ACOUSTIC": {
        "label": "Steel-String Acoustic (Dreadnought)",
        "groups": [_g("Acoustic Neck", "E, B, G, D, A, E", "[12, 16, 24, 32, 42, 53]",
                      648.0, 20, 38.0, 54.0, 44.5, 56.0, fw=2.1, rad_n=0.062, rad_b=0.062,
                      act_b=2.4, act_t=1.9, fb_d=6.0, nk_n=15.0, nk_b=18.0, asym_n=0.45, asym_b=0.55, nut_t=4.5, br_t_mm=3.2,
                      heel_style="SPANISH", heel_shape="PARABOLA", heel_fret=14, heel_depth=95.0, heel_w=16.0, heel_len=22.0, heel_hyp=2.2,
                      hs_style="ANGLED_25D", tuners="[3, 3]", hs_len=175.0, hs_w=76.0, hs_thick=15.0, hs_ang=14.0, t_ang_l=3.0, t_ang_r=3.0, t_dia=10.0)],
    },
    "BASS_GUITAR": {
        "label": "Electric Bass (4-String)",
        "groups": [_g("Bass Neck", "G, D, A, E", "[45, 65, 85, 105]",
                      864.0, 24, 31.0, 57.0, 38.0, 64.0, fw=2.7, rad_n=0.08, rad_b=0.06, nk_n=16.5, nk_b=19.5, asym_n=0.45, asym_b=0.55,
                      heel_style="NECK_THROUGH", heel_fret=16, heel_depth=38.0,
                      hs_style="FLAT_25D", tuners="[4, 0]", hs_len=205.0, hs_w=95.0, hs_thick=15.5, hs_step=8.0, t_ang_l=4.5, t_ang_r=0.0, t_dia=14.0)],

    },
    "TWELVE_STRING": {
        "label": "12-String Guitar",
        "groups": [_g("Main 12-String Neck", "E, B, G, D, A, E", "[[10,10],[14,14],[23,8],[30,12],[39,18],[47,27]]",
                      648.0, 20, 41.0, 56.0, 48.0, 61.0, c_nut=2.3, c_bridge=2.8, rad_n=0.065, rad_b=0.055, fan_b=3.0,
                      heel_style="SPANISH", heel_shape="PARABOLA", heel_fret=14, heel_depth=95.0, heel_w=18.0, heel_len=24.0, heel_hyp=2.2,
                      hs_style="SLOTTED_25D", tuners="[6, 6]", hs_len=265.0, hs_w=86.0, hs_thick=18.0, hs_ang=14.0, t_ang_l=2.5, t_ang_r=2.5, t_dia=9.5)],
    },
    "VIOLIN": {
        "label": "Violin",
        "groups": [_g("Violin Fingerboard", "E, A, D, G", "[10, 14, 21, 29]",
                      328.0, 24, 16.5, 34.0, 24.0, 42.0, temp="PYTHAGOREAN", fw=0.01, rad_n=0.30, rad_b=0.42, act_b=3.5, act_t=2.5, br_b=2.5, br_t=1.0, fb_d=5.0, nk_n=13.0, nk_b=15.0, has_frets=False,
                      heel_style="SPANISH", heel_shape="ELLIPSE", heel_fret=7, heel_depth=36.0, heel_w=12.0, heel_len=14.0, heel_hyp=2.0,
                      hs_style="SCROLL_3D", tuners="[2, 2]", hs_len=78.0, hs_w=14.0, hs_thick=18.0, hs_ang=12.0, t_dia=7.8, peg_taper=30.0, sc_turns=1.75, sc_size=36.0, eye_dia=10.5, eye_w=24.0)],
    },
    "VIOLA": {
        "label": "Viola",
        "groups": [_g("Viola Fingerboard", "A, D, G, C", "[14, 20, 28, 38]",
                      375.0, 24, 18.0, 38.0, 26.0, 46.0, temp="PYTHAGOREAN", fw=0.01, rad_n=0.30, rad_b=0.42, act_b=4.0, act_t=2.8, br_b=3.0, br_t=1.2, fb_d=5.5, nk_n=14.0, nk_b=16.5, has_frets=False,
                      heel_style="SPANISH", heel_shape="ELLIPSE", heel_fret=7, heel_depth=40.0, heel_w=13.0, heel_len=15.0, heel_hyp=2.0,
                      hs_style="SCROLL_3D", tuners="[2, 2]", hs_len=88.0, hs_w=15.5, hs_thick=20.0, hs_ang=12.0, t_dia=8.5, peg_taper=30.0, sc_turns=1.75, sc_size=41.0, eye_dia=12.0, eye_w=27.0)],
    },
    "CELLO": {
        "label": "Cello",
        "groups": [_g("Cello Fingerboard", "A, D, G, C", "[28, 38, 52, 68]",
                      690.0, 24, 22.0, 48.0, 32.0, 62.0, temp="PYTHAGOREAN", fw=0.01, rad_n=0.32, rad_b=0.45, act_b=5.5, act_t=3.8, br_b=5.0, br_t=2.0, fb_d=8.0, nk_n=20.0, nk_b=24.0, nut_t=6.0, br_t_mm=9.0, has_frets=False,
                      heel_style="SPANISH", heel_shape="ELLIPSE", heel_fret=7, heel_depth=95.0, heel_w=20.0, heel_len=24.0, heel_hyp=2.0,
                      hs_style="SCROLL_3D", tuners="[2, 2]", hs_len=145.0, hs_w=21.0, hs_thick=30.0, hs_ang=13.0, t_dia=13.5, peg_taper=30.0, sc_turns=1.75, sc_size=64.0, eye_dia=18.0, eye_w=42.0)],
    },
    "DOUBLE_BASS": {
        "label": "Double Bass",
        "groups": [_g("Double Bass Fingerboard", "G, D, A, E", "[65, 85, 105, 130]",
                      1050.0, 24, 31.0, 76.0, 43.0, 92.0, temp="PYTHAGOREAN", fw=0.01, rad_n=0.35, rad_b=0.48, act_b=7.5, act_t=5.5, br_b=7.0, br_t=3.0, fb_d=11.0, nk_n=27.0, nk_b=32.0, nut_t=8.0, br_t_mm=14.0, has_frets=False,
                      heel_style="SPANISH", heel_shape="ELLIPSE", heel_fret=7, heel_depth=135.0, heel_w=28.0, heel_len=32.0, heel_hyp=2.0,
                      hs_style="SCROLL_3D", tuners="[2, 2]", hs_len=195.0, hs_w=28.0, hs_thick=40.0, hs_ang=13.0, t_dia=18.0, peg_taper=25.0, sc_turns=1.75, sc_size=88.0, eye_dia=24.0, eye_w=56.0)],
    },
    "BANJO": {
        "label": "Banjo (5-String)",
        "groups": [
            _g("Main 4 Strings", "D, B, G, D", "[10, 12, 16, 23]",
               667.0, 22, 22.0, 36.0, 29.0, 43.0, fw=1.8, act_b=2.8, act_t=2.4, fb_d=5.5, br_t_mm=3.0, ox=3.5,
               heel_style="SPANISH", heel_shape="ELLIPSE", heel_fret=16, heel_depth=55.0, heel_w=16.0, heel_len=18.0, heel_hyp=2.0,
               hs_style="ANGLED_25D", tuners="[2, 2]", hs_len=145.0, hs_w=64.0, hs_thick=14.0, hs_ang=13.0, t_ang_l=2.5, t_ang_r=2.5, t_dia=9.5),
            _g("5th Drone String (5th Fret)", "G", "[10]",
               499.7, 17, 1.0, 1.0, 8.0, 8.0, fw=1.8, has_neck=False, has_fb=False, has_frets=False, has_headstock=False, ox=-18.5, rz=-0.8),
        ],
    },
    "MANDOLIN": {
        "label": "Mandolin (8-String)",
        "groups": [_g("Mandolin Neck", "E, A, D, G", "[[11,11],[15,15],[26,26],[40,40]]",
                      352.0, 24, 23.0, 36.0, 29.0, 43.0, c_nut=2.0, c_bridge=2.4, fw=1.6, rad_n=0.10, rad_b=0.08, act_b=1.8, act_t=1.4, fb_d=5.0, nk_n=13.5, nk_b=16.0, nut_t=3.5,
                      heel_style="SPANISH", heel_shape="ELLIPSE", heel_fret=12, heel_depth=45.0, heel_w=14.0, heel_len=16.0, heel_hyp=2.2)],
    },
    "UKULELE": {
        "label": "Ukulele",
        "groups": [_g("Ukulele Neck", "A, E, C, G", "[22, 28, 32, 25]",
                      380.0, 18, 28.0, 40.0, 35.0, 47.0, fw=1.6, act_b=2.4, act_t=2.0, fb_d=4.5, nk_n=13.0, nk_b=15.0, nut_t=3.5, br_t_mm=3.5,
                      heel_style="SPANISH", heel_shape="ELLIPSE", heel_fret=12, heel_depth=52.0, heel_w=14.0, heel_len=16.0, heel_hyp=2.2,
                      hs_style="ANGLED_25D", tuners="[2, 2]", hs_len=115.0, hs_w=54.0, hs_thick=12.0, hs_ang=12.0, t_ang_l=2.5, t_ang_r=2.5, t_dia=8.5)],
    },
    "RENAISSANCE_LUTE": {
        "label": "Renaissance Lute (8-Course)",
        "groups": [_g("Lute Neck", "G, D, A, F, C, G, F, D", "[18,[22,22],[26,26],[32,32],[40,20],[50,24],[60,28],[72,32]]",
                      590.0, 10, 54.0, 76.0, 60.0, 82.0, temp="MEANTONE", c_nut=1.8, c_bridge=2.4, fw=1.2, act_b=2.6, act_t=2.0, fb_d=4.0, nk_n=13.0, nk_b=16.0, nut_t=3.5,
                      heel_style="SPANISH", heel_shape="GOTHIC", heel_fret=8, heel_depth=65.0, heel_w=22.0, heel_len=24.0, heel_hyp=2.0,
                      hs_style="SLOTTED_25D", tuners="[8, 7]", hs_len=210.0, hs_w=72.0, hs_thick=16.0, hs_ang=14.0, t_ang_l=2.0, t_ang_r=2.0, t_dia=8.5)],
    },
    "BAROQUE_THEORBO": {
        "label": "Baroque Theorbo (14-Course)",
        "groups": [
            _g("Fingerboard Courses (1-8)", "A, E, B, G, D, A, G, F", "[16, 20, [24,24], [30,30], [36,36], [44,22], [52,26], [62,30]]",
               670.0, 10, 52.0, 72.0, 58.0, 78.0, temp="MEANTONE", c_nut=1.8, c_bridge=2.3, fw=1.2, fb_d=4.0, ox=32.0,
               heel_style="SPANISH", heel_shape="GOTHIC", heel_fret=8, heel_depth=75.0, heel_w=24.0, heel_len=26.0, heel_hyp=2.0,
               hs_style="SLOTTED_25D", tuners="[7, 7]", hs_len=200.0, hs_w=70.0, hs_thick=16.0, hs_ang=14.0, t_ang_l=2.0, t_ang_r=2.0, t_dia=8.5),
            _g("Extended Bass Borduns (9-14)", "E, D, C, B, A, G", "[54, 62, 70, 78, 88, 98]",
               980.0, 10, 38.0, 48.0, 46.0, 56.0, temp="MEANTONE", has_neck=False, has_fb=False, has_frets=False, has_headstock=True, ox=-38.0, rz=-1.5,
               heel_style="NONE",
               hs_style="SLOTTED_25D", tuners="[3, 3]", hs_len=165.0, hs_w=58.0, hs_thick=16.0, hs_ang=12.0, t_ang_l=1.5, t_ang_r=1.5, t_dia=9.0),
        ],
    },
    "ARPEGGIONE": {
        "label": "Arpeggione (Bowed Guitar-Cello)",
        "groups": [_g("Arpeggione Fingerboard", "E, B, G, D, A, E", "[12, 16, 22, 30, 40, 52]",
                      660.0, 24, 34.0, 56.0, 42.0, 66.0, temp="PYTHAGOREAN", fw=1.6, rad_n=0.25, rad_b=0.35,
                      act_b=4.5, act_t=3.0, br_b=4.5, br_t=2.0, fb_d=7.0, nk_n=17.0, nk_b=21.0,
                      nut_t=5.0, br_t_mm=7.0, has_neck=True, has_fb=True, has_frets=True,
                      heel_style="SPANISH", heel_shape="ELLIPSE", heel_fret=12, heel_depth=90.0, heel_w=20.0, heel_len=26.0, heel_hyp=2.2,
                      hs_style="SCROLL_3D", tuners="[3, 3]", hs_len=145.0, hs_w=26.0, hs_thick=26.0, hs_ang=13.0, t_dia=11.0, peg_taper=30.0, sc_turns=1.75, sc_size=56.0, eye_dia=16.0, eye_w=38.0)],
    },
    "CONCERT_ZITHER": {
        "label": "Concert Zither (32-String)",
        "groups": [
            _g("Melody Fretboard (5 Strings)", "A, A, D, G, C", "[10, 10, 14, 22, 30]",
               415.0, 29, 24.0, 32.0, 32.0, 40.0, fw=1.5, act_b=2.0, act_t=1.6, fb_d=5.0, has_neck=False, has_fb=True, has_frets=True, has_headstock=True, ox=105.0, heel_style="NONE",
               hs_style="FLAT_25D", tuners="[5, 0]", hs_len=110.0, hs_w=46.0, hs_thick=14.0, hs_step=4.0, t_ang_l=2.0, t_ang_r=0.0, t_dia=6.5),
            _g("Fanned Harp Accompaniment (27 Strings)", "Eb, Bb, F, C, G, D, A, E, B, F#, C#, G#, Eb, Bb, F, C, G, D, A, E, B, F#, C#, G#, Eb, Bb, F",
               "[12,13,14,15,16,18,20,22,24,26,28,30,32,35,38,42,46,50,54,58,62,68,74,80,88,96,105]",
               520.0, 12, 235.0, 155.0, 245.0, 165.0, fan_n=22.0, fan_b=3.47, act_b=2.5, act_t=2.5, fb_d=4.0, nut_t=4.0, has_neck=False, has_fb=False, has_frets=False, has_headstock=True, ox=-15.0, oy=0.0, rz=3.47, heel_style="NONE",
               hs_style="HARP_25D", tuners="[27, 0]", hs_len=95.0, hs_w=295.0, hs_thick=16.0, hs_step=3.0, t_ang_l=0.0, t_ang_r=0.0, t_dia=5.5),
        ],
    },

}

GROUP_KEYS = [
    "name", "string_tuning", "string_gauges", "temperament", "tones_per_octave", "root_key",
    "course_spacing_nut", "course_spacing_bridge", "scale_length", "fret_count",
    "fret_width", "fret_crown_height", "fret_tang_width", "fret_tang_depth",
    "string_spread_nut", "string_spread_bridge", "neck_width_nut", "neck_width_bridge",
    "radius_ratio_nut", "radius_ratio_bridge", "romberg_bevel",
    "fan_angle_nut", "fan_angle_bridge", "action_bass", "action_treble",
    "bridge_height_bass", "bridge_height_treble", "fretboard_depth", "scallop_style",
    "scallop_nut", "scallop_bridge", "neck_depth_nut", "neck_depth_bridge",
    "neck_asym_nut", "neck_asym_bridge", "nut_thickness", "bridge_thickness",
    "has_neck", "has_fretboard", "has_frets", "has_headstock", "offset_x", "offset_y", "rotate_z",
    "headstock_style", "tuner_layout", "headstock_length", "headstock_width_end", "headstock_thickness",
    "headstock_angle", "headstock_step_down", "tuner_angle_left", "tuner_angle_right", "tuner_hole_dia",
    "peg_taper", "scroll_turns", "scroll_size", "eye_diameter", "eye_width",
    "heel_style", "heel_bottom_shape", "heel_start_fret", "heel_depth", "heel_cap_width", "heel_hyperbolicity", "heel_cap_length",

]

def get_user_presets_path():
    user_dir = bpy.utils.extension_path_user(__package__, create=True)
    return os.path.join(user_dir, "luthier_user_presets_v2.json")

def load_user_presets():
    path = get_user_presets_path()
    if os.path.exists(path):
        try:
            with open(path, "r", encoding="utf-8") as f:
                return json.load(f)
        except Exception:
            return {}
    return {}

def save_user_presets(data):
    with open(get_user_presets_path(), "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, ensure_ascii=False)

def get_all_presets():
    merged = dict(BUILTIN_PRESETS)
    merged.update(load_user_presets())
    return merged

def preset_enum_items(self, context):
    return [(k, v.get("label", k), "") for k, v in get_all_presets().items()]

def load_preset_into_settings(props, preset_key):
    data = get_all_presets().get(preset_key)
    if not data:
        return
    props.groups.clear()
    for g_data in data.get("groups", []):
        item = props.groups.add()
        for k in GROUP_KEYS:
            if k in g_data and hasattr(item, k):
                setattr(item, k, g_data[k])
    props.active_group_index = 0
    for grp in props.groups:
        _sync_comp_sliders(grp)


def apply_preset(self, context):
    load_preset_into_settings(self, self.preset)

_COMP_UPDATING = False

def _sync_comp_sliders(grp):
    global _COMP_UPDATING
    if _COMP_UPDATING:
        return
    try:
        gauges = ast.literal_eval(grp.string_gauges)
        count = len(gauges) if isinstance(gauges, (list, tuple)) else 6
    except Exception:
        count = 6
    count = max(1, min(64, count))

    notes = [n.strip() for n in grp.string_tuning.split(",") if n.strip()]
    labels = list(reversed(notes))
    if len(labels) < count:
        labels.extend([f"S{i+1}" for i in range(len(labels), count)])
    else:
        labels = labels[:count]

    _COMP_UPDATING = True
    try:
        while len(grp.string_comps) < count:
            grp.string_comps.add()
        while len(grp.string_comps) > count:
            grp.string_comps.remove(len(grp.string_comps) - 1)

        for i in range(count):
            grp.string_comps[i].label = labels[i]

        if count > 1:
            v0 = grp.string_comps[0].value
            v_last = grp.string_comps[-1].value
            for i in range(1, count - 1):
                base = v0 + (v_last - v0) * (i / (count - 1))
                grp.string_comps[i].value = base + grp.string_comps[i].delta
    finally:
        _COMP_UPDATING = False

def _on_comp_slider_update(self, context):
    global _COMP_UPDATING
    if _COMP_UPDATING:
        return

    target = None
    op = getattr(context, "active_operator", None)
    if op and hasattr(op, "string_comps") and any(item == self for item in op.string_comps):
        target = op
    else:
        props = getattr(context.scene, "luthier_props", None)
        if props and props.groups:
            target = props.groups[props.active_group_index]

    if not target:
        return
    n = len(target.string_comps)
    if n <= 1:
        return

    idx = next((i for i, item in enumerate(target.string_comps) if item == self), -1)
    if idx == -1:
        return

    _COMP_UPDATING = True
    try:
        v0 = target.string_comps[0].value
        v_last = target.string_comps[-1].value
        if idx == 0 or idx == n - 1:
            for i in range(1, n - 1):
                base = v0 + (v_last - v0) * (i / (n - 1))
                target.string_comps[i].value = base + target.string_comps[i].delta
        else:
            base = v0 + (v_last - v0) * (idx / (n - 1))
            target.string_comps[idx].delta = self.value - base
    finally:
        _COMP_UPDATING = False


class LUTHIER_OT_ResetCompensation(Operator):
    bl_idname = "luthier.reset_compensation"
    bl_label = "Reset Compensation"
    bl_description = "Reset all string compensations to 0.0 mm"

    def execute(self, context):
        global _COMP_UPDATING
        props = context.scene.luthier_props
        if not props.groups:
            return {'CANCELLED'}
        grp = props.groups[props.active_group_index]
        _sync_comp_sliders(grp)
        _COMP_UPDATING = True

        try:
            for item in grp.string_comps:
                item.value = 0.0
                item.delta = 0.0
        finally:
            _COMP_UPDATING = False
        return {'FINISHED'}

class LUTHIER_PG_StringComp(PropertyGroup):
    label: StringProperty(default="E")
    value: FloatProperty(
        name="Compensation (mm)",
        default=0.0,
        min=-5.0,
        max=15.0,
        precision=2,
        update=_on_comp_slider_update,
    )
    delta: FloatProperty(default=0.0)

class LUTHIER_PG_StringGroup(PropertyGroup):
    name: StringProperty(name="Group Name", default="String Group")
    has_neck: BoolProperty(name="Generate Neck", default=True)
    has_fretboard: BoolProperty(name="Generate Fretboard", default=True)
    has_frets: BoolProperty(name="Generate 3D Frets", default=True)
    has_headstock: BoolProperty(name="Generate Headstock", default=False)

    headstock_style: EnumProperty(
        name="Headstock Style",
        items=[
            ("FLAT_25D", "2.5D Flat / Step-Down (Fender)", "Flat headstock parallel to neck with optional step-down"),
            ("ANGLED_25D", "2.5D+ Angled Solid (Gibson)", "Tilted solid headstock with tuner holes"),
            ("SLOTTED_25D", "2.5D++ Slotted (Classical)", "Tilted headstock with two longitudinal tuner slots"),
            ("SCROLL_3D", "3D Pegbox & Scroll (Violin)", "Tapered pegbox with 1:X tapered peg holes and carved 3D scroll"),
            ("HARP_25D", "2.5D Harp / Zither Pinblock", "Angled pinblock following fanned string trajectories"),
        ],
        default="ANGLED_25D",
    )
    tuner_layout: StringProperty(name="Tuner Layout [L, R]", default="[3, 3]")
    headstock_length: FloatProperty(name="Headstock Length (mm)", default=175.0, min=40.0, max=400.0)
    headstock_width_end: FloatProperty(name="Tip Width (mm)", default=76.0, min=10.0, max=250.0)
    headstock_thickness: FloatProperty(name="Thickness (mm)", default=15.0, min=4.0, max=35.0)
    headstock_angle: FloatProperty(name="Tilt Angle (deg)", default=14.0, min=0.0, max=35.0)
    headstock_step_down: FloatProperty(name="Step-Down (mm)", default=7.0, min=0.0, max=25.0)
    tuner_angle_left: FloatProperty(name="Left Row Angle (deg)", default=3.0, min=-25.0, max=25.0)
    tuner_angle_right: FloatProperty(name="Right Row Angle (deg)", default=3.0, min=-25.0, max=25.0)
    tuner_hole_dia: FloatProperty(name="Tuner Hole Dia (mm)", default=10.0, min=4.0, max=22.0)
    peg_taper: FloatProperty(name="Peg Taper (1:X)", default=30.0, min=0.0, max=100.0)
    scroll_turns: FloatProperty(name="Scroll Turns", default=1.75, min=0.5, max=3.5)
    scroll_size: FloatProperty(name="Scroll Diameter (mm)", default=38.0, min=15.0, max=120.0)
    eye_diameter: FloatProperty(name="Eye Diameter (mm)", default=11.0, min=3.0, max=40.0)
    eye_width: FloatProperty(name="Eye Width (mm)", default=24.0, min=6.0, max=90.0)

    offset_x: FloatProperty(name="Offset X (mm)", default=0.0, min=-500.0, max=500.0)
    offset_y: FloatProperty(name="Bridge Offset Y (mm)", default=0.0, min=-500.0, max=500.0)
    rotate_z: FloatProperty(name="Rotate Z (deg)", default=0.0, min=-90.0, max=90.0)

    temperament: EnumProperty(
        name="Temperament",
        items=[
            ("EQUAL", "12-TET / EDO", "Equal divisions per octave"),
            ("PYTHAGOREAN", "Pythagorean (Pure 3:2)", "Pure fifths tuning"),
            ("JUST", "Just Intonation (5-Limit)", "Pure harmonic ratios"),
            ("MEANTONE", "Quarter-Comma Meantone", "Renaissance lute & early keyboard tuning"),
            ("WERCKMEISTER", "Werckmeister III", "Baroque well-tempered"),
            ("VALLOTTI", "Vallotti", "Classical well-tempered"),
        ],
        default="EQUAL",
    )
    tones_per_octave: IntProperty(name="Tones per Octave (EDO)", default=12, min=5, max=72)
    root_key: EnumProperty(
        name="Key (Tonic)",
        items=[
            ("C", "C", ""), ("C#", "C# / Db", ""), ("D", "D", ""), ("EB", "Eb / D#", ""),
            ("E", "E", ""), ("F", "F", ""), ("F#", "F# / Gb", ""), ("G", "G", ""),
            ("AB", "Ab / G#", ""), ("A", "A", ""), ("BB", "Bb / A#", ""), ("B", "B (H)", ""),
        ],
        default="E",
    )
    string_tuning: StringProperty(
        name="Tuning (High -> Low)", default="E, B, G, D, A, E",
        update=lambda self, ctx: _sync_comp_sliders(self)
    )
    string_gauges: StringProperty(
        name="Strings / Courses", default="[[10,10],[14,14],[23,8],[30,12],[39,18],[47,27]]",
        update=lambda self, ctx: _sync_comp_sliders(self)
    )
    string_comps: CollectionProperty(type=LUTHIER_PG_StringComp)

    course_spacing_nut: FloatProperty(name="Course Nut (mm)", default=2.3, min=0.5, max=10.0)
    course_spacing_bridge: FloatProperty(name="Course Bridge (mm)", default=2.8, min=0.5, max=10.0)

    scale_length: FloatProperty(name="Scale Length (mm)", default=648.0, min=50.0, max=1800.0)
    fret_count: IntProperty(name="Frets", default=20, min=1, max=36)
    fret_width: FloatProperty(name="Fret Crown Width (mm)", default=2.2, min=0.0, max=5.0)
    fret_crown_height: FloatProperty(name="Fret Crown Height (mm)", default=1.2, min=0.2, max=4.0)
    fret_tang_width: FloatProperty(name="Fret Tang Width (mm)", default=0.55, min=0.1, max=2.0)
    fret_tang_depth: FloatProperty(name="Fret Tang Depth (mm)", default=1.6, min=0.2, max=4.0)

    string_spread_nut: FloatProperty(name="Spread Nut (mm)", default=41.0, min=0.0, max=1000.0)
    string_spread_bridge: FloatProperty(name="Spread Bridge (mm)", default=56.0, min=0.0, max=1000.0)
    neck_width_nut: FloatProperty(name="Width Nut (mm)", default=48.0, min=4.0, max=1000.0)
    neck_width_bridge: FloatProperty(name="Width Bridge (mm)", default=61.0, min=4.0, max=1000.0)


    radius_ratio_nut: FloatProperty(name="Radius Nut", default=0.065, min=0.0, max=0.8, precision=3)
    radius_ratio_bridge: FloatProperty(name="Radius Bridge", default=0.055, min=0.0, max=0.8, precision=3)
    romberg_bevel: FloatProperty(name="Romberg Bevel (mm)", default=0.0, min=0.0, max=10.0)
    fan_angle_nut: FloatProperty(name="Fan Nut (deg)", default=0.0, min=-60.0, max=60.0)
    fan_angle_bridge: FloatProperty(name="Fan Bridge (deg)", default=3.0, min=-60.0, max=60.0)

    action_bass: FloatProperty(name="Action Bass 12th (mm)", default=2.5, min=0.2, max=20.0)
    action_treble: FloatProperty(name="Action Treble 12th (mm)", default=2.0, min=0.2, max=20.0)
    bridge_height_bass: FloatProperty(name="Bridge Extra Bass (mm)", default=0.0, min=-5.0, max=30.0)
    bridge_height_treble: FloatProperty(name="Bridge Extra Treble (mm)", default=0.0, min=-5.0, max=30.0)

    fretboard_depth: FloatProperty(name="Fretboard Depth (mm)", default=6.0, min=1.0, max=25.0)
    scallop_style: EnumProperty(
        name="Scalloping Style",
        items=[("NONE", "None (Smooth)", ""), ("CLASSIC", "Classic (Symmetric)", ""), ("STAGGERED", "Staggered (Asymmetric)", "")],
        default="NONE",
    )
    scallop_nut: FloatProperty(name="Scallop Nut (mm)", default=0.0, min=0.0, max=5.0)
    scallop_bridge: FloatProperty(name="Scallop Bridge (mm)", default=0.0, min=0.0, max=5.0)

    neck_depth_nut: FloatProperty(name="Neck Depth Nut (mm)", default=15.5, min=4.0, max=50.0)
    neck_depth_bridge: FloatProperty(name="Neck Depth Bridge (mm)", default=18.0, min=4.0, max=50.0)
    neck_asym_nut: FloatProperty(name="Profile Asym Nut", default=0.45, min=0.1, max=0.9)
    neck_asym_bridge: FloatProperty(name="Profile Asym Bridge", default=0.55, min=0.1, max=0.9)

    nut_thickness: FloatProperty(name="Nut Thickness (mm)", default=4.5, min=1.0, max=20.0)
    bridge_thickness: FloatProperty(name="Bridge Thickness (mm)", default=5.0, min=1.0, max=25.0)

    heel_style: EnumProperty(
        name="Heel Style",
        items=[
            ("NONE", "None (Set-Neck / Flush)", "Ends flush with fretboard end"),
            ("SPANISH", "Spanish Heel", "Classic tapered heel rising to body depth"),
            ("BOLT_ON", "Bolt-On Heel", "Flattened block for body neck pocket"),
            ("NECK_THROUGH", "Neck-Through Body", "Continuous central beam extending past bridge"),
        ],
        default="NONE",
    )
    heel_bottom_shape: EnumProperty(
        name="Heel Cap Shape",
        items=[
            ("ELLIPSE", "Ellipse (Smooth)", "Classic rounded elliptical cap"),
            ("PARABOLA", "Parabola", "Tapered parabolic arch"),
            ("GOTHIC", "Gothic Arch (Pointed)", "Pointed arch with central spine"),
        ],
        default="ELLIPSE",
    )
    heel_start_fret: IntProperty(name="Heel Start Fret", default=12, min=5, max=24)
    heel_depth: FloatProperty(name="Heel Depth (mm)", default=85.0, min=15.0, max=150.0)
    heel_cap_width: FloatProperty(name="Heel Cap Width (mm)", default=28.0, min=6.0, max=100.0)
    heel_cap_length: FloatProperty(name="Heel Cap Length (mm)", default=32.0, min=8.0, max=80.0)
    heel_hyperbolicity: FloatProperty(name="Heel Hyperbolicity", default=2.2, min=0.5, max=6.0)


class LUTHIER_PG_Settings(PropertyGroup):
    preset: EnumProperty(name="Preset", items=preset_enum_items, update=apply_preset)
    groups: CollectionProperty(type=LUTHIER_PG_StringGroup)
    active_group_index: IntProperty(name="Active Group Index", default=0)
    resolution: IntProperty(name="Smoothness", default=3, min=1, max=12)
    replace_previous: BoolProperty(name="Replace Previous Build", default=True)
    left_handed: BoolProperty(name="Left-Handed (Mirror X)", default=False)
    scale_to_mm: BoolProperty(name="Scale to Millimeters (1 BU = 1 mm)", default=True)

class LUTHIER_OT_AddStringGroup(Operator):
    bl_idname = "luthier.add_string_group"
    bl_label = "Add String Group"
    bl_description = "Add another independent neck / string bank (e.g. drone string, bass borduns, 2nd neck)"

    def execute(self, context):
        props = context.scene.luthier_props
        item = props.groups.add()
        idx = len(props.groups)
        item.name = f"String Group {idx}"
        item.offset_x = -45.0 * (idx - 1)
        props.active_group_index = idx - 1
        _sync_comp_sliders(item)
        return {'FINISHED'}

class LUTHIER_OT_RemoveStringGroup(Operator):
    bl_idname = "luthier.remove_string_group"
    bl_label = "Remove String Group"
    bl_description = "Remove selected string group"

    def execute(self, context):
        props = context.scene.luthier_props
        if len(props.groups) <= 1:
            self.report({'WARNING'}, "At least one string group is required.")
            return {'CANCELLED'}
        props.groups.remove(props.active_group_index)
        props.active_group_index = max(0, min(props.active_group_index, len(props.groups) - 1))
        return {'FINISHED'}

class LUTHIER_OT_AddPreset(Operator):
    bl_idname = "luthier.add_preset"
    bl_label = "Save Custom Preset"
    preset_name: StringProperty(name="Instrument Name", default="My Multi-Neck Instrument")

    def invoke(self, context, event):
        return context.window_manager.invoke_props_dialog(self)

    def execute(self, context):
        props = context.scene.luthier_props
        clean_label = self.preset_name.strip()
        if not clean_label:
            return {'CANCELLED'}
        key = "USER_" + "".join(c if c.isalnum() else "_" for c in clean_label.upper())
        groups_list = [{k: getattr(g, k) for k in GROUP_KEYS} for g in props.groups]
        user_presets = load_user_presets()
        user_presets[key] = {"label": clean_label, "groups": groups_list}
        save_user_presets(user_presets)
        props.preset = key
        self.report({'INFO'}, f"Saved preset '{clean_label}'.")
        return {'FINISHED'}
class LUTHIER_OT_RemovePreset(Operator):
    bl_idname = "luthier.remove_preset"
    bl_label = "Delete Custom Preset"

    def execute(self, context):
        props = context.scene.luthier_props
        if props.preset in BUILTIN_PRESETS:
            self.report({'WARNING'}, "Built-in presets cannot be deleted.")
            return {'CANCELLED'}
        user_presets = load_user_presets()
        if props.preset in user_presets:
            del user_presets[props.preset]
            save_user_presets(user_presets)
            props.preset = "TWELVE_STRING"
        return {'FINISHED'}

def generate_single_group(col, grp, grp_idx, vyhlazeni):
    suffix = f"_{grp_idx + 1:02d}"
    strunyin = ast.literal_eval(grp.string_gauges)
    strun = len(strunyin)

    dylkastruny = grp.scale_length / 1000.0
    roztecparunulak = grp.course_spacing_nut / 1000.0
    roztecparukobylka = grp.course_spacing_bridge / 1000.0
    roztecstrununulaku = grp.string_spread_nut / 1000.0
    roztecstrunukobylky = grp.string_spread_bridge / 1000.0
    rozteckrkuunulaku = max(0.002, grp.neck_width_nut / 1000.0)
    rozteckrkuukobylky = max(0.002, grp.neck_width_bridge / 1000.0)

    pomerzakulacenisirkykvyscenultehopracze = grp.radius_ratio_nut
    pomerzakulacenisirkykvyscekobylky = grp.radius_ratio_bridge
    romberg_m = grp.romberg_bevel / 1000.0
    naklopenikobylky = grp.fan_angle_bridge
    naklopeninulaku = grp.fan_angle_nut

    hluboka = grp.action_bass / 1000.0
    vysoka = grp.action_treble / 1000.0
    kobylka_extra_hlu = grp.bridge_height_bass / 1000.0
    kobylka_extra_vys = grp.bridge_height_treble / 1000.0
    prazcu = grp.fret_count
    hloubkahmatniku = grp.fretboard_depth / 1000.0
    scallopingunultaku = grp.scallop_nut / 1000.0
    scallopingukobylky = grp.scallop_bridge / 1000.0
    prumerprazcu = grp.fret_width / 1000.0

    pomerkruhukelipseunultaku = grp.neck_asym_nut
    pomerkruhukelipseukobylky = grp.neck_asym_bridge
    hloubkakrkuunultaku = grp.neck_depth_nut / 1000.0
    hloubkakrkukobylky = grp.neck_depth_bridge / 1000.0
    tloustkanultaku = grp.nut_thickness / 1000.0
    tloustkakobylky = grp.bridge_thickness / 1000.0

    polomernultaku = rozteckrkuunulaku / 2.0
    polomerkobylky = rozteckrkuukobylky / 2.0
    krajhlu = [[-polomernultaku, dylkastruny, 0.0], [-polomerkobylky, 0.0, 0.0]]
    krajvys = [[polomernultaku, dylkastruny, 0.0], [polomerkobylky, 0.0, 0.0]]

    strunynultak = [krajhlu[0]]
    strunykobylka = [krajhlu[1]]
    if strun == 1:
        strunynultak.append([0.0, dylkastruny, 0.0])
        strunykobylka.append([0.0, 0.0, 0.0])
        pomeryx = [0.0, 0.5, 1.0]
    else:
        margin_n = ((rozteckrkuunulaku - roztecstrununulaku) / 2.0) / rozteckrkuunulaku
        step_n = (roztecstrununulaku / rozteckrkuunulaku) / (strun - 1)
        pomeryx_nul = [0.0, margin_n] + [margin_n + i * step_n for i in range(1, strun)] + [1.0]

        margin_b = ((rozteckrkuukobylky - roztecstrunukobylky) / 2.0) / rozteckrkuukobylky
        step_b = (roztecstrunukobylky / rozteckrkuukobylky) / (strun - 1)
        pomeryx_kob = [0.0, margin_b] + [margin_b + i * step_b for i in range(1, strun)] + [1.0]

        pomeryx = pomeryx_nul
        for i in range(1, len(pomeryx_nul) - 1):
            pn = pomeryx_nul[i]
            pk = pomeryx_kob[i]
            strunynultak.append([krajhlu[0][0] + (krajvys[0][0] - krajhlu[0][0]) * pn, dylkastruny, 0.0])
            strunykobylka.append([krajhlu[1][0] + (krajvys[1][0] - krajhlu[1][0]) * pk, 0.0, 0.0])
    strunynultak.append(krajvys[0])
    strunykobylka.append(krajvys[1])


    def subdivide_line(pts):
        out = [pts[0]]
        for idx in range(len(pts) - 1):
            p1, p2 = pts[idx], pts[idx + 1]
            for j in range(vyhlazeni):
                pom = (j + 1) / (vyhlazeni + 1)
                out.append([p1[0] + (p2[0] - p1[0]) * pom, p1[1], p1[2]])
            out.append(p2)
        return out

    megastrunynultak = subdivide_line(strunynultak)
    megastrunykobylka = subdivide_line(strunykobylka)
    megastruny = [[list(m), list(megastrunykobylka[i])] for i, m in enumerate(megastrunynultak)]
    struny = [[list(s), list(strunykobylka[i])] for i, s in enumerate(strunynultak)]

    for target in (struny, megastruny):
        anultaku = target[-1][0][0]
        akobylky = target[-1][1][0]
        for s in target:
            z0 = fretboard_z_at(s[0][0], dylkastruny, 0.0, anultaku, akobylky, dylkastruny, pomerzakulacenisirkykvyscenultehopracze, pomerzakulacenisirkykvyscekobylky, romberg_m)
            z1 = fretboard_z_at(s[1][0], dylkastruny, 0.0, anultaku, akobylky, 0.0, pomerzakulacenisirkykvyscenultehopracze, pomerzakulacenisirkykvyscekobylky, romberg_m)
            s[0][2] = z0
            s[1][2] = z1

    def skew_lines(base_lines, ref_lines=None):
        res = []
        tan_n = math.tan(to_rad(naklopeninulaku))
        tan_b = math.tan(to_rad(naklopenikobylky))

        for s in base_lines:
            yn = dylkastruny + s[0][0] * tan_n
            yb = 0.0 + s[1][0] * tan_b
            res.append([[s[0][0], yn, s[0][2]], [s[1][0], yb, s[1][2]]])
        return res



    sikmystruny = skew_lines(struny)
    sikmymegastruny = skew_lines(megastruny, sikmystruny)

    created_objs = []

    if grp.has_fretboard or grp.has_frets:
        hluboka2 = line_intersection([[pomeryx[1], hluboka], [pomeryx[-2], vysoka]], [[pomeryx[0], 0], [pomeryx[0], 1]])[1]
        vysoka2 = line_intersection([[pomeryx[1], hluboka], [pomeryx[-2], vysoka]], [[pomeryx[-1], 0], [pomeryx[-1], 1]])[1]

        ratios_oct = TEMPERAMENT_RATIOS.get(grp.temperament, TEMPERAMENT_RATIOS["EQUAL"])
        tonic_semi = NOTE_TO_SEMI.get(grp.root_key, 0)
        raw_notes = [n.strip().upper() for n in grp.string_tuning.split(",") if n.strip()]
        course_semis = [NOTE_TO_SEMI.get(n, 0) for n in reversed(raw_notes)]
        if len(course_semis) < strun:
            course_semis.extend([0] * (strun - len(course_semis)))

        krok_rezy = vyhlazeni + 1
        hrubeprazce = []
        for idx_m, m in enumerate(sikmymegastruny):
            sbor_idx = max(0, min(strun - 1, int(round((idx_m - krok_rezy) / krok_rezy))))
            open_semi = course_semis[sbor_idx]
            rel_open = (open_semi - tonic_semi) % 12
            ratio_open = ratios_oct[rel_open]

            struna = [m[0]]
            for j in range(1, prazcu + 1):
                if grp.temperament == "EQUAL":
                    edo = max(5, grp.tones_per_octave)
                    pomer_od_kobylky = 1.0 / pow(2.0, j / float(edo))
                else:
                    rel_fret = (open_semi + j - tonic_semi) % 12
                    oktav_posun = ((open_semi - tonic_semi) % 12 + j) // 12
                    pomer_od_kobylky = (ratios_oct[rel_fret] / (2.0 ** oktav_posun)) / ratio_open

                y = m[1][1] + (m[0][1] - m[1][1]) * pomer_od_kobylky
                x = m[1][0] + (m[0][0] - m[1][0]) * pomer_od_kobylky
                z = line_intersection([[y, 0], [y, 1]], [[m[0][1], m[0][2]], [m[1][1], m[1][2]]])[1]
                polomerstruny = (m[0][1] - m[1][1]) / 2.0
                prazecodstredu = y - polomerstruny - m[1][1]
                alfa = math.acos(max(-1.0, min(1.0, prazecodstredu / polomerstruny)))
                vysoko = line_intersection(
                    [[x, 0], [x, 1]],
                    [[(sikmymegastruny[0][0][0] + sikmymegastruny[0][1][0]) / 2.0, hluboka2],
                     [(sikmymegastruny[-1][0][0] + sikmymegastruny[-1][1][0]) / 2.0, vysoka2]]
                )[1]
                z -= math.sin(alfa) * vysoko
                struna.append([x, y, z])
                if j == prazcu:
                    edo_div = float(max(5, grp.tones_per_octave)) if grp.temperament == "EQUAL" else 12.0
                    overhang = (y - m[1][1]) * (1.0 - 1.0 / pow(2.0, 0.65 / edo_div))
                    y_end = y - overhang
                    t_end = 0.0 if (m[0][1] == m[1][1]) else (y_end - m[1][1]) / (m[0][1] - m[1][1])
                    x_end = m[1][0] + (m[0][0] - m[1][0]) * t_end
                    z_end = line_intersection([[y_end, 0], [y_end, 1]], [[m[0][1], m[0][2]], [m[1][1], m[1][2]]])[1]
                    prazec_end_od_stredu = y_end - polomerstruny - m[1][1]
                    alfa_end = math.acos(max(-1.0, min(1.0, prazec_end_od_stredu / polomerstruny)))
                    z_end -= math.sin(alfa_end) * vysoko
                    struna.append([x_end, y_end, z_end])


            hrubeprazce.append(struna)
        if grp.has_fretboard:
            jemneprazce = []
            fret_col_indices = set()
            for i, p in enumerate(hrubeprazce):
                multiprazci = []
                for j, b in enumerate(p):
                    if j < len(p) - 1:
                        if i == 0 and j > 0:
                            fret_col_indices.add(len(multiprazci))
                        pocatek, konec = b, p[j + 1]
                        seznambodu = [pocatek]
                        is_last_overhang = (j == len(p) - 2)

                        if grp.scallop_style == "NONE" or is_last_overhang or (scallopingunultaku == 0.0 and scallopingukobylky == 0.0):
                            kroku_smooth = max(2, vyhlazeni)
                            for k in range(1, kroku_smooth):
                                t = k / kroku_smooth
                                seznambodu.append([pocatek[0] + (konec[0] - pocatek[0]) * t, pocatek[1] + (konec[1] - pocatek[1]) * t, pocatek[2] + (konec[2] - pocatek[2]) * t])
                        elif grp.scallop_style == "CLASSIC":
                            stred_y = (pocatek[1] + konec[1]) / 2.0
                            scallop_hloubka = line_intersection([[stred_y, 0], [stred_y, 1]], [[hrubeprazce[i][0][1], scallopingunultaku], [hrubeprazce[i][-1][1], scallopingukobylky]])[1]
                            kroku_scallop = max(4, vyhlazeni * 2)
                            for k in range(1, kroku_scallop):
                                t = k / kroku_scallop
                                z_rovne = pocatek[2] + (konec[2] - pocatek[2]) * t
                                seznambodu.append([pocatek[0] + (konec[0] - pocatek[0]) * t, pocatek[1] + (konec[1] - pocatek[1]) * t, z_rovne - math.sin(t * math.pi) * scallop_hloubka])
                        elif grp.scallop_style == "STAGGERED":
                            S1 = [pocatek[0], pocatek[1], pocatek[2] - prumerprazcu / 2.0]
                            uhel = 0.0
                            for k in range(1, vyhlazeni + 2):
                                uhel += 90.0 / (vyhlazeni + 1)
                                db = rotate_around([S1[1], S1[2]], [pocatek[1], pocatek[2]], uhel)
                                db.insert(0, line_intersection([[db[0], 1], [db[0], 0]], [[pocatek[1], pocatek[0]], [konec[1], konec[0]]])[1])
                                seznambodu.append(db)
                            dp = seznambodu[-1]
                            scalloping = line_intersection([[dp[1], 0], [dp[1], 1]], [[hrubeprazce[i][0][1], scallopingunultaku], [hrubeprazce[i][-1][1], scallopingukobylky]])[1]
                            S2y = dp[1] - (scalloping - prumerprazcu / 2.0)
                            S2x = line_intersection([[S2y, 0], [S2y, 1]], [[pocatek[1], pocatek[0]], [konec[1], konec[0]]])[1]
                            S2 = [S2x, S2y, dp[2]]
                            uhel = 0.0
                            for k in range(1, vyhlazeni + 2):
                                uhel -= 90.0 / (vyhlazeni + 1)
                                db = rotate_around([S2[1], S2[2]], [dp[1], dp[2]], uhel)
                                db.insert(0, line_intersection([[db[0], 1], [db[0], 0]], [[pocatek[1], pocatek[0]], [konec[1], konec[0]]])[1])
                                seznambodu.append(db)
                            ps, ks = seznambodu[-1], hrubeprazce[i][j + 1]
                            ss = [(ps[0] + ks[0]) / 2.0, (ps[1] + ks[1]) / 2.0, (ps[2] + ks[2]) / 2.0]
                            pvs = (ks[2] - ps[2]) / 2.0
                            uhel = 270.0
                            for k in range(1, vyhlazeni + 2):
                                uhel -= 90.0 / (vyhlazeni + 1)
                                y = ps[1] + (ss[1] - ps[1]) * (k / (vyhlazeni + 1))
                                x = line_intersection([[y, 0], [y, 1]], [[ps[1], ps[0]], [ss[1], ss[0]]])[1]
                                seznambodu.append([x, y, ss[2] + math.sin(to_rad(uhel)) * pvs])
                            for k in range(1, vyhlazeni + 1):
                                uhel -= 90.0 / (vyhlazeni + 1)
                                y = ss[1] + (ks[1] - ss[1]) * (k / (vyhlazeni + 1))
                                x = line_intersection([[y, 0], [y, 1]], [[ss[1], ss[0]], [ks[1], ks[0]]])[1]
                                seznambodu.append([x, y, ss[2] + math.sin(to_rad(uhel)) * pvs])
                        multiprazci.extend(seznambodu)
                    else:
                        multiprazci.append(b)
                jemneprazce.append(multiprazci)

            verts_fb, faces_fb = [], []
            num_rows, row_len = len(jemneprazce), len(jemneprazce[0])
            for p in jemneprazce:
                verts_fb.extend(p)
            offset_bot = len(verts_fb)
            for p in jemneprazce:
                verts_fb.extend([[b[0], b[1], -hloubkahmatniku] for b in p])

            for i in range(num_rows - 1):
                for j in range(row_len - 1):
                    v00 = i * row_len + j
                    v01, v10, v11 = v00 + 1, v00 + row_len, v00 + row_len + 1
                    faces_fb.append([v00, v01, v11, v10])
                    faces_fb.append([offset_bot + v00, offset_bot + v10, offset_bot + v11, offset_bot + v01])
            for i in range(num_rows - 1):
                t0, t1 = i * row_len, (i + 1) * row_len
                faces_fb.append([t0, t1, offset_bot + t1, offset_bot + t0])
                t0, t1 = i * row_len + row_len - 1, (i + 1) * row_len + row_len - 1
                faces_fb.append([t1, t0, offset_bot + t0, offset_bot + t1])
            for j in range(row_len - 1):
                faces_fb.append([j + 1, j, offset_bot + j, offset_bot + j + 1])
                t0, t1 = (num_rows - 1) * row_len + j, (num_rows - 1) * row_len + j + 1
                faces_fb.append([t0, t1, offset_bot + t1, offset_bot + t0])

            fb_obj = link_mesh_to_col(col, f"Fretboard{suffix}", verts_fb, [], faces_fb)
            seam_edges = {(min(r * row_len + ci, (r + 1) * row_len + ci), max(r * row_len + ci, (r + 1) * row_len + ci))
                          for ci in fret_col_indices for r in range(num_rows - 1)}
            for edge in fb_obj.data.edges:
                if (min(edge.vertices[0], edge.vertices[1]), max(edge.vertices[0], edge.vertices[1])) in seam_edges:
                    edge.use_seam = True
            created_objs.append(fb_obj)

        if grp.has_frets and prumerprazcu >= 0.0002:
            cw, ch = prumerprazcu, grp.fret_crown_height / 1000.0
            tw, td = grp.fret_tang_width / 1000.0, grp.fret_tang_depth / 1000.0
            arc_steps = max(6, vyhlazeni * 2)
            profile_uv = [(-tw / 2.0, -td), (-tw / 2.0, 0.0), (-cw / 2.0, 0.0)]
            for s_idx in range(1, arc_steps):
                theta = math.pi * (1.0 - s_idx / arc_steps)
                profile_uv.append(((cw / 2.0) * math.cos(theta), ch * math.sin(theta)))
            profile_uv.extend([(cw / 2.0, 0.0), (tw / 2.0, 0.0), (tw / 2.0, -td)])

            p_len, verts_fr, faces_fr = len(profile_uv), [], []
            num_str_cuts = len(hrubeprazce)
            for j_fret in range(0, prazcu + 1):
                base_vert = len(verts_fr)
                for i_cut in range(num_str_cuts):
                    pt = hrubeprazce[i_cut][j_fret]
                    if i_cut < num_str_cuts - 1:
                        pn = hrubeprazce[i_cut + 1][j_fret]
                        tx, ty = pn[0] - pt[0], pn[1] - pt[1]
                    else:
                        pp = hrubeprazce[i_cut - 1][j_fret]
                        tx, ty = pt[0] - pp[0], pt[1] - pp[1]
                    tl = math.hypot(tx, ty) or 1.0
                    tx, ty = tx / tl, ty / tl
                    nx, ny = -ty, tx
                    for u, v in profile_uv:
                        verts_fr.append([pt[0] + nx * u, pt[1] + ny * u, pt[2] + v])

                for i_cut in range(num_str_cuts - 1):
                    r0, r1 = base_vert + i_cut * p_len, base_vert + (i_cut + 1) * p_len
                    for k in range(p_len):
                        kn = (k + 1) % p_len
                        faces_fr.append([r0 + k, r1 + k, r1 + kn, r0 + kn])
                faces_fr.append([base_vert + k for k in range(p_len)])
                faces_fr.append([base_vert + (num_str_cuts - 1) * p_len + k for k in reversed(range(p_len))])
            fr_obj = link_mesh_to_col(col, f"Frets{suffix}", verts_fr, [], faces_fr)
            bm_tmp = bmesh.new()
            bm_tmp.from_mesh(fr_obj.data)
            bmesh.ops.recalc_face_normals(bm_tmp, faces=bm_tmp.faces)
            bm_tmp.to_mesh(fr_obj.data)
            bm_tmp.free()
            created_objs.append(fr_obj)
    jenstruny = [s for i, s in enumerate(sikmystruny) if 0 < i < len(struny) - 1]
    zakladkrku = [sikmystruny[0], sikmystruny[-1]]
    struny_serazene = list(reversed(strunyin))
    vsechnystruny = []

    for i, s in enumerate(jenstruny):
        polozka = struny_serazene[i]
        sbor = list(reversed(polozka)) if isinstance(polozka, (list, tuple)) else [polozka]
        pocet_v_sboru = len(sbor)
        for j, tloustka_in in enumerate(sbor):
            prumer_m = tloustka_in * 2.54 / 100000.0
            offset_nasobek = j - (pocet_v_sboru - 1) / 2.0

            x_nul = s[0][0] + offset_nasobek * roztecparunulak
            y_nul = line_intersection([[x_nul, 0], [x_nul, 1]], [[zakladkrku[0][0][0], zakladkrku[0][0][1]], [zakladkrku[-1][0][0], zakladkrku[-1][0][1]]])[1]
            z_nul = fretboard_z_at(x_nul, dylkastruny, 0, struny[-1][0][0], struny[-1][1][0], y_nul, pomerzakulacenisirkykvyscenultehopracze, pomerzakulacenisirkykvyscekobylky, romberg_m)

            x_kob = s[1][0] + offset_nasobek * roztecparukobylka
            y_kob = line_intersection([[x_kob, 0], [x_kob, 1]], [[zakladkrku[0][1][0], zakladkrku[0][1][1]], [zakladkrku[-1][1][0], zakladkrku[-1][1][1]]])[1]
            comp_m = (grp.string_comps[i].value / 1000.0) if i < len(grp.string_comps) else 0.0
            y_kob -= comp_m
            z_kob = fretboard_z_at(x_kob, dylkastruny, 0, struny[-1][0][0], struny[-1][1][0], y_kob, pomerzakulacenisirkykvyscenultehopracze, pomerzakulacenisirkykvyscekobylky, romberg_m)

            t_asym = (x_kob - zakladkrku[0][1][0]) / max(1e-6, (zakladkrku[-1][1][0] - zakladkrku[0][1][0]))
            z_kob += kobylka_extra_hlu + (kobylka_extra_vys - kobylka_extra_hlu) * t_asym
            vsechnystruny.append([[x_nul, y_nul, z_nul], [x_kob, y_kob, z_kob], prumer_m])

    vsechnystruny.sort(key=lambda item: item[0][0])

    for idx_s, st in enumerate(vsechnystruny):
        polomerstruny = st[2] / 2.0
        bod_nul = Vector((st[0][0], st[0][1], st[0][2] + polomerstruny))
        bod_kob = Vector((st[1][0], st[1][1], st[1][2] + polomerstruny))
        stred = (bod_nul + bod_kob) / 2.0
        vektor = bod_kob - bod_nul
        mat_rot = vektor.to_track_quat('Z', 'Y').to_matrix().to_4x4()
        mat_rot.translation = stred

        bm = bmesh.new()
        bmesh.ops.create_cone(
            bm, cap_ends=True, cap_tris=False, segments=max(12, vyhlazeni * 4),
            radius1=polomerstruny, radius2=polomerstruny, depth=vektor.length, matrix=mat_rot
        )
        str_mesh = bpy.data.meshes.new(f"String{suffix}_{idx_s + 1:02d}")
        bm.to_mesh(str_mesh)
        bm.free()
        str_obj = bpy.data.objects.new(f"String{suffix}_{idx_s + 1:02d}", str_mesh)
        col.objects.link(str_obj)
        created_objs.append(str_obj)

    if grp.has_neck:
        # 1. Zjisteni presne Y-souradnice konce hmatniku (za poslednim prazcem)
        edo_div = float(max(5, grp.tones_per_octave)) if grp.temperament == "EQUAL" else 12.0
        pomer_last_fret = 1.0 / pow(2.0, prazcu / edo_div)
        y_last_l = sikmystruny[0][1][1] + (sikmystruny[0][0][1] - sikmystruny[0][1][1]) * pomer_last_fret
        y_last_r = sikmystruny[-1][1][1] + (sikmystruny[-1][0][1] - sikmystruny[-1][1][1]) * pomer_last_fret
        overhang_l = (y_last_l - sikmystruny[0][1][1]) * (1.0 - 1.0 / pow(2.0, 0.65 / edo_div))
        overhang_r = (y_last_r - sikmystruny[-1][1][1]) * (1.0 - 1.0 / pow(2.0, 0.65 / edo_div))
        y_fb_end_l = y_last_l - overhang_l
        y_fb_end_r = y_last_r - overhang_r

        if grp.heel_style == "NECK_THROUGH":
            y_neck_end = min(sikmystruny[0][1][1], sikmystruny[-1][1][1]) - 0.160
        else:
            y_neck_end = min(y_fb_end_l, y_fb_end_r)
        t_end_l = (sikmystruny[0][0][1] - y_neck_end) / max(1e-6, (sikmystruny[0][0][1] - sikmystruny[0][1][1]))
        t_end_r = (sikmystruny[-1][0][1] - y_neck_end) / max(1e-6, (sikmystruny[-1][0][1] - sikmystruny[-1][1][1]))

        x_end_l = sikmystruny[0][0][0] + (sikmystruny[0][1][0] - sikmystruny[0][0][0]) * t_end_l
        x_end_r = sikmystruny[-1][0][0] + (sikmystruny[-1][1][0] - sikmystruny[-1][0][0]) * t_end_r

        y_heel_start = dylkastruny / pow(2.0, grp.heel_start_fret / 12.0)
        # Patka dosahne plne hloubky tesne pred koncem hmatniku, aby zbytek sel rovne zariznout
        y_heel_body = max(y_neck_end + 0.002, dylkastruny / pow(2.0, (grp.heel_start_fret + 2.5) / 12.0))
        heel_d_m = grp.heel_depth / 1000.0
        heel_w_m = grp.heel_cap_width / 1000.0
        heel_l_m = grp.heel_cap_length / 1000.0
        heel_hyp = grp.heel_hyperbolicity

        cuts_y = 32 * vyhlazeni
        obrys1 = [[sikmystruny[0][0][0] + (x_end_l - sikmystruny[0][0][0]) * i / cuts_y,
                   sikmystruny[0][0][1] + (y_neck_end - sikmystruny[0][0][1]) * i / cuts_y,
                   -hloubkahmatniku] for i in range(cuts_y + 1)]
        obrys2 = [[sikmystruny[-1][0][0] + (x_end_r - sikmystruny[-1][0][0]) * i / cuts_y,
                   sikmystruny[-1][0][1] + (y_neck_end - sikmystruny[-1][0][1]) * i / cuts_y,
                   -hloubkahmatniku] for i in range(cuts_y + 1)]
        krk = []
        spine_indices = set()
        mid_idx = 8 * vyhlazeni + 1

        for i, o in enumerate(obrys1):
            t_y = i / cuts_y
            pom_el = pomerkruhukelipseunultaku + (pomerkruhukelipseukobylky - pomerkruhukelipseunultaku) * t_y
            hl_krk = hloubkakrkuunultaku + (hloubkakrkukobylky - hloubkakrkuunultaku) * t_y
            A, B = o, obrys2[i]
            y_cur = (A[1] + B[1]) / 2.0

            t_heel = 0.0
            if grp.heel_style != "NONE" and y_cur < y_heel_start and y_heel_start > y_heel_body:
                raw_t = min(1.0, max(0.0, (y_heel_start - y_cur) / (y_heel_start - y_heel_body)))
                t_heel = pow(raw_t, heel_hyp) if grp.heel_style == "SPANISH" else min(1.0, raw_t * 2.0)

            if grp.heel_style in ("SPANISH", "BOLT_ON") and t_heel > 0.0:
                hl_krk = hl_krk + (heel_d_m - hl_krk) * t_heel

            S = [B[0] + (A[0] - B[0]) * pom_el, y_cur, A[2]]
            uhel, vejce = 0.0, [B]
            for j in range(1, 8 * vyhlazeni + 2):
                uhel += 90.0 / (8 * vyhlazeni + 1)
                db = rotate_around([S[0], S[2]], [B[0], B[2]], -uhel)
                y_interp = B[1] + (A[1] - B[1]) * ((B[0] - db[0]) / max(1e-6, (B[0] - A[0])))
                vejce.append([db[0], y_interp, db[1]])
            moje_hl = vejce[-1][2]
            uhel, antivejce = 0.0, [A]
            for j in range(1, 8 * vyhlazeni + 1):
                uhel -= 90.0 / (8 * vyhlazeni + 1)
                db = rotate_around([S[0], S[2]], [A[0], A[2]], -uhel)
                y_interp = B[1] + (A[1] - B[1]) * ((B[0] - db[0]) / max(1e-6, (B[0] - A[0])))
                antivejce.append([db[0], y_interp, vejce[j][2]])
            for v in reversed(antivejce):
                vejce.append(v)

            x_center = (A[0] + B[0]) / 2.0
            half_w_top = abs(B[0] - A[0]) / 2.0
            half_w_cap = min(half_w_top * 0.9, max(0.002, heel_w_m / 2.0))

            for j, v in enumerate(vejce):
                if 0 < j < len(vejce) - 1:
                    norm_z = abs(v[2] - A[2]) / max(1e-6, abs(moje_hl - A[2]))
                    u_arc = abs(j - mid_idx) / float(mid_idx)

                    if grp.heel_style in ("BOLT_ON", "NECK_THROUGH") and t_heel > 0.0:
                        sign_x = 1.0 if v[0] >= x_center else -1.0
                        # Zaobleny obdelnikovy prurez (superelipsa n=8)
                        theta_rect = u_arc * (math.pi / 2.0)
                        target_x = x_center + sign_x * half_w_top * pow(math.sin(theta_rect), 0.25)
                        target_z = A[2] - hl_krk * pow(math.cos(theta_rect), 0.25)
                        orig_z = A[2] - norm_z * hl_krk
                        v[0] = v[0] + (target_x - v[0]) * t_heel
                        v[2] = orig_z + (target_z - orig_z) * t_heel

                    elif grp.heel_style == "SPANISH" and t_heel > 0.0:
                        cap_ratio = 0.45
                        sign_x = 1.0 if v[0] >= x_center else -1.0

                        if u_arc <= cap_ratio:
                            u_cap = u_arc / cap_ratio
                            if grp.heel_bottom_shape == "PARABOLA":
                                arch_y = max(0.0, 1.0 - u_cap * u_cap)
                            elif grp.heel_bottom_shape == "GOTHIC":
                                arch_y = max(0.0, 1.0 - pow(u_cap, 0.72))
                                if j == mid_idx and t_heel > 0.1:
                                    spine_indices.add((i, j))
                            else:  # ELLIPSE
                                arch_y = math.sqrt(max(0.0, 1.0 - u_cap * u_cap))

                            target_x = x_center + sign_x * u_cap * half_w_cap
                            target_z = A[2] - hl_krk
                            target_y = y_cur + arch_y * heel_l_m * t_heel
                        else:
                            u_side = (u_arc - cap_ratio) / (1.0 - cap_ratio)
                            target_x = x_center + sign_x * (half_w_cap + (half_w_top - half_w_cap) * u_side)
                            target_z = A[2] - hl_krk * (1.0 - u_side)
                            target_y = y_cur

                        orig_z = A[2] - norm_z * hl_krk
                        v[0] = v[0] + (target_x - v[0]) * t_heel
                        v[1] = v[1] + (target_y - v[1]) * t_heel
                        v[2] = orig_z + (target_z - orig_z) * t_heel
                    else:
                        v[2] = A[2] - norm_z * hl_krk

                # Zarovnani uplne posledniho rezu presne do roviny Y = y_neck_end,
                # aby konec krku a patky byl rovny a pripraveny pro Boolean
                if i == cuts_y:
                    v[1] = y_neck_end

            krk.append(vejce)

        verts_nk, faces_nk, vert, spuntnul, spuntkon = [], [], 0, [], []
        row_v_len = 16 * vyhlazeni + 3
        sharp_edges = set()
        for i, v in enumerate(krk):
            for j, b in enumerate(v):
                verts_nk.append(b)
                if j < len(v) - 1 and i < len(krk) - 1:
                    sp, so_idx = vert + 1, vert + row_v_len
                    faces_nk.append([vert, sp, so_idx + 1, so_idx])
                if (i, j) in spine_indices and (i + 1, j) in spine_indices:
                    sharp_edges.add((vert, vert + row_v_len))
                if i == 0:
                    spuntnul.append(vert)
                if i == len(krk) - 1:
                    spuntkon.append(vert)
                vert += 1

        # 2. Uzavreni horni plochy krku (pod hmatnikem), aby byl mesh 100% vodotesny (manifold)
        for i in range(len(krk) - 1):
            r0_right = i * row_v_len
            r0_left = i * row_v_len + (row_v_len - 1)
            r1_right = (i + 1) * row_v_len
            r1_left = (i + 1) * row_v_len + (row_v_len - 1)
            faces_nk.append([r0_left, r0_right, r1_right, r1_left])

        # Uzavreni obou cel se spravnou orientaci normal
        faces_nk.append(list(reversed(spuntnul)))
        faces_nk.append(spuntkon)

        nk_obj = link_mesh_to_col(col, f"Neck{suffix}", verts_nk, [], faces_nk)
        if sharp_edges:
            for edge in nk_obj.data.edges:
                pair = (min(edge.vertices[0], edge.vertices[1]), max(edge.vertices[0], edge.vertices[1]))
                if pair in sharp_edges:
                    edge.use_edge_sharp = True
        created_objs.append(nk_obj)




    def build_bone(nazev, idx_konce, smer_tloustky, tloustka, zaklad_levy, zaklad_pravy):
        vrcholy_obalky = [[st[idx_konce][0], st[idx_konce][1], st[idx_konce][2] + (st[2] / 2.0) * 1.15] for st in vsechnystruny]
        pokles_kraju = 0.6 / 1000.0
        ridici_body = (
            [[zaklad_levy[0], zaklad_levy[1], vrcholy_obalky[0][2] - pokles_kraju]]
            + vrcholy_obalky
            + [[zaklad_pravy[0], zaklad_pravy[1], vrcholy_obalky[-1][2] - pokles_kraju]]
        )
        def z_obloucku(x):
            for k in range(len(ridici_body) - 1):
                x1, _, z1 = ridici_body[k]
                x2, _, z2 = ridici_body[k + 1]
                if x1 <= x <= x2:
                    t = 0.0 if x2 == x1 else (x - x1) / (x2 - x1)
                    return z1 + (z2 - z1) * t
            return ridici_body[0][2] if x < ridici_body[0][0] else ridici_body[-1][2]

        def y_linie(x):
            x1, y1 = zaklad_levy[0], zaklad_levy[1]
            x2, y2 = zaklad_pravy[0], zaklad_pravy[1]
            t = 0.0 if x2 == x1 else (x - x1) / (x2 - x1)
            return y1 + (y2 - y1) * t

        horni_profil = []
        kroku_kraj = max(3, vyhlazeni)
        x_prvni_limit = vsechnystruny[0][idx_konce][0]
        for k in range(kroku_kraj):
            x = zaklad_levy[0] + (x_prvni_limit - zaklad_levy[0]) * (k / kroku_kraj) * 0.75
            horni_profil.append([x, y_linie(x), z_obloucku(x)])

        for i, st in enumerate(vsechnystruny):
            r = st[2] / 2.0
            sx, sy, sz = st[idx_konce]
            z_dno = sz + r - math.sqrt(2) * r
            max_dx_l = (sx - vsechnystruny[i - 1][idx_konce][0]) * 0.44 if i > 0 else (sx - zaklad_levy[0]) * 0.7
            max_dx_r = (vsechnystruny[i + 1][idx_konce][0] - sx) * 0.44 if i < len(vsechnystruny) - 1 else (zaklad_pravy[0] - sx) * 0.7
            dx_l = max(r * 1.1, min(z_obloucku(sx - r) - z_dno, max_dx_l))
            dx_r = max(r * 1.1, min(z_obloucku(sx + r) - z_dno, max_dx_r))
            xl, xr = sx - dx_l, sx + dx_r
            if horni_profil and xl > horni_profil[-1][0] + 0.00005:
                xm = (horni_profil[-1][0] + xl) / 2.0
                horni_profil.append([xm, y_linie(xm), z_obloucku(xm)])
            horni_profil.extend([[xl, y_linie(xl), z_dno + dx_l], [sx, sy, z_dno], [xr, y_linie(xr), z_dno + dx_r]])

        x_posledni = horni_profil[-1][0]
        for k in range(1, kroku_kraj + 1):
            x = x_posledni + (zaklad_pravy[0] - x_posledni) * (k / kroku_kraj)
            horni_profil.append([x, y_linie(x), z_obloucku(x)])

        def smer_boku(strana_krku):
            dx = strana_krku[1][0] - strana_krku[0][0]
            dy = strana_krku[1][1] - strana_krku[0][1]
            k = (smer_tloustky * tloustka) / abs(dy)
            return dx * k, dy * k

        ox_l, oy_l = smer_boku(zakladkrku[0])
        ox_r, oy_r = smer_boku(zakladkrku[-1])
        z_spodek = -hloubkahmatniku
        x_min, x_max = horni_profil[0][0], horni_profil[-1][0]

        verts, faces, n = [], [], len(horni_profil)
        for strana in range(2):
            for z_val_fn in (lambda pt: pt[2], lambda pt: z_spodek):
                for pt in horni_profil:
                    t = 0.0 if (strana == 0 or x_max == x_min) else (pt[0] - x_min) / (x_max - x_min)
                    ox = 0.0 if strana == 0 else ox_l + (ox_r - ox_l) * t
                    oy = 0.0 if strana == 0 else oy_l + (oy_r - oy_l) * t
                    verts.append([pt[0] + ox, pt[1] + oy, z_val_fn(pt)])

        for k in range(n - 1):
            faces.extend([
                [k, k + 1, n + k + 1, n + k],
                [2 * n + k + 1, 2 * n + k, 3 * n + k, 3 * n + k + 1],
                [k + 1, k, 2 * n + k, 2 * n + k + 1],
                [n + k, n + k + 1, 3 * n + k + 1, 3 * n + k],
            ])
        faces.extend([[0, n, 3 * n, 2 * n], [n - 1, 2 * n + n - 1, 3 * n + n - 1, 2 * n - 1]])
        bone_obj = link_mesh_to_col(col, f"{nazev}{suffix}", verts, [], faces)
        bm_tmp = bmesh.new()
        bm_tmp.from_mesh(bone_obj.data)
        bmesh.ops.recalc_face_normals(bm_tmp, faces=bm_tmp.faces)
        bm_tmp.to_mesh(bone_obj.data)
        bm_tmp.free()
        created_objs.append(bone_obj)
    build_bone("Nut_Bone", 0, -1, tloustkanultaku, zakladkrku[0][0], zakladkrku[-1][0])
    build_bone("Bridge_Bone", 1, 1, tloustkakobylky, zakladkrku[0][1], zakladkrku[-1][1])

    if grp.has_headstock:
        try:
            layout_vals = ast.literal_eval(grp.tuner_layout)
            n_left = int(layout_vals[0]) if len(layout_vals) > 0 else 3
            n_right = int(layout_vals[1]) if len(layout_vals) > 1 else 3
        except Exception:
            n_left, n_right = 3, 3
        n_left = max(0, min(64, n_left))
        n_right = max(0, min(64, n_right))

        hs_len = grp.headstock_length / 1000.0
        hs_thick = grp.headstock_thickness / 1000.0
        hole_r = (grp.tuner_hole_dia / 1000.0) / 2.0
        ang_l = to_rad(grp.tuner_angle_left)
        ang_r = to_rad(grp.tuner_angle_right)

        if grp.headstock_style == "SCROLL_3D":
            hs_w0 = rozteckrkuunulaku
            hs_w1 = max(0.010, grp.headstock_width_end / 1000.0)
            outline_2d = [
                (-hs_w0 / 2.0, 0.0),
                (-hs_w1 / 2.0, hs_len),
                (hs_w1 / 2.0, hs_len),
                (hs_w0 / 2.0, 0.0),
            ]
            hs_w = max(hs_w0, hs_w1)
            z_bots = [-hs_thick, -hs_thick * 0.72, -hs_thick * 0.72, -hs_thick]
        elif grp.headstock_style == "HARP_25D":
            cos_fan_n = max(0.2, math.cos(to_rad(naklopeninulaku)))
            nut_true_w = rozteckrkuunulaku / cos_fan_n
            hs_w = max(nut_true_w, grp.headstock_width_end / 1000.0)
            half_w = hs_w / 2.0
            spread_drift = max(0.0, (roztecstrununulaku - roztecstrunukobylky) * 0.65) + hole_r * 4.0
            outline_2d = [
                (-half_w, 0.0),
                (-half_w, hs_len),
                (half_w + spread_drift, hs_len),
                (half_w + hole_r * 2.5, 0.0),
            ]
            z_bots = [-hs_thick] * 4
        else:
            # Puvodni obdelnikovy polotovar pro FLAT_25D, ANGLED_25D a SLOTTED_25D
            hs_w = max(rozteckrkuunulaku, grp.headstock_width_end / 1000.0)
            half_w = hs_w / 2.0
            outline_2d = [
                (-half_w, 0.0),
                (-half_w, hs_len),
                (half_w, hs_len),
                (half_w, 0.0),
            ]
            z_bots = [-hs_thick] * 4

        bm_hs = bmesh.new()
        top_verts = [bm_hs.verts.new((px, py, 0.0)) for px, py in outline_2d]
        bot_verts = [bm_hs.verts.new((px, py, z_bots[idx_b])) for idx_b, (px, py) in enumerate(outline_2d)]
        bm_hs.verts.ensure_lookup_table()

        bm_hs.faces.new(top_verts)
        bm_hs.faces.new(list(reversed(bot_verts)))
        for k in range(4):
            kn = (k + 1) % 4
            bm_hs.faces.new([top_verts[kn], top_verts[k], bot_verts[k], bot_verts[kn]])

        bmesh.ops.recalc_face_normals(bm_hs, faces=bm_hs.faces)
        hs_mesh = bpy.data.meshes.new(f"Headstock{suffix}")
        bm_hs.to_mesh(hs_mesh)
        bm_hs.free()
        hs_obj = bpy.data.objects.new(f"Headstock{suffix}", hs_mesh)
        col.objects.link(hs_obj)

        # 2. Vyrezani der / drazek podle skutecnych pozic strun na orechu
        bm_cut = bmesh.new()
        x_nut_mid = (zakladkrku[0][0][0] + zakladkrku[-1][0][0]) / 2.0
        if grp.headstock_style == "HARP_25D":
            cos_fan_n = max(0.2, math.cos(to_rad(naklopeninulaku)))
            sin_fan_n = math.sin(to_rad(naklopeninulaku))
            str_xs_nut = []
            str_slopes_local = []
            for st in vsechnystruny:
                str_xs_nut.append((st[0][0] - x_nut_mid) / cos_fan_n)
                vx = st[0][0] - st[1][0]
                vy = st[0][1] - st[1][1]
                lx = vx * cos_fan_n + vy * sin_fan_n
                ly = -vx * sin_fan_n + vy * cos_fan_n
                str_slopes_local.append(lx / max(1e-6, ly))
            if not str_xs_nut:
                str_xs_nut = [0.0]
                str_slopes_local = [0.0]
        else:
            str_xs_nut = [st[0][0] - x_nut_mid for st in vsechnystruny]
            if not str_xs_nut:
                str_xs_nut = [0.0]
            str_slopes_local = [0.0] * len(str_xs_nut)

        if grp.headstock_style == "SCROLL_3D":
            # 3D Konicny kolicnik s uzavrenym dnem a kuzelovymi dirami 1:X (default 1:30)
            hs_w0 = rozteckrkuunulaku
            hs_w1 = max(0.010, grp.headstock_width_end / 1000.0)
            cham_y0 = hs_len * 0.10
            cham_y1 = hs_len * 0.92
            wall_t = max(0.0032, hs_w1 * 0.22)

            # Vnitrni konicka komora (nezasahuje az na dno -> zustava spodni deska kolicniku)
            c_w0 = max(0.004, hs_w0 - 2.0 * wall_t)
            c_w1 = max(0.003, hs_w1 - 2.0 * wall_t)
            c_d0 = hs_thick * 0.72
            c_d1 = hs_thick * 0.52
            c_verts = [
                bm_cut.verts.new((-c_w0 / 2.0, cham_y0, 0.008)),
                bm_cut.verts.new((-c_w1 / 2.0, cham_y1, 0.008)),
                bm_cut.verts.new((c_w1 / 2.0, cham_y1, 0.008)),
                bm_cut.verts.new((c_w0 / 2.0, cham_y0, 0.008)),
                bm_cut.verts.new((-c_w0 / 2.0, cham_y0, -c_d0)),
                bm_cut.verts.new((-c_w1 / 2.0, cham_y1, -c_d1)),
                bm_cut.verts.new((c_w1 / 2.0, cham_y1, -c_d1)),
                bm_cut.verts.new((c_w0 / 2.0, cham_y0, -c_d0)),
            ]
            bm_cut.verts.ensure_lookup_table()
            bm_cut.faces.new([c_verts[0], c_verts[1], c_verts[2], c_verts[3]])
            bm_cut.faces.new([c_verts[7], c_verts[6], c_verts[5], c_verts[4]])
            for k in range(4):
                kn = (k + 1) % 4
                bm_cut.faces.new([c_verts[kn], c_verts[k], c_verts[4 + k], c_verts[4 + kn]])

            # Kuzelove diry pro koliky (1 : peg_taper, stridave zleva a zprava)
            total_pegs = max(1, n_left + n_right)
            taper_inv = (1.0 / grp.peg_taper) if grp.peg_taper > 0.0 else 0.0
            for k in range(total_pegs):
                t_pos = (k + 0.5) / total_pegs
                hy = cham_y0 + (cham_y1 - cham_y0) * (0.12 + 0.78 * t_pos)
                w_local = hs_w0 + (hs_w1 - hs_w0) * (hy / max(1e-6, hs_len))
                d_local = hs_thick + (hs_thick * 0.72 - hs_thick) * (hy / max(1e-6, hs_len))
                span_w = w_local * 1.4
                dr = (span_w * taper_inv) / 2.0
                r_wide = hole_r + dr
                r_narrow = max(0.001, hole_r - dr)
                # Stridani strany vlozeni koliku (sude zleva, liche zprava)
                if k % 2 == 0:
                    r1, r2 = r_narrow, r_wide
                else:
                    r1, r2 = r_wide, r_narrow
                mat_peg = Matrix.Translation((0.0, hy, -d_local * 0.46)) @ Matrix.Rotation(math.pi / 2.0, 4, 'Y')
                bmesh.ops.create_cone(
                    bm_cut, cap_ends=True, cap_tris=False, segments=max(20, vyhlazeni * 6),
                    radius1=r1, radius2=r2, depth=span_w, matrix=mat_peg
                )

        elif grp.headstock_style == "SLOTTED_25D":
            # 2.5D++ Prorezavana hlava (2 podelne drazky + pricne diry pro hridele mechanik)
            slot_len = hs_len * 0.62
            slot_y0 = hs_len * 0.20
            slot_y1 = slot_y0 + slot_len
            slot_w = max(0.010, min(rozteckrkuunulaku * 0.28, 0.015))
            slot_offset_x = max(slot_w * 0.85, rozteckrkuunulaku * 0.24)

            for side_sign in (-1.0, 1.0):
                ang_s = ang_l if side_sign < 0 else ang_r
                mat_slot = Matrix.Translation((side_sign * (slot_offset_x + math.sin(ang_s) * slot_len * 0.3), (slot_y0 + slot_y1) / 2.0, -hs_thick / 2.0))
                mat_slot = mat_slot @ Matrix.Rotation(-side_sign * ang_s, 4, 'Z')
                bmesh.ops.create_cube(bm_cut, size=1.0, matrix=mat_slot @ Matrix.Diagonal((slot_w, slot_len, hs_thick * 2.5, 1.0)))

            max_side = max(n_left, n_right, 1)
            for k in range(max_side):
                t_pos = (k + 0.5) / max_side
                hy = slot_y0 + t_pos * slot_len
                mat_shaft = Matrix.Translation((0.0, hy, -hs_thick / 2.0)) @ Matrix.Rotation(math.pi / 2.0, 4, 'Y')
                bmesh.ops.create_cone(
                    bm_cut, cap_ends=True, cap_tris=False, segments=max(16, vyhlazeni * 6),
                    radius1=hole_r, radius2=hole_r, depth=hs_w * 1.5, matrix=mat_shaft
                )
        else:
            # 2.5D / 2.5D+ Diry orientovane primo podle strun na orechu
            # Leva rada (od nejtlustsi basove struny [0] smerem ke stredu)
            y_start = hs_len * 0.18
            y_end = hs_len * 0.86

            if n_left > 0:
                left_strs = str_xs_nut[:n_left]
                left_slopes = str_slopes_local[:n_left]
                while len(left_strs) < n_left:
                    left_strs.append(left_strs[-1])
                    left_slopes.append(left_slopes[-1])
                for k in range(n_left):
                    t_pos = (k + 0.5) / n_left if n_left > 1 else 0.35
                    hy = y_start + t_pos * (y_end - y_start)
                    # Stred diry sleduje presnou osu struny + polomer hridele, aby struna bezela rovne
                    hx = left_strs[k] + left_slopes[k] * hy - hole_r * 0.95 + math.tan(ang_l) * (hy - y_start) * 0.25
                    mat_h = Matrix.Translation((hx, hy, -hs_thick / 2.0))
                    bmesh.ops.create_cone(
                        bm_cut, cap_ends=True, cap_tris=False, segments=max(16, vyhlazeni * 6),
                        radius1=hole_r, radius2=hole_r, depth=hs_thick * 2.5, matrix=mat_h
                    )

            if n_right > 0:
                right_strs = list(reversed(str_xs_nut[-n_right:]))
                right_slopes = list(reversed(str_slopes_local[-n_right:]))
                while len(right_strs) < n_right:
                    right_strs.append(right_strs[-1])
                    right_slopes.append(right_slopes[-1])
                for k in range(n_right):
                    t_pos = (k + 0.5) / n_right if n_right > 1 else 0.35
                    hy = y_start + t_pos * (y_end - y_start)
                    hx = right_strs[k] + right_slopes[k] * hy + hole_r * 0.95 - math.tan(ang_r) * (hy - y_start) * 0.25
                    mat_h = Matrix.Translation((hx, hy, -hs_thick / 2.0))
                    bmesh.ops.create_cone(
                        bm_cut, cap_ends=True, cap_tris=False, segments=max(16, vyhlazeni * 6),
                        radius1=hole_r, radius2=hole_r, depth=hs_thick * 2.5, matrix=mat_h
                    )

        if len(bm_cut.verts) > 0:
            bmesh.ops.recalc_face_normals(bm_cut, faces=bm_cut.faces)
            cut_mesh = bpy.data.meshes.new(f"_HS_Cut{suffix}")


            bm_cut.to_mesh(cut_mesh)
            bm_cut.free()
            cut_obj = bpy.data.objects.new(f"_HS_Cut{suffix}", cut_mesh)
            col.objects.link(cut_obj)

            mod = hs_obj.modifiers.new(name="TunerHoles", type='BOOLEAN')
            mod.operation = 'DIFFERENCE'
            mod.solver = 'EXACT'
            mod.object = cut_obj

            depsgraph = bpy.context.evaluated_depsgraph_get()
            eval_obj = hs_obj.evaluated_get(depsgraph)
            final_mesh = bpy.data.meshes.new_from_object(eval_obj)
            hs_obj.modifiers.clear()
            old_mesh = hs_obj.data
            hs_obj.data = final_mesh
            bpy.data.meshes.remove(old_mesh)
            bpy.data.objects.remove(cut_obj, do_unlink=True)
            bpy.data.meshes.remove(cut_mesh)
        else:
            bm_cut.free()

        # 3. Vyrezavany 3D snek (Scroll) s ockem (eye_diameter, eye_width) na konci kolicniku
        if grp.headstock_style == "SCROLL_3D":
            sc_r_outer = (grp.scroll_size / 1000.0) / 2.0
            eye_r = (grp.eye_diameter / 1000.0) / 2.0
            eye_w = grp.eye_width / 1000.0
            tip_w = max(0.010, grp.headstock_width_end / 1000.0)
            tip_h = hs_thick * 0.72
            turns = grp.scroll_turns

            yc = hs_len + sc_r_outer * 0.35
            zc = -sc_r_outer

            bm_sc = bmesh.new()
            steps_sp = max(48, int(turns * 32 * vyhlazeni))
            pitch = max(0.001, (sc_r_outer - eye_r) / max(0.5, turns))

            sec_rings = []
            # Prvni rez je mirne zasunuty do pegboxu (hs_len - 0.003), aby nevznikla spara
            sec_rings.append([
                bm_sc.verts.new((-tip_w / 2.0, hs_len - 0.003, 0.0)),
                bm_sc.verts.new((tip_w / 2.0, hs_len - 0.003, 0.0)),
                bm_sc.verts.new((tip_w / 2.0, hs_len - 0.003, -tip_h)),
                bm_sc.verts.new((-tip_w / 2.0, hs_len - 0.003, -tip_h)),
            ])

            for s_i in range(steps_sp + 1):
                t = s_i / float(steps_sp)
                theta = t * turns * 2.0 * math.pi
                r_out = sc_r_outer - pitch * turns * t
                r_in = max(eye_r * 0.8, r_out - pitch * 1.01)

                ny = math.sin(theta)
                nz = math.cos(theta)
                w_cur = tip_w + (eye_w - tip_w) * pow(t, 0.7)

                y_out, z_out = yc + ny * r_out, zc + nz * r_out
                y_in, z_in = yc + ny * r_in, zc + nz * r_in

                sec_rings.append([
                    bm_sc.verts.new((-w_cur / 2.0, y_out, z_out)),
                    bm_sc.verts.new((w_cur / 2.0, y_out, z_out)),
                    bm_sc.verts.new((w_cur / 2.0, y_in, z_in)),
                    bm_sc.verts.new((-w_cur / 2.0, y_in, z_in)),
                ])

            bm_sc.verts.ensure_lookup_table()
            # Spravna orientace normal ven (proti smeru hodinovych rucicek pri pohledu zvenku)
            for idx_r in range(len(sec_rings) - 1):
                rA = sec_rings[idx_r]
                rB = sec_rings[idx_r + 1]
                for k in range(4):
                    kn = (k + 1) % 4
                    bm_sc.faces.new([rA[kn], rA[k], rB[k], rB[kn]])
            bm_sc.faces.new(sec_rings[0])
            bm_sc.faces.new(list(reversed(sec_rings[-1])))
            bmesh.ops.recalc_face_normals(bm_sc, faces=bm_sc.faces)

            # 3a. Vytvoreni samostatneho objektu spiraly (bez Booleanu)
            sc_mesh = bpy.data.meshes.new(f"Scroll{suffix}")
            bm_sc.to_mesh(sc_mesh)
            bm_sc.free()
            sc_obj = bpy.data.objects.new(f"Scroll{suffix}", sc_mesh)
            col.objects.link(sc_obj)

            # 3b. Vytvoreni samostatneho objektu stredoveho ocka (bez Booleanu)
            bm_eye = bmesh.new()
            mat_eye = Matrix.Translation((0.0, yc, zc)) @ Matrix.Rotation(math.pi / 2.0, 4, 'Y')
            bmesh.ops.create_cone(
                bm_eye, cap_ends=True, cap_tris=False, segments=max(24, vyhlazeni * 8),
                radius1=eye_r, radius2=eye_r, depth=eye_w, matrix=mat_eye
            )
            eye_mesh = bpy.data.meshes.new(f"Scroll_Eye{suffix}")
            bm_eye.to_mesh(eye_mesh)
            bm_eye.free()
            eye_obj = bpy.data.objects.new(f"Scroll_Eye{suffix}", eye_mesh)
            col.objects.link(eye_obj)




        # Umisteni a sklopeni hlavy presne za orech
        y_nut_mid = (zakladkrku[0][0][1] + zakladkrku[-1][0][1]) / 2.0
        z_top_nut = -hloubkahmatniku

        if grp.headstock_style == "HARP_25D":
            step_z = grp.headstock_step_down / 1000.0
            fan_nut_rad = to_rad(naklopeninulaku)
            nut_rot_z = Matrix.Rotation(fan_nut_rad, 4, 'Z')
            hs_mat = Matrix.Translation((x_nut_mid, y_nut_mid, z_top_nut - step_z)) @ nut_rot_z @ Matrix.Translation((0.0, tloustkanultaku, 0.0))
        elif grp.headstock_style == "FLAT_25D":
            step_z = grp.headstock_step_down / 1000.0
            hs_mat = Matrix.Translation((x_nut_mid, y_nut_mid + tloustkanultaku, z_top_nut - step_z))
        else:
            tilt_rad = to_rad(grp.headstock_angle)
            hs_mat = Matrix.Translation((x_nut_mid, y_nut_mid + tloustkanultaku, z_top_nut)) @ Matrix.Rotation(-tilt_rad, 4, 'X')

        hs_parts = [hs_obj]
        if grp.headstock_style == "SCROLL_3D":
            hs_parts.extend([sc_obj, eye_obj])

        for part in hs_parts:
            for v in part.data.vertices:
                v.co = hs_mat @ v.co
            part.data.update()
            created_objs.append(part)


    # Aplikace posunu (offset_x, offset_y) a natoceni (rotate_z) pro tuto vetev
    rot_mat = Matrix.Rotation(to_rad(grp.rotate_z), 4, 'Z')
    shift = Vector((grp.offset_x / 1000.0, grp.offset_y / 1000.0, 0.0))
    for obj in created_objs:
        for v in obj.data.vertices:
            v.co = (rot_mat @ v.co) + shift
        obj.data.update()
    return created_objs

class LUTHIER_OT_GenerateNeck(Operator):
    bl_idname = "luthier.generate_neck"
    bl_label = "Generate Instrument"
    bl_options = {'REGISTER', 'UNDO'}

    def execute(self, context):
        props = context.scene.luthier_props
        if len(props.groups) == 0:
            load_preset_into_settings(props, props.preset)

        col_name = "Luthier_Build"
        if col_name not in bpy.data.collections:
            col = bpy.data.collections.new(col_name)
            context.scene.collection.children.link(col)
        else:
            col = bpy.data.collections[col_name]
            if props.replace_previous:
                for obj in list(col.objects):
                    bpy.data.objects.remove(obj, do_unlink=True)

        all_objs = []
        for idx, grp in enumerate(props.groups):
            try:
                all_objs.extend(generate_single_group(col, grp, idx, props.resolution))
            except Exception as e:
                self.report({'ERROR'}, f"Error in group '{grp.name}': {e}")
                return {'CANCELLED'}

        if props.left_handed:
            for obj in all_objs:
                for v in obj.data.vertices:
                    v.co.x = -v.co.x
                for poly in obj.data.polygons:
                    poly.flip()
                obj.data.update()

        if props.scale_to_mm:
            for obj in all_objs:
                for v in obj.data.vertices:
                    v.co *= 1000.0
                obj.data.update()

        self.report({'INFO'}, f"Generated {len(props.groups)} string group(s).")
        return {'FINISHED'}

class LUTHIER_UL_GroupList(UIList):
    def draw_item(self, context, layout, data, item, icon, active_data, active_propname):
        row = layout.row(align=True)
        row.prop(item, "name", text="", emboss=False, icon='SOUND')
        row.prop(item, "has_neck", text="", icon='MESH_CAPSULE')
        row.prop(item, "has_fretboard", text="", icon='GRID')
        row.prop(item, "has_frets", text="", icon='LINENUMBERS_ON')
        row.prop(item, "has_headstock", text="", icon='MOD_SOLIDIFY')

class LUTHIER_PT_MainPanel(Panel):
    bl_label = "Luthier Parametric"
    bl_idname = "LUTHIER_PT_main_panel"
    bl_space_type = 'VIEW_3D'
    bl_region_type = 'UI'
    bl_category = 'Luthier'

    def draw(self, context):
        layout = self.layout
        props = context.scene.luthier_props

        row = layout.row(align=True)
        row.prop(props, "preset", text="")
        row.operator("luthier.add_preset", text="", icon='ADD')
        row.operator("luthier.remove_preset", text="", icon='REMOVE')

        row = layout.row(align=True)
        row.scale_y = 1.4
        row.operator("luthier.generate_neck", icon='MESH_GRID')

        col = layout.column(align=True)
        col.prop(props, "replace_previous")
        col.prop(props, "left_handed")
        col.prop(props, "scale_to_mm")
        col.prop(props, "resolution")

        box = layout.box()
        box.label(text="String Groups / Necks", icon='OUTLINER')
        row = box.row()
        row.template_list("LUTHIER_UL_GroupList", "", props, "groups", props, "active_group_index", rows=2)
        col_btn = row.column(align=True)
        col_btn.operator("luthier.add_string_group", icon='ADD', text="")
        col_btn.operator("luthier.remove_string_group", icon='REMOVE', text="")


class LUTHIER_PT_GroupPartsPanel(Panel):
    bl_label = "Group Parts & Placement"
    bl_idname = "LUTHIER_PT_group_parts_panel"
    bl_space_type = 'VIEW_3D'
    bl_region_type = 'UI'
    bl_category = 'Luthier'
    bl_parent_id = "LUTHIER_PT_main_panel"

    def draw(self, context):
        props = context.scene.luthier_props
        if len(props.groups) == 0:
            return
        idx = max(0, min(props.active_group_index, len(props.groups) - 1))
        grp = props.groups[idx]
        layout = self.layout
        row = layout.row(align=True)
        row.prop(grp, "has_neck", text="Neck", toggle=True)
        row.prop(grp, "has_fretboard", text="Fretboard", toggle=True)
        row.prop(grp, "has_frets", text="3D Frets", toggle=True)
        row.prop(grp, "has_headstock", text="Headstock", toggle=True)
        layout.prop(grp, "offset_x")
        layout.prop(grp, "offset_y")
        layout.prop(grp, "rotate_z")

class LUTHIER_PT_StringsPanel(Panel):
    bl_label = "Strings, Scale & Tuning"
    bl_idname = "LUTHIER_PT_strings_panel"
    bl_space_type = 'VIEW_3D'
    bl_region_type = 'UI'
    bl_category = 'Luthier'
    bl_parent_id = "LUTHIER_PT_main_panel"

    def draw(self, context):
        props = context.scene.luthier_props
        if len(props.groups) == 0:
            return
        idx = max(0, min(props.active_group_index, len(props.groups) - 1))
        grp = props.groups[idx]
        layout = self.layout
        layout.prop(grp, "string_gauges")
        layout.prop(grp, "temperament")
        if grp.temperament == "EQUAL":
            layout.prop(grp, "tones_per_octave")
        layout.prop(grp, "root_key")
        layout.prop(grp, "string_tuning")
        layout.prop(grp, "scale_length")
        layout.prop(grp, "course_spacing_nut")
        layout.prop(grp, "course_spacing_bridge")

class LUTHIER_PT_FretboardPanel(Panel):
    bl_label = "Fretboard, Frets & Romberg"
    bl_idname = "LUTHIER_PT_fretboard_panel"
    bl_space_type = 'VIEW_3D'
    bl_region_type = 'UI'
    bl_category = 'Luthier'
    bl_parent_id = "LUTHIER_PT_main_panel"
    bl_options = {'DEFAULT_CLOSED'}

    def draw(self, context):
        props = context.scene.luthier_props
        if len(props.groups) == 0:
            return
        idx = max(0, min(props.active_group_index, len(props.groups) - 1))
        grp = props.groups[idx]
        layout = self.layout
        layout.prop(grp, "fret_count")
        layout.prop(grp, "fret_width")
        layout.prop(grp, "fret_crown_height")
        layout.prop(grp, "fret_tang_width")
        layout.prop(grp, "fret_tang_depth")
        layout.prop(grp, "string_spread_nut")
        layout.prop(grp, "string_spread_bridge")
        layout.prop(grp, "neck_width_nut")
        layout.prop(grp, "neck_width_bridge")
        layout.prop(grp, "radius_ratio_nut")
        layout.prop(grp, "radius_ratio_bridge")
        layout.prop(grp, "romberg_bevel")
        layout.prop(grp, "fan_angle_nut")
        layout.prop(grp, "fan_angle_bridge")

class LUTHIER_PT_ActionPanel(Panel):
    bl_label = "Action, Bridge & Scalloping"
    bl_idname = "LUTHIER_PT_action_panel"
    bl_space_type = 'VIEW_3D'
    bl_region_type = 'UI'
    bl_category = 'Luthier'
    bl_parent_id = "LUTHIER_PT_main_panel"
    bl_options = {'DEFAULT_CLOSED'}

    def draw(self, context):
        props = context.scene.luthier_props
        if len(props.groups) == 0:
            return
        idx = max(0, min(props.active_group_index, len(props.groups) - 1))
        grp = props.groups[idx]
        layout = self.layout
        layout.prop(grp, "action_bass")
        layout.prop(grp, "action_treble")
        layout.prop(grp, "bridge_height_bass")
        layout.prop(grp, "bridge_height_treble")
        layout.prop(grp, "scallop_style")
        layout.prop(grp, "scallop_nut")
        layout.prop(grp, "scallop_bridge")
        layout.prop(grp, "fretboard_depth")

        box = layout.box()
        row_hdr = box.row(align=True)
        row_hdr.label(text="Bridge Intonation Compensation (mm)", icon='DRIVER_DISTANCE')
        row_hdr.operator("luthier.reset_compensation", text="", icon='LOOP_BACK')

        n_comps = len(grp.string_comps)
        if n_comps == 0:
            box.operator("luthier.reset_compensation", text="Initialize String Sliders", icon='FILE_REFRESH')

        elif n_comps <= 12:
            row_eq = box.row(align=True)
            for item in grp.string_comps:
                col_s = row_eq.column(align=True)
                col_s.alignment = 'CENTER'
                col_s.label(text=item.label)
                col_s.prop(item, "value", text="", slider=True)
        else:
            row_eq = box.row(align=True)
            col_b = row_eq.column(align=True)
            col_b.label(text=f"Bass ({grp.string_comps[0].label})")
            col_b.prop(grp.string_comps[0], "value", text="", slider=True)
            col_t = row_eq.column(align=True)
            col_t.label(text=f"Treble ({grp.string_comps[-1].label})")
            col_t.prop(grp.string_comps[-1], "value", text="", slider=True)

class LUTHIER_PT_NeckBonePanel(Panel):
    bl_label = "Neck Profile & Bone"
    bl_idname = "LUTHIER_PT_neck_bone_panel"
    bl_space_type = 'VIEW_3D'
    bl_region_type = 'UI'
    bl_category = 'Luthier'
    bl_parent_id = "LUTHIER_PT_main_panel"
    bl_options = {'DEFAULT_CLOSED'}

    def draw(self, context):
        props = context.scene.luthier_props
        if len(props.groups) == 0:
            return
        idx = max(0, min(props.active_group_index, len(props.groups) - 1))
        grp = props.groups[idx]
        layout = self.layout
        layout.prop(grp, "neck_depth_nut")
        layout.prop(grp, "neck_depth_bridge")
        layout.prop(grp, "neck_asym_nut")
        layout.prop(grp, "neck_asym_bridge")
        layout.prop(grp, "nut_thickness")
        layout.prop(grp, "bridge_thickness")
        box = layout.box()
        box.label(text="Neck Heel", icon='MOD_BEVEL')
        box.prop(grp, "heel_style")
        if grp.heel_style != "NONE":
            box.prop(grp, "heel_start_fret")
            box.prop(grp, "heel_depth")
            if grp.heel_style == "SPANISH":
                box.prop(grp, "heel_bottom_shape")
                box.prop(grp, "heel_cap_width")
                box.prop(grp, "heel_cap_length")
                box.prop(grp, "heel_hyperbolicity")
class LUTHIER_PT_HeadstockPanel(Panel):
    bl_label = "Headstock & Tuners"
    bl_idname = "LUTHIER_PT_headstock_panel"
    bl_space_type = 'VIEW_3D'
    bl_region_type = 'UI'
    bl_category = 'Luthier'
    bl_parent_id = "LUTHIER_PT_main_panel"
    bl_options = {'DEFAULT_CLOSED'}

    def draw(self, context):
        props = context.scene.luthier_props
        if len(props.groups) == 0:
            return
        idx = max(0, min(props.active_group_index, len(props.groups) - 1))
        grp = props.groups[idx]
        layout = self.layout
        layout.prop(grp, "has_headstock")
        if grp.has_headstock:
            layout.prop(grp, "headstock_style")
            layout.prop(grp, "tuner_layout")
            layout.prop(grp, "headstock_length")
            layout.prop(grp, "headstock_width_end")
            layout.prop(grp, "headstock_thickness")
            if grp.headstock_style in ("FLAT_25D", "HARP_25D"):
                layout.prop(grp, "headstock_step_down")
            else:
                layout.prop(grp, "headstock_angle")
            layout.prop(grp, "tuner_angle_left")
            layout.prop(grp, "tuner_angle_right")
            layout.prop(grp, "tuner_hole_dia")
            if grp.headstock_style == "SCROLL_3D":
                layout.prop(grp, "peg_taper")
                layout.prop(grp, "scroll_turns")
                layout.prop(grp, "scroll_size")
                layout.prop(grp, "eye_diameter")
                layout.prop(grp, "eye_width")


def _sync_f9_from_preset(self, context):
    data = get_all_presets().get(self.preset)
    if not data or not data.get("groups"):
        return
    groups = data["groups"]
    self.use_preset_multi_groups = len(groups) > 1
    g = groups[0]
    for k in GROUP_KEYS:
        if k != "name" and k in g and hasattr(self, k):
            setattr(self, k, g[k])
    _sync_comp_sliders(self)



class LUTHIER_OT_AddMeshInstrument(Operator):
    bl_idname = "mesh.luthier_add_instrument"
    bl_label = "String Instrument Neck (Luthier)"
    bl_description = "Add and live-edit a parametric string instrument neck"
    bl_options = {'REGISTER', 'UNDO'}

    preset: EnumProperty(name="Preset", items=preset_enum_items, update=_sync_f9_from_preset)
    use_preset_multi_groups: BoolProperty(name="Use All Preset Groups (e.g. Banjo/Theorbo)", default=False)

    left_handed: BoolProperty(name="Left-Handed", default=False)
    scale_to_mm: BoolProperty(name="Scale to mm (1000x)", default=True)
    resolution: IntProperty(name="Smoothness", default=3, min=1, max=12)
    
    def invoke(self, context, event):
        _sync_f9_from_preset(self, context)
        return self.execute(context)


    # Zive parametry aktivni vetve pro F9 panel
    has_neck: BoolProperty(name="Neck", default=True)
    has_fretboard: BoolProperty(name="Fretboard", default=True)
    has_frets: BoolProperty(name="3D Frets", default=True)
    has_headstock: BoolProperty(name="Headstock", default=False)

    headstock_style: EnumProperty(
        name="Headstock Style",
        items=[
            ("FLAT_25D", "2.5D Flat / Step-Down (Fender)", "Flat headstock parallel to neck with optional step-down"),
            ("ANGLED_25D", "2.5D+ Angled Solid (Gibson)", "Tilted solid headstock with tuner holes"),
            ("SLOTTED_25D", "2.5D++ Slotted (Classical)", "Tilted headstock with two longitudinal tuner slots"),
            ("SCROLL_3D", "3D Pegbox & Scroll (Violin)", "Tapered pegbox with 1:X tapered peg holes and carved 3D scroll"),
            ("HARP_25D", "2.5D Harp / Zither Pinblock", "Angled pinblock following fanned string trajectories"),
        ],
        default="ANGLED_25D",
    )
    tuner_layout: StringProperty(name="Tuner Layout [L, R]", default="[3, 3]")
    headstock_length: FloatProperty(name="Headstock Length (mm)", default=175.0, min=40.0, max=400.0)
    headstock_width_end: FloatProperty(name="Tip Width (mm)", default=76.0, min=10.0, max=250.0)
    headstock_thickness: FloatProperty(name="Thickness (mm)", default=15.0, min=4.0, max=35.0)
    headstock_angle: FloatProperty(name="Tilt Angle (deg)", default=14.0, min=0.0, max=35.0)
    headstock_step_down: FloatProperty(name="Step-Down (mm)", default=7.0, min=0.0, max=25.0)
    tuner_angle_left: FloatProperty(name="Left Row Angle (deg)", default=3.0, min=-25.0, max=25.0)
    tuner_angle_right: FloatProperty(name="Right Row Angle (deg)", default=3.0, min=-25.0, max=25.0)
    tuner_hole_dia: FloatProperty(name="Tuner Hole Dia (mm)", default=10.0, min=4.0, max=22.0)
    peg_taper: FloatProperty(name="Peg Taper (1:X)", default=30.0, min=0.0, max=100.0)
    scroll_turns: FloatProperty(name="Scroll Turns", default=1.75, min=0.5, max=3.5)
    scroll_size: FloatProperty(name="Scroll Diameter (mm)", default=38.0, min=15.0, max=120.0)
    eye_diameter: FloatProperty(name="Eye Diameter (mm)", default=11.0, min=3.0, max=40.0)
    eye_width: FloatProperty(name="Eye Width (mm)", default=24.0, min=6.0, max=90.0)

    temperament: EnumProperty(
        name="Temperament",
        items=[
            ("EQUAL", "12-TET / EDO", ""), ("PYTHAGOREAN", "Pythagorean", ""),
            ("JUST", "Just Intonation", ""), ("MEANTONE", "Meantone", ""),
            ("WERCKMEISTER", "Werckmeister III", ""), ("VALLOTTI", "Vallotti", ""),
        ],
        default="EQUAL",
    )
    tones_per_octave: IntProperty(name="Tones/Octave", default=12, min=5, max=72)
    root_key: EnumProperty(
        name="Key",
        items=[
            ("C", "C", ""), ("C#", "C#", ""), ("D", "D", ""), ("EB", "Eb", ""),
            ("E", "E", ""), ("F", "F", ""), ("F#", "F#", ""), ("G", "G", ""),
            ("AB", "Ab", ""), ("A", "A", ""), ("BB", "Bb", ""), ("B", "B", ""),
        ],
        default="E",
    )
    string_tuning: StringProperty(
        name="Tuning", default="E, B, G, D, A, E",
        update=lambda self, ctx: _sync_comp_sliders(self)
    )
    string_gauges: StringProperty(
        name="Gauges", default="[[10,10],[14,14],[23,8],[30,12],[39,18],[47,27]]",
        update=lambda self, ctx: _sync_comp_sliders(self)
    )
    string_comps: CollectionProperty(type=LUTHIER_PG_StringComp)

    course_spacing_nut: FloatProperty(name="Course Nut (mm)", default=2.3, min=0.5, max=10.0)
    course_spacing_bridge: FloatProperty(name="Course Bridge (mm)", default=2.8, min=0.5, max=10.0)

    scale_length: FloatProperty(name="Scale (mm)", default=648.0, min=50.0, max=1800.0)
    fret_count: IntProperty(name="Frets", default=20, min=1, max=36)
    fret_width: FloatProperty(name="Crown Width (mm)", default=2.2, min=0.0, max=5.0)
    fret_crown_height: FloatProperty(name="Crown Height (mm)", default=1.2, min=0.2, max=4.0)
    fret_tang_width: FloatProperty(name="Tang Width (mm)", default=0.55, min=0.1, max=2.0)
    fret_tang_depth: FloatProperty(name="Tang Depth (mm)", default=1.6, min=0.2, max=4.0)

    string_spread_nut: FloatProperty(name="Spread Nut (mm)", default=41.0, min=0.0, max=1000.0)
    string_spread_bridge: FloatProperty(name="Spread Bridge (mm)", default=56.0, min=0.0, max=1000.0)
    neck_width_nut: FloatProperty(name="Width Nut (mm)", default=48.0, min=4.0, max=1000.0)
    neck_width_bridge: FloatProperty(name="Width Bridge (mm)", default=61.0, min=4.0, max=1000.0)

    radius_ratio_nut: FloatProperty(name="Radius Nut", default=0.065, min=0.0, max=0.8, precision=3)
    radius_ratio_bridge: FloatProperty(name="Radius Bridge", default=0.055, min=0.0, max=0.8, precision=3)
    romberg_bevel: FloatProperty(name="Romberg Bevel (mm)", default=0.0, min=0.0, max=10.0)
    fan_angle_nut: FloatProperty(name="Fan Nut (deg)", default=0.0, min=-30.0, max=30.0)
    fan_angle_bridge: FloatProperty(name="Fan Bridge (deg)", default=3.0, min=-30.0, max=30.0)

    action_bass: FloatProperty(name="Action Bass (mm)", default=2.5, min=0.2, max=20.0)
    action_treble: FloatProperty(name="Action Treble (mm)", default=2.0, min=0.2, max=20.0)
    bridge_height_bass: FloatProperty(name="Bridge Extra Bass (mm)", default=0.0, min=-5.0, max=30.0)
    bridge_height_treble: FloatProperty(name="Bridge Extra Treble (mm)", default=0.0, min=-5.0, max=30.0)

    fretboard_depth: FloatProperty(name="Fretboard Depth (mm)", default=6.0, min=1.0, max=25.0)
    scallop_style: EnumProperty(
        name="Scallop",
        items=[("NONE", "None", ""), ("CLASSIC", "Classic", ""), ("STAGGERED", "Staggered", "")],
        default="NONE",
    )
    scallop_nut: FloatProperty(name="Scallop Nut (mm)", default=0.0, min=0.0, max=5.0)
    scallop_bridge: FloatProperty(name="Scallop Bridge (mm)", default=0.0, min=0.0, max=5.0)

    neck_depth_nut: FloatProperty(name="Neck Depth Nut (mm)", default=15.5, min=4.0, max=50.0)
    neck_depth_bridge: FloatProperty(name="Neck Depth Bridge (mm)", default=18.0, min=4.0, max=50.0)
    neck_asym_nut: FloatProperty(name="Asym Nut", default=0.45, min=0.1, max=0.9)
    neck_asym_bridge: FloatProperty(name="Asym Bridge", default=0.55, min=0.1, max=0.9)
    nut_thickness: FloatProperty(name="Nut Thick (mm)", default=4.5, min=1.0, max=20.0)
    bridge_thickness: FloatProperty(name="Bridge Thick (mm)", default=5.0, min=1.0, max=25.0)


    heel_style: EnumProperty(
        name="Heel Style",
        items=[
            ("NONE", "None (Set-Neck / Flush)", "Ends flush with fretboard end"),
            ("SPANISH", "Spanish Heel", "Classic tapered heel rising to body depth"),
            ("BOLT_ON", "Bolt-On Heel", "Flattened block for body neck pocket"),
            ("NECK_THROUGH", "Neck-Through Body", "Continuous central beam extending past bridge"),
        ],
        default="NONE",
    )
    heel_bottom_shape: EnumProperty(
        name="Heel Cap Shape",
        items=[
            ("ELLIPSE", "Ellipse (Smooth)", "Classic rounded elliptical cap"),
            ("PARABOLA", "Parabola", "Tapered parabolic arch"),
            ("GOTHIC", "Gothic Arch (Pointed)", "Pointed arch with central spine"),
        ],
        default="ELLIPSE",
    )
    heel_start_fret: IntProperty(name="Heel Start Fret", default=12, min=5, max=24)
    heel_depth: FloatProperty(name="Heel Depth (mm)", default=85.0, min=15.0, max=150.0)
    heel_cap_width: FloatProperty(name="Heel Cap Width (mm)", default=28.0, min=6.0, max=100.0)
    heel_hyperbolicity: FloatProperty(name="Heel Hyperbolicity", default=2.2, min=0.5, max=6.0)
    heel_cap_length: FloatProperty(name="Heel Cap Length (mm)", default=32.0, min=8.0, max=80.0)


    def draw(self, context):
        layout = self.layout
        layout.prop(self, "preset")
        layout.prop(self, "use_preset_multi_groups")
        row = layout.row(align=True)
        row.prop(self, "left_handed")
        row.prop(self, "scale_to_mm")
        layout.prop(self, "resolution")



        if True:
            row = layout.row(align=True)
            row.prop(self, "has_neck", toggle=True)
            row.prop(self, "has_fretboard", toggle=True)
            row.prop(self, "has_frets", toggle=True)
            row.prop(self, "has_headstock", toggle=True)

            if self.has_headstock:
                box = layout.box()
                box.label(text="Headstock & Tuners")
                box.prop(self, "headstock_style")
                box.prop(self, "tuner_layout")
                box.prop(self, "headstock_length")
                box.prop(self, "headstock_width_end")
                box.prop(self, "headstock_thickness")
                if self.headstock_style in ("FLAT_25D", "HARP_25D"):
                    box.prop(self, "headstock_step_down")
                else:
                    box.prop(self, "headstock_angle")
                box.prop(self, "tuner_angle_left")
                box.prop(self, "tuner_angle_right")
                box.prop(self, "tuner_hole_dia")
                if self.headstock_style == "SCROLL_3D":
                    box.prop(self, "peg_taper")
                    box.prop(self, "scroll_turns")
                    box.prop(self, "scroll_size")
                    box.prop(self, "eye_diameter")
                    box.prop(self, "eye_width")

            box = layout.box()
            box.label(text="Strings & Tuning")
            box.prop(self, "string_gauges")
            box.prop(self, "temperament")
            if self.temperament == "EQUAL":
                box.prop(self, "tones_per_octave")
            box.prop(self, "root_key")
            box.prop(self, "string_tuning")
            box.prop(self, "scale_length")
            box.prop(self, "course_spacing_nut")
            box.prop(self, "course_spacing_bridge")

            box = layout.box()
            box.label(text="Fretboard & Frets")
            box.prop(self, "fret_count")
            box.prop(self, "fret_width")
            box.prop(self, "fret_crown_height")
            box.prop(self, "fret_tang_width")
            box.prop(self, "fret_tang_depth")
            box.prop(self, "string_spread_nut")
            box.prop(self, "string_spread_bridge")
            box.prop(self, "neck_width_nut")
            box.prop(self, "neck_width_bridge")
            box.prop(self, "radius_ratio_nut")
            box.prop(self, "radius_ratio_bridge")
            box.prop(self, "romberg_bevel")
            box.prop(self, "fan_angle_nut")
            box.prop(self, "fan_angle_bridge")

            box = layout.box()
            box.label(text="Action & Scalloping")
            box.prop(self, "action_bass")
            box.prop(self, "action_treble")
            box.prop(self, "bridge_height_bass")
            box.prop(self, "bridge_height_treble")
            box.prop(self, "scallop_style")
            box.prop(self, "scallop_nut")
            box.prop(self, "scallop_bridge")
            box.prop(self, "fretboard_depth")
            if len(self.string_comps) == 0:
                _sync_comp_sliders(self)
            if 0 < len(self.string_comps) <= 12:
                row_eq = box.row(align=True)
                for item in self.string_comps:
                    col_s = row_eq.column(align=True)
                    col_s.alignment = 'CENTER'
                    col_s.label(text=item.label)
                    col_s.prop(item, "value", text="", slider=True)


            box = layout.box()
            box.label(text="Neck Profile & Bone")
            box.prop(self, "neck_depth_nut")
            box.prop(self, "neck_depth_bridge")
            box.prop(self, "neck_asym_nut")
            box.prop(self, "neck_asym_bridge")
            box.prop(self, "nut_thickness")
            box.prop(self, "bridge_thickness")
            box.separator()
            box.prop(self, "heel_style")
            if self.heel_style != "NONE":
                box.prop(self, "heel_start_fret")
                box.prop(self, "heel_depth")
                if self.heel_style == "SPANISH":
                    box.prop(self, "heel_bottom_shape")
                    box.prop(self, "heel_cap_width")
                    box.prop(self, "heel_cap_length")
                    box.prop(self, "heel_hyperbolicity")


    def execute(self, context):
        props = context.scene.luthier_props
        props.left_handed = self.left_handed
        props.scale_to_mm = self.scale_to_mm
        props.resolution = self.resolution

        if self.use_preset_multi_groups:
            load_preset_into_settings(props, self.preset)
            if len(props.groups) > 0:
                grp = props.groups[0]
                for k in GROUP_KEYS:
                    if k != "name" and hasattr(self, k) and hasattr(grp, k):
                        setattr(grp, k, getattr(self, k))
        else:
            props.groups.clear()
            grp = props.groups.add()
            grp.name = self.preset
            for k in GROUP_KEYS:
                if hasattr(self, k) and hasattr(grp, k):
                    setattr(grp, k, getattr(self, k))
            props.active_group_index = 0

        if len(self.string_comps) == 0:
            _sync_comp_sliders(self)
        if len(props.groups) > 0:
            target_grp = props.groups[0]
            _sync_comp_sliders(target_grp)
            for idx_c, item in enumerate(self.string_comps):
                if idx_c < len(target_grp.string_comps):
                    target_grp.string_comps[idx_c].value = item.value
                    target_grp.string_comps[idx_c].delta = item.delta


        return bpy.ops.luthier.generate_neck()



def menu_func_add(self, context):
    self.layout.operator("mesh.luthier_add_instrument", text="String Instrument Neck (Luthier)", icon='MESH_GRID')

classes = (
    LUTHIER_PG_StringComp,
    LUTHIER_OT_ResetCompensation,
    LUTHIER_PG_StringGroup,
    LUTHIER_PG_Settings,
    LUTHIER_OT_AddStringGroup,
    LUTHIER_OT_RemoveStringGroup,
    LUTHIER_OT_AddPreset,
    LUTHIER_OT_RemovePreset,
    LUTHIER_OT_GenerateNeck,
    LUTHIER_OT_AddMeshInstrument,
    LUTHIER_UL_GroupList,
    LUTHIER_PT_MainPanel,
    LUTHIER_PT_GroupPartsPanel,
    LUTHIER_PT_StringsPanel,
    LUTHIER_PT_FretboardPanel,
    LUTHIER_PT_ActionPanel,
    LUTHIER_PT_NeckBonePanel,
    LUTHIER_PT_HeadstockPanel,
)

def _init_default_preset():
    if hasattr(bpy.context, "scene") and hasattr(bpy.context.scene, "luthier_props"):
        props = bpy.context.scene.luthier_props
        if len(props.groups) == 0:
            load_preset_into_settings(props, props.preset)
    return None

def register():
    for cls in classes:
        bpy.utils.register_class(cls)
    bpy.types.Scene.luthier_props = PointerProperty(type=LUTHIER_PG_Settings)
    bpy.types.VIEW3D_MT_mesh_add.append(menu_func_add)
    bpy.app.timers.register(_init_default_preset, first_interval=0.1)

def unregister():
    bpy.types.VIEW3D_MT_mesh_add.remove(menu_func_add)
    for cls in reversed(classes):
        bpy.utils.unregister_class(cls)
    del bpy.types.Scene.luthier_props

if __name__ == "__main__":
    register()
