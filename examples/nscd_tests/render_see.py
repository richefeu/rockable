#!/usr/bin/env python3
"""
Renders conf files with the 'see' application of Rockable (batch mode: see -s FILE -f CONF), crops the images,
and assembles them side by side.

Usage:
    python3 render_see.py /path/to/see RUN_DIR OUTPUT.png conf0 conf5 conf20 ...
          [--eye=x,y,z] [--center=x,y,z] [--size=1000] [--alpha_walls=0.12] [--normal_forces] [--labels=a,b,c] [--nofit]
          [--wall_top=Y] [--vertical] [--velocity=VMAX] [--colorbar]

The camera looks from center + eye towards center (the distance is then adjusted to fit the scene, except
with --nofit);
see.json is written in a temporary copy of RUN_DIR. Requires Pillow.
--wall_top=Y (rendering only, for the boxes of gen_deposit.py and the channel of column_collapse/column.py): the
vertical walls (WallX, WallZ, WallYZ, WallXY) are drawn from the floor up to the height Y instead of their actual
height (which has no effect on the simulation); a wall moved far away (removed gate) is left unchanged.
"""
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

from PIL import Image, ImageChops, ImageDraw, ImageFont


# MATLAB_JET color table of toofus (ColorTable.hpp), sampled every 1/16 (used by see for the velocities)
JET = [(0, 0, 143), (0, 0, 207), (0, 16, 255), (0, 81, 255), (0, 145, 255), (0, 209, 255), (18, 255, 244),
       (83, 255, 179), (147, 255, 115), (211, 255, 51), (255, 242, 0), (255, 185, 0), (255, 121, 0), (255, 57, 0),
       (248, 0, 0), (183, 0, 0), (119, 0, 0)]


def jet(x):
    x = min(1.0, max(0.0, x)) * (len(JET) - 1)
    k = min(int(x), len(JET) - 2)
    f = x - k
    return tuple(int(round(a + f * (b - a))) for a, b in zip(JET[k], JET[k + 1]))


def add_colorbar(canvas, vmax, font):
    """Vertical color bar of the velocity magnitude, on the right of the image"""
    bar_w, bar_h, margin = 40, min(500, canvas.height - 120), 30
    out = Image.new("RGB", (canvas.width + bar_w + 220, canvas.height), (255, 255, 255))
    out.paste(canvas, (0, 0))
    draw = ImageDraw.Draw(out)
    x0, y0 = canvas.width + margin, (canvas.height - bar_h) // 2
    for k in range(bar_h):
        draw.line([(x0, y0 + bar_h - 1 - k), (x0 + bar_w, y0 + bar_h - 1 - k)], fill=jet(k / (bar_h - 1)))
    draw.rectangle([x0, y0, x0 + bar_w, y0 + bar_h], outline=(0, 0, 0))
    for v in (0.0, 0.5 * vmax, vmax):
        y = y0 + bar_h - (v / vmax) * bar_h
        draw.line([(x0 + bar_w, y), (x0 + bar_w + 10, y)], fill=(0, 0, 0), width=2)
        draw.text((x0 + bar_w + 16, y - 20), f"{v:g}", fill=(0, 0, 0), font=font)
    draw.text((x0 - 10, y0 - 60), "|v| (m/s)", fill=(0, 0, 0), font=font)
    return out


def lower_walls(workdir, conf, wall_top):
    """Rendering only: the vertical walls (centred at half their height) are shortened so that their top is at the
    height wall_top. WallX and WallYZ are vertical along their first axis, WallZ and WallXY along their third one."""
    vertical_axis = {"WallX": 0, "WallYZ": 0, "WallZ": 2, "WallXY": 2}
    lines = open(os.path.join(workdir, "shapes.shp")).read().split("\n")
    out, name, hw = [], None, None
    for l in lines:
        t = l.split()
        if t and t[0] == "name":
            name = t[1]
        if name in vertical_axis and len(t) == 3 and t[0] not in ("obb.e1", "obb.e2", "obb.e3"):
            try:
                v = [float(x) for x in t]
            except ValueError:
                v = None
            if v is not None:
                k = vertical_axis[name]  # coordinate along the height of the wall in the body frame
                if hw is None:
                    hw = abs(v[k])
                v[k] = math.copysign(0.5 * wall_top, v[k]) if abs(abs(v[k]) - hw) < 1e-12 else v[k]
                l = " ".join(repr(x) for x in v)
        if name in vertical_axis and t and t[0] == "obb.extent":
            v = [float(x) for x in t[1:]]
            k = vertical_axis[name]
            v[k] = 0.5 * wall_top + (v[k] - hw)
            l = "obb.extent " + " ".join(repr(x) for x in v)
        out.append(l)
    open(os.path.join(workdir, "shapes.shp"), "w").write("\n".join(out))
    # the walls are centred at half their height
    lines = open(os.path.join(workdir, conf)).read().split("\n")
    for i, l in enumerate(lines):
        t = l.split()
        if t and t[0] in vertical_axis and len(t) > 10 and abs(float(t[5]) - hw) < 1e-9:
            t[5] = repr(0.5 * wall_top)
            lines[i] = " ".join(t)
    open(os.path.join(workdir, conf), "w").write("\n".join(lines))


def render(see, run_dir, conf, workdir, params):
    for f in ("shapes.shp", conf):
        shutil.copy(os.path.join(run_dir, f), workdir)
    if params.get("_wall_top"):
        lower_walls(workdir, conf, params["_wall_top"])
    with open(os.path.join(workdir, "see.json"), "w") as f:
        json.dump(params, f, indent=2)
    tga = os.path.join(workdir, conf + ".tga")
    fit = [] if params.get("_nofit") else ["-f"]
    subprocess.run([see, "-s", tga] + fit + [conf], cwd=workdir, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                   check=True, timeout=120)
    im = Image.open(tga).convert("RGB")
    # remove the text line at the bottom, then crop the white margins
    im = im.crop((0, 0, im.width, im.height - 50))
    bg = Image.new("RGB", im.size, (255, 255, 255))
    bbox = ImageChops.difference(im, bg).getbbox()
    if bbox:
        m = 10
        im = im.crop((max(0, bbox[0] - m), max(0, bbox[1] - m), min(im.width, bbox[2] + m),
                      min(im.height, bbox[3] + m)))
    return im


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) < 4:
        print(__doc__)
        sys.exit(1)
    see, run_dir, out = os.path.abspath(args[0]), os.path.abspath(args[1]), os.path.abspath(args[2])
    confs = args[3:]
    opts = {a.split("=")[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    eye = [float(x) for x in opts.get("eye", "1.6,1.0,2.2").split(",")]
    center = [float(x) for x in opts.get("center", "0,0,0").split(",")]
    size = int(opts.get("size", "1000"))
    params = {
        "ParticleColor": [207, 174, 85], "alpha_fixparticles": float(opts.get("alpha_walls", "0.12")),
        "alpha_particles": 1.0,
        "camera": {"center": center, "eye": [c + e for c, e in zip(center, eye)], "up": [0.0, 1.0, 0.0],
                   "view_angle": 45.0, "zfar": 50.0, "znear": 0.01},
        "colorMode": 2 if "velocity" in opts else 0,
        "colorRangeMax": float(opts.get("velocity", 1.0)), "colorRangeMin": 0.0, "enlarged_obb": 0,
        "rescaleColorRange": 0 if "velocity" in opts else 1,
        "show_background": 0, "show_colorBar": 0, "velocityColorTable": 2, "show_driven": 1, "show_forces": 0, "show_interFrames": 0,
        "show_interTypes": 0, "show_keybinds": 0, "show_normal_forces": 1 if "normal_forces" in opts else 0,
        "show_obb": 0, "show_particles": 0 if "normal_forces" in opts and "with_particles" not in opts else 1,
        "show_periodicBox": 0, "show_probe": 0, "show_traj": 0, "show_velocities": 0,
        "window": {"height": size, "width": size}, "_nofit": "nofit" in opts,
        "_wall_top": float(opts["wall_top"]) if "wall_top" in opts else None}
    wd = tempfile.mkdtemp(prefix="render_see_")
    images = [render(see, run_dir, c, wd, params) for c in confs]

    labels = opts["labels"].split(",") if "labels" in opts else None
    try:
        font = ImageFont.truetype("/System/Library/Fonts/Supplemental/Times New Roman.ttf", 40)
    except OSError:
        font = ImageFont.load_default()
    if "vertical" in opts:
        # stacked (same width), with optional labels on the left
        w = max(im.width for im in images)
        images = [im.resize((w, int(im.height * w / im.width))) for im in images]
        lab_w = 220 if labels else 0
        H = sum(im.height for im in images) + 20 * (len(images) - 1)
        canvas = Image.new("RGB", (w + lab_w, H), (255, 255, 255))
        draw = ImageDraw.Draw(canvas)
        y = 0
        for k, im in enumerate(images):
            canvas.paste(im, (lab_w, y))
            if labels:
                draw.text((10, y + im.height / 2 - 20), labels[k], fill=(0, 0, 0), font=font)
            y += im.height + 20
        if "colorbar" in opts and "velocity" in opts:
            canvas = add_colorbar(canvas, float(opts["velocity"]), font)
        canvas.save(out)
        print("written", out, canvas.size)
        return

    # assemble side by side (same height), with optional labels below
    h = max(im.height for im in images)
    images = [im.resize((int(im.width * h / im.height), h)) for im in images]
    lab_h = 60 if labels else 0
    W = sum(im.width for im in images) + 20 * (len(images) - 1)
    canvas = Image.new("RGB", (W, h + lab_h), (255, 255, 255))
    x = 0
    draw = ImageDraw.Draw(canvas)
    try:
        font = ImageFont.truetype("/System/Library/Fonts/Supplemental/Times New Roman.ttf", 40)
    except OSError:
        font = ImageFont.load_default()
    for k, im in enumerate(images):
        canvas.paste(im, (x, 0))
        if labels:
            tw = draw.textlength(labels[k], font=font)
            draw.text((x + (im.width - tw) / 2, h + 8), labels[k], fill=(0, 0, 0), font=font)
        x += im.width + 20
    if "colorbar" in opts and "velocity" in opts:
        canvas = add_colorbar(canvas, float(opts["velocity"]), font)
    canvas.save(out)
    print("written", out, canvas.size)


if __name__ == "__main__":
    main()
