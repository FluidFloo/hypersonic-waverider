# -*- coding: utf-8 -*-
"""
Convert the Mach 5 slow-motion static-pressure MP4 recordings into 16:10 GIFs
for the side-by-side comparison table in README.md.
"""

import subprocess
import sys
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parents[1]
FIG_DIR = ROOT_DIR / "figures"
DEFAULT_SRC = ROOT_DIR.parent / "Waverider_Task2"


def make_gif(mp4_path, gif_path, width=960, height=600):
    vf = (
        f"fps=100/3,crop=1728:1080:72:0,scale={width}:{height}:flags=lanczos,"
        "split[s0][s1];[s0]palettegen=max_colors=256:stats_mode=full[p];"
        "[s1][p]paletteuse=dither=bayer:bayer_scale=4:diff_mode=rectangle"
    )
    subprocess.run(
        [
            "ffmpeg", "-y", "-hide_banner", "-loglevel", "error",
            "-i", str(mp4_path),
            "-vf", vf,
            "-loop", "0",
            str(gif_path),
        ],
        check=True,
    )
    mb = gif_path.stat().st_size / (1024.0 * 1024.0)
    print(f"Saved {gif_path.name} ({mb:.2f} MiB)")


if __name__ == "__main__":
    src_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_SRC
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    pairs = [
        ("ANSYS_Volumetric_Fluid_PowerLaw_SlowMo_16s_60fps.mp4", "flow_powerlaw_m5.gif"),
        ("ANSYS_Volumetric_Fluid_ConeDerived_SlowMo_16s_60fps.mp4", "flow_conederived_m5.gif"),
    ]
    for mp4_name, gif_name in pairs:
        src = src_dir / mp4_name
        if not src.exists():
            raise FileNotFoundError(f"Source MP4 not found: {src}")
        make_gif(src, FIG_DIR / gif_name)
