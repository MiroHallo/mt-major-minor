#!/usr/bin/env python3
# =============================================================================
# PLOT TRINITY OF BEACH-BALLS FROM MAJOR AND MINOR DC-MT DECOMPOSITION
#
# Author: Miroslav HALLO, Charles University
# E-mail: hallo@karel.troja.mff.cuni.cz
# Revision 2017/02: The first version of the function
# Revision 2018/12: Enhanced version
# Revision 2026/04: New Python version
# Tested with: Python 3.14.4 (targeted on 3.9+), Matplotlib 3.11.2, NumPy 2.5.5
#              ObsPy 1.5.2
# Method:
# Hallo, M., Asano, K., Gallovic, F. (2017): Bayesian inference and
#      interpretation of centroid moment tensors of the 2016 Kumamoto
#      earthquake sequence, Kyushu, Japan, Earth, Planets and Space, 69:134.
#      https://doi.org/10.1186/s40623-017-0721-4
# Hallo, M., Oprsal, I., Asano, K., Gallovic, F. (2019): Seismotectonics of
#      the 2018 Northern Osaka M6.1 earthquake and its aftershocks: joint
#      movements on strike-slip and reverse faults in inland Japan, Earth,
#      Planets and Space, 71:34. https://doi.org/10.1186/s40623-019-1016-8
#
# Copyright (C) 2017,2018,2026 Miroslav Hallo
#
# This program is published under the GNU General Public License (GNU GPL).
#
# This program is free software: you can modify it and/or redistribute it
# or any derivative version under the terms of the GNU General Public
# License as published by the Free Software Foundation, either version 3
# of the License, or (at your option) any later version.
#
# This code is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY. We would like to kindly ask you to acknowledge the authors
# and don't remove their names from the code.
#
# You should have received a copy of the GNU General Public License along
# with this program. If not, see <http://www.gnu.org/licenses/>.
#
# =============================================================================

import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Union

import matplotlib.pyplot as plt
import numpy as np
from obspy.imaging.beachball import beach as bb, mt2plane, MomentTensor


# =============================================================================
# INPUT PARAMETERS (STANDALONE MODE)
# =============================================================================

# Strike, Dip, Rake of the deviatoric (non-DC) moment tensor
# Deviatoric non-DC moment tensor (Harvard, [M11, M22, M33, M12, M13, M23])
# Major DC moment tensor (Harvard, [M11, M22, M33, M12, M13, M23])
# Minor DC moment tensor (Harvard, [M11, M22, M33, M12, M13, M23])
# Scalar seismic moment ratio of the Major DC moment tensor
# Scalar seismic moment ratio of the Minor DC moment tensor
# Color of beach-balls
# Label above Major DC
# Label above Minor DC
# Label with detailed information below Minor DC

INPUT_DATA = {
    "sdr": [52.4, 76.8, 163.7],
    "mt_deviatoric": [1.1067, 1.5367, -2.6433, 0.26, 0.08, -0.720],
    "mt_major": [0.2192, 1.4434, -1.6626, 0.58336, -0.035697, -0.5216],
    "mt_minor": [0.8875, 0.09331, -0.98077, -0.32336, 0.1157, -0.1984],
    "ratio_major": 0.632,
    "ratio_minor": 0.368,
    "facecolor": "crimson",
    "label_major": "Major DC",
    "label_minor": "Minor DC",
    "label_detail": "",
}

# Output path
OUTPUT_PATH = 'out'

# Dots per inch for output figures
DPI = 600

# Display ratio values above MTs (True / False)?
PLABELS = True

# Plot also the input non-DC moment tensor alone (True / False)?
PFULLMT = True


# =============================================================================
# CLASSES
# =============================================================================

@dataclass
class TrinityClass:
    sdr: np.ndarray
    mt_deviatoric: np.ndarray
    mt_major: np.ndarray
    mt_minor: np.ndarray
    ratio_major: float
    ratio_minor: float
    facecolor: str = 'crimson'
    label_major: str = 'Major DC'
    label_minor: str = 'Minor DC'
    label_detail: str = ''

    def __post_init__(self) -> None:
        """Validates input arrays and parameters."""
        # Check 1D arrays
        def _check_1d(name: str, value: object, exp_size: int) -> np.ndarray:
            if isinstance(value, (bool, int, float, str, bytes, dict)):
                raise ValueError(f"{name} must be a 1D array.")
            try:
                arr = np.asarray(value, dtype=np.float64)
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{name} is not an array.") from exc
            if arr.dtype == np.object_:
                raise ValueError(f"{name} must not have object dtype.")
            if arr.ndim != 1:
                raise ValueError(f"{name} must be a 1D array.")
            if arr.size != exp_size:
                raise ValueError(f"{name} must have {exp_size} elements.")
            return arr

        # Check Strike, Dip, Rake array
        self.sdr = _check_1d("sdr", self.sdr, 3)

        # Check MT arrays
        self.mt_deviatoric = _check_1d("mt_deviatoric", self.mt_deviatoric, 6)
        self.mt_major = _check_1d("mt_major", self.mt_major, 6)
        self.mt_minor = _check_1d("mt_minor", self.mt_minor, 6)

        # Check float constants
        fields = ['ratio_major', 'ratio_minor']
        for fi in fields:
            value = getattr(self, fi)
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ValueError(f"{fi} must be a number.")
            setattr(self, fi, float(value))

        # Check str constants
        fields = ['facecolor', 'label_major', 'label_minor', 'label_detail']
        for fi in fields:
            value = getattr(self, fi)
            if not isinstance(value, str):
                raise ValueError(f"{fi} must be a text string.")


# =============================================================================
# FUNCTIONS
# =============================================================================

# Plot trinity of beach-balls
def plot_bb_trinity(inp: TrinityClass, base_path: Union[Path, str],
                    dpi: int = 600, plabels: bool = True,
                    pfullmt: bool = True) -> None:
    """
    Plot trinity of beach-balls.

    Args:
        inp (TrinityClass): Contains input parameters for trinity of MTs.
        base_path (Union[Path, str]): Full path for output files.
        dpi (int): Dots per inch for output figures.
        plabels (bool): Display ratio values above MTs?
        pfullmt (bool): Plot also the input non-DC moment tensor alone?
    Returns:
        None
    """
    # Constants
    lw_out = 0.8  # Linewidth of outer circle
    lw_in = 0.4  # Linewidth of inner lines (in full MT)
    lw_dc = 0.8  # Linewidth of DC focal planes (in full MT)
    cm_to_inch = 1 / 2.54

    # Check inputs
    if not isinstance(inp, TrinityClass):
        raise ValueError("inp must be an instance of TrinityClass")
    if not isinstance(base_path, (Path, str)):
        raise ValueError("base_path must be a Path or str")
    if isinstance(dpi, bool) or not isinstance(dpi, int):
        raise ValueError("dpi must be an integer number")
    if not isinstance(plabels, bool):
        raise ValueError("plabels must be a bool")
    if not isinstance(pfullmt, bool):
        raise ValueError("pfullmt must be a bool")

    # Prepare output path
    base_path = Path(base_path)
    base_path.parent.mkdir(parents=True, exist_ok=True)
    full_mt_path = base_path.with_name(f"{base_path.name}_deviatoric_MT.png")
    trinity_path = base_path.with_name(f"{base_path.name}_trinity_MT.png")

    # Prepare moment tensors
    mt0 = inp.mt_deviatoric
    mt1 = inp.mt_major
    mt2 = inp.mt_minor
    sdr1 = mt2plane(MomentTensor(mt1, 1))
    sdr2 = mt2plane(MomentTensor(mt2, 1))

    # Prepare beach-ball size
    rat = inp.ratio_major + inp.ratio_minor
    if rat > 0:
        na1 = inp.ratio_major/rat * 200.0
        na2 = inp.ratio_minor/rat * 200.0
    else:
        na1 = 0.0
        na2 = 0.0

    # ------------------------------------
    # Plot input non-DC moment tensor
    if pfullmt:
        fig, ax = plt.subplots(figsize=(6 * cm_to_inch, 6 * cm_to_inch))
        ax.set_axis_off()

        #  Input deviatoric (non-DC) MT
        full = bb(mt0.flatten(), xy=(0, 0), linewidth=lw_in,
                  facecolor=inp.facecolor, edgecolor='black', zorder=1,
                  width=200)
        ax.add_collection(full)
        dc_lines = bb(inp.sdr, xy=(0, 0), linewidth=lw_dc, facecolor='none',
                      edgecolor='gray', zorder=2, nofill=True, width=200)
        ax.add_collection(dc_lines)
        out_circ = plt.Circle((0, 0), radius=200/2, facecolor='none',
                              edgecolor='black', linewidth=lw_out, zorder=3)
        ax.add_patch(out_circ)

        # Text labels
        if plabels:
            ax.text(0, 100 + 20, "Deviatoric MT",
                    ha='center', va='top', fontsize=9)

        # Equal axis
        ax.set_xlim(-101, 101)
        if plabels:
            ax.set_ylim(-101, 126)
        else:
            ax.set_ylim(-101, 101)
        ax.set_aspect("equal", adjustable="box")
        fig.subplots_adjust(left=0.0, right=1.0, top=1.0, bottom=0.0)

        # Save file
        full_mt_path = Path(full_mt_path)
        full_mt_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(full_mt_path, dpi=dpi)
        plt.close(fig)
        print(f"[+] SUCCESS: Saved to '{full_mt_path}'")

    # ------------------------------------
    # Plot trinity of beach-balls
    fig, ax = plt.subplots(figsize=(18 * cm_to_inch, 6 * cm_to_inch))
    ax.set_axis_off()

    # 1. Major DC MT
    if na1 > 1e-3:
        full = bb(sdr1, xy=(0, 0), linewidth=0,
                  facecolor='black', edgecolor='black', zorder=1, width=na1)
        ax.add_collection(full)
        out_circ = plt.Circle((0, 0), radius=na1/2, facecolor='none',
                              edgecolor='black', linewidth=lw_out, zorder=2)
        ax.add_patch(out_circ)

    # 2. Minor DC MT
    if na2 > 1e-3:
        full = bb(sdr2, xy=(200, 0), linewidth=0,
                  facecolor='black', edgecolor='black', zorder=1, width=na2)
        ax.add_collection(full)
        out_circ = plt.Circle((200, 0), radius=na2/2, facecolor='none',
                              edgecolor='black', linewidth=lw_out, zorder=2)
        ax.add_patch(out_circ)

    # 3. Total non-DC MT
    full = bb(mt1.flatten()+mt2.flatten(), xy=(400, 0), linewidth=lw_in,
              facecolor=inp.facecolor, edgecolor='black', zorder=1, width=200)
    ax.add_collection(full)
    dc_lines = bb(inp.sdr, xy=(400, 0), linewidth=lw_dc, facecolor='none',
                  edgecolor='gray', zorder=2, nofill=True, width=200)
    ax.add_collection(dc_lines)
    out_circ = plt.Circle((400, 0), radius=200/2, facecolor='none',
                          edgecolor='black', linewidth=lw_out, zorder=3)
    ax.add_patch(out_circ)

    # Text labels
    if plabels:
        maj_txt = f"{inp.label_major} ({inp.ratio_major * 100:.1f} %)"
        min_txt = f"{inp.label_minor} ({inp.ratio_minor * 100:.1f} %)"
        tot_txt = "Total (100 %)"
        ax.text(0, 100 + 20, maj_txt, ha='center', va='top', fontsize=9)
        ax.text(200, 100 + 20, min_txt, ha='center', va='top', fontsize=9)
        ax.text(400, 100 + 20, tot_txt, ha='center', va='top', fontsize=9)
        # Detailed label
        if inp.label_detail:
            ax.text(200, 0.01, inp.label_detail,
                    transform=ax.get_xaxis_transform(),
                    ha='center', va='bottom', fontsize=7)

    # Equal axis
    ax.set_xlim(-101, 501)
    if plabels:
        ax.set_ylim(-101, 126)
    else:
        ax.set_ylim(-101, 101)
    ax.set_aspect("equal", adjustable="box")
    fig.subplots_adjust(left=0.0, right=1.0, top=1.0, bottom=0.0)

    # Save file
    trinity_path = Path(trinity_path)
    trinity_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(trinity_path, dpi=dpi)
    plt.close(fig)
    print(f"[+] SUCCESS: Saved to '{trinity_path}'")


# -----------------------------------------------------------------------------
# Main function (plot trinity of beach-balls from CURRENT_EVENT)
def main() -> None:
    """
    Main function for standalone execution (plot trinity of beach-balls).

    - Read moment tensors and scalar seismic moment ratio from CURRENT_EVENT.
    - Plot trinity of beach-balls.
    - Save results into OUTPUT_PATH.
    """
    print("-" * 50)

    # Initialization
    CURRENT_EVENT = TrinityClass(**INPUT_DATA)

    print("[*] Plot trinity of beach-balls")
    plot_bb_trinity(CURRENT_EVENT, OUTPUT_PATH, DPI, PLABELS, PFULLMT)


# -----------------------------------------------------------------------------
# Entry point
if __name__ == "__main__":
    try:
        main()
    except (ValueError, TypeError) as e:
        print(f"[!] ERROR: {e}")
        sys.exit(1)
