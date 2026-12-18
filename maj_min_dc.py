#!/usr/bin/env python3
# =============================================================================
# DECOMPOSE SEISMIC NON-DC MOMENT TENSOR INTO MAJOR AND MINOR DC MOMENT TENSORS
#
# Author: Miroslav HALLO
# E-mail: hallo@karel.troja.mff.cuni.cz
# Tested with: Python 3.14.4 (targeted on 3.9+), NumPy 2.5.5
# Description: This software package decomposes a non-double-couple (non-DC)
#              seismic moment tensor into two double-couple (DC) seismic moment
#              tensors consistent with the tectonic stress field (by preserving
#              the dominant eigenvector, i.e., P or T axis). It is in accord
#              with Hallo et al. (2017, 2019). The tool is particularly useful
#              for complex tectonic earthquakes characterized by significant
#              CLVD and DC components, where the isotropic (ISO) is negligible.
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
# Copyright (C) 2026 Miroslav Hallo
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

from datetime import datetime
from pathlib import Path

import numpy as np

from maj_min_dc_plot import TrinityClass, plot_bb_trinity


# =============================================================================
# GLOBAL PARAMETERS
# =============================================================================

# ASCII text file with Moment Tensors in Harvard notation (GCMT format).
#   [Mrr, Mtt, Mpp, Mrt, Mrp, Mtp, Text]
#   Note: Input components can be in normalized units (arbitrary scale).
#   The decomposition preserves relative ratios, not absolute seismic moments.
INPUT_FILE = 'example_mt.txt'

# Target output folder for figures and results
OUT_FOLDER = 'results'

# Dots per inch for output figures
DPI = 600


# =============================================================================
# FUNCTIONS
# =============================================================================

# Convert moment tensor: from 1x6 vector to 3x3 symmetric tensor
def vec2ten(mt_vec: np.ndarray) -> np.ndarray:
    """
    Converts a 6-component vector [M11, M22, M33, M12, M13, M23]
    into a 3x3 symmetric tensor. Works for both Harvard and Aki & Richards.
    """
    mt_vec = np.asarray(mt_vec, dtype=float)
    if mt_vec.shape != (6,):
        raise ValueError(f"Expected 6 components, got shape {mt_vec.shape}")

    return np.array([
        [mt_vec[0], mt_vec[3], mt_vec[4]],
        [mt_vec[3], mt_vec[1], mt_vec[5]],
        [mt_vec[4], mt_vec[5], mt_vec[2]]
    ], dtype=float)


# -----------------------------------------------------------------------------
# Convert moment tensor: from 3x3 symmetric tensor to 1x6 vector
def ten2vec(mt_mat: np.ndarray) -> np.ndarray:
    """
    Converts a 3x3 symmetric tensor into a 6-component vector
    [M11, M22, M33, M12, M13, M23]. Works for both Harvard and Aki & Richards.
    """
    mt_mat = np.asarray(mt_mat, dtype=float)
    if mt_mat.shape != (3, 3):
        raise ValueError(f"Expected 3x3 tensor, got shape {mt_mat.shape}")

    return np.array([
        mt_mat[0, 0], mt_mat[1, 1], mt_mat[2, 2],
        mt_mat[0, 1], mt_mat[0, 2], mt_mat[1, 2]
    ], dtype=float)


# -----------------------------------------------------------------------------
# Convert moment tensor (1x6 vector): from Harvard to Aki and Richards notation
def hrv2ar(mt: np.ndarray) -> np.ndarray:
    """
    Converts seismic moment tensor from Harvard (GCMT) to Aki and Richards.
    From [Mrr, Mtt, Mpp, Mrt, Mrp, Mtp] to [Mxx, Myy, Mzz, Mxy, Mxz, Myz].

    Args:
        mt (np.ndarray): Seismic moment tensor in Harvard (GCMT) notation.
    Returns:
        mt_a (np.ndarray): Seismic moment tensor in Aki and Richards notation.
    """
    mt = np.asarray(mt, dtype=float)
    if mt.shape != (6,):
        raise ValueError(
            f"Expected 1D array of 6 components, got shape {mt.shape}"
        )

    # Reorder: [Mtt, Mpp, Mrr, Mtp, Mrt, Mrp]
    mt_a = mt[[1, 2, 0, 5, 3, 4]].copy()

    # Flip signs for Mxy (-Mtp) and Myz (-Mrp)
    mt_a[[3, 5]] = -mt_a[[3, 5]]

    return mt_a


# -----------------------------------------------------------------------------
# Convert moment tensor (1x6 vector): from Aki and Richards to Harvard notation
def ar2hrv(mt_a: np.ndarray) -> np.ndarray:
    """
    Converts seismic moment tensor from Aki and Richards to Harvard (GCMT).
    From [Mxx, Myy, Mzz, Mxy, Mxz, Myz] to [Mrr, Mtt, Mpp, Mrt, Mrp, Mtp].

    Args:
        mt_a (np.ndarray): Seismic moment tensor in Aki and Richards notation.
    Returns:
        mt (np.ndarray): Seismic moment tensor in Harvard (GCMT) notation.
    """
    mt_a = np.asarray(mt_a, dtype=float)
    if mt_a.shape != (6,):
        raise ValueError(
            f"Expected 1D array of 6 components, got shape {mt_a.shape}"
        )

    # Reorder: [Mzz, Mxx, Myy, Mxz, Myz, Mxy]
    mt = mt_a[[2, 0, 1, 4, 5, 3]].copy()

    # Flip signs for Mrp (-Myz) and Mtp (-Mxy)
    mt[[4, 5]] = -mt[[4, 5]]

    return mt


# -----------------------------------------------------------------------------
# Sorts pairs of nodal planes to be consistent with the 1st event
def sortnodals(strike1: np.ndarray, dip1: np.ndarray, rake1: np.ndarray,
               strike2: np.ndarray, dip2: np.ndarray, rake2: np.ndarray
               ) -> tuple:
    """
    Sorts pairs of nodal planes to be consistent with the 1st event.

    Args:
        strike1 - Vector of strikes for the 1st nodal plane [deg]
        dip1    - Vector of dips for the 1st nodal plane [deg]
        rake1   - Vector of rakes for the 1st nodal plane [deg]
        strike2 - Vector of strikes for the 2nd nodal plane [deg]
        dip2    - Vector of dips for the 2nd nodal plane [deg]
        rake2   - Vector of rakes for the 2nd nodal plane [deg]
    Returns:
        strike1, dip1, rake1 - Sorted parameters for the 1st nodal plane [deg]
        strike2, dip2, rake2 - Sorted parameters for the 2nd nodal plane [deg]
    """
    s1 = np.array(strike1, dtype=float, copy=True)
    d1 = np.array(dip1, dtype=float, copy=True)
    r1 = np.array(rake1, dtype=float, copy=True)
    s2 = np.array(strike2, dtype=float, copy=True)
    d2 = np.array(dip2, dtype=float, copy=True)
    r2 = np.array(rake2, dtype=float, copy=True)

    if s1.size <= 1:
        return s1, d1, r1, s2, d2, r2

    def ang_diff(a: np.ndarray, b: float) -> np.ndarray:
        return np.abs(np.mod(a - b + 180.0, 360.0) - 180.0)

    # Distance if kept vs swapped relative to the 1st event (vectorized)
    d_keep = (
        ang_diff(s1, s1[0]) + np.abs(d1 - d1[0]) + ang_diff(r1, r1[0]) +
        ang_diff(s2, s2[0]) + np.abs(d2 - d2[0]) + ang_diff(r2, r2[0])
    )
    d_swap = (
        ang_diff(s2, s1[0]) + np.abs(d2 - d1[0]) + ang_diff(r2, r1[0]) +
        ang_diff(s1, s2[0]) + np.abs(d1 - d2[0]) + ang_diff(r1, r2[0])
    )

    idx = d_swap < d_keep
    # Swap elements where dSwap is smaller
    s1[idx], s2[idx] = s2[idx].copy(), s1[idx].copy()
    d1[idx], d2[idx] = d2[idx].copy(), d1[idx].copy()
    r1[idx], r2[idx] = r2[idx].copy(), r1[idx].copy()

    return s1, d1, r1, s2, d2, r2


# -----------------------------------------------------------------------------
# Decompose moment tensor into ISO, CLVD, and DC source components
def decomposition(mt: np.ndarray) -> tuple:
    """
    Determines ISO, CLVD, DC source components from a 3x3 seismic moment tensor
    defined in Cartesian coordinates by Aki and Richards (North, East, Down).

    Args:
        mt (np.ndarray): 3x3 symmetric moment tensor matrix (Aki and Richards).
    Returns:
        tuple:
            - strikes (np.ndarray): Strike angles [deg] for both nodal planes.
            - dips (np.ndarray): Dip angles [deg] for both nodal planes.
            - rakes (np.ndarray): Rake angles [deg] for both nodal planes.
            - iso (float): Isotropic (volumetric) fraction [-1 to 1].
            - clvd (float): Compensated Linear Vector Dipole fraction [-1 to 1]
            - dc (float): Double-Couple fraction [0 to 1].
    """
    mt = np.asarray(mt, dtype=float)
    if mt.shape != (3, 3):
        raise ValueError(f"Expected 3x3 matrix, got shape {mt.shape}")

    # Allocation
    strikes = np.zeros(2, dtype=float)
    dips = np.zeros(2, dtype=float)
    rakes = np.zeros(2, dtype=float)

    # Check for zero matrix
    max_eig_mt = float(np.max(np.abs(np.linalg.eigvalsh(mt))))
    if max_eig_mt <= np.finfo(float).tiny:
        return strikes, dips, rakes, 0.0, 0.0, 0.0

    # Volumetric part and deviatoric moment tensor
    trace_val = np.trace(mt) / 3.0
    iso = float(trace_val / max_eig_mt)
    mt_dev = mt - np.diag([trace_val, trace_val, trace_val])

    # Check if deviatoric part is zero (pure isotropic source)
    max_eig_dev = float(np.max(np.abs(np.linalg.eigvalsh(mt_dev))))
    if max_eig_dev <= 100.0 * np.spacing(max_eig_mt):
        return strikes, dips, rakes, iso, 0.0, 0.0

    # Eigenvalues and eigenvectors of deviatoric tensor (sorted ascending)
    lvect, v = np.linalg.eigh(mt_dev)

    # Vectors sum and difference of T-axis (index 2) and P-axis (index 0)
    vec_plus = v[:, 0] + v[:, 2]
    vec_plus = vec_plus / np.linalg.norm(vec_plus)

    vec_minus = v[:, 0] - v[:, 2]
    vec_minus = vec_minus / np.linalg.norm(vec_minus)

    # Compute parameters for both nodal planes:
    # Plane 1: n = vec_plus, u = vec_minus
    # Plane 2: n = vec_minus, u = vec_plus
    pairs = [
        (vec_plus.copy(), vec_minus.copy()),
        (vec_minus.copy(), vec_plus.copy()),
    ]

    for i, (n1, u1) in enumerate(pairs):
        # Fault normal has negative z-component
        if n1[2] > 0:
            n1 = -n1

        # Correct for right sense of displacement
        if (n1 @ mt @ u1 + u1 @ mt @ n1) < 0:
            u1 = -u1

        # Strike [deg] in range [0, 360)
        strike = np.degrees(np.arctan2(-n1[0], n1[1]))
        if strike < 0:
            strike += 360.0
        strikes[i] = strike

        # Dip [deg]
        dips[i] = np.degrees(np.arccos(np.clip(np.abs(n1[2]), 0.0, 1.0)))

        # Rake [deg] in range [-180, 180]
        h_strike = np.array([
            np.cos(np.radians(strike)),
            np.sin(np.radians(strike)),
            0.0
        ])
        rake = np.degrees(np.arccos(np.clip(np.dot(h_strike, u1), -1.0, 1.0)))
        if u1[2] > 0:
            rake = -rake
        rakes[i] = rake

    # Relative fractions of CLVD and DC components
    ind = int(np.argmin(np.abs(lvect)))
    epsilon = lvect[ind] / np.max(np.abs(lvect))
    clvd = float(-2.0 * epsilon * (1.0 - abs(iso)))
    dc = float(1.0 - abs(clvd) - abs(iso))

    return strikes, dips, rakes, iso, clvd, dc


# -----------------------------------------------------------------------------
# Decompose moment tensor into ISO, Major_DC, and Minor_DC source components
def maj_min_dc_decomp(mt: np.ndarray) -> tuple:
    """
    Determines ISO, Major_DC, and Minor_DC source components (using definition
    by Hallo et al., 2017) from a 3x3 seismic moment tensor defined in
    Cartesian coordinates by Aki and Richards (North, East, Down).

    Args:
        mt (np.ndarray): 3x3 symmetric moment tensor matrix (Aki and Richards).
    Returns:
        tuple:
            - mt_iso (np.ndarray): Decomposed Isotropic (ISO) moment tensor.
            - mt_dev (np.ndarray): Decomposed Deviatoric moment tensor.
            - mt_maj (np.ndarray): Decomposed Major DC moment tensor.
            - mt_min (np.ndarray): Decomposed Minor DC moment tensor.
    """
    mt = np.asarray(mt, dtype=float)
    if mt.shape != (3, 3):
        raise ValueError(f"Expected 3x3 matrix, got shape {mt.shape}")

    # Allocation
    mt_iso = np.zeros((3, 3), dtype=float)
    mt_dev = np.zeros((3, 3), dtype=float)
    mt_maj = np.zeros((3, 3), dtype=float)
    mt_min = np.zeros((3, 3), dtype=float)

    # Check for zero matrix
    max_eig_mt = float(np.max(np.abs(np.linalg.eigvalsh(mt))))
    if max_eig_mt <= np.finfo(float).tiny:
        return mt_iso, mt_dev, mt_maj, mt_min

    # Volumetric and deviatoric moment tensors
    trace_val = np.trace(mt) / 3.0
    mt_iso = np.diag([trace_val, trace_val, trace_val])
    mt_dev = mt - mt_iso

    # Check if deviatoric part is zero (pure isotropic source)
    max_eig_dev = float(np.max(np.abs(np.linalg.eigvalsh(mt_dev))))
    if max_eig_dev <= 100.0 * np.spacing(max_eig_mt):
        return mt_iso, mt_dev, mt_maj, mt_min

    # Eigenvalues and eigenvectors of deviatoric tensor (sorted ascending)
    lvect, v = np.linalg.eigh(mt_dev)

    # Sort eigenvalues and eigenvectors by absolute value (descending)
    li = np.argsort(np.abs(lvect))[::-1]
    la1, la2, la3 = lvect[li]
    v1 = v[:, li[0]]
    v2 = v[:, li[1]]
    v3 = v[:, li[2]]

    # Major and Minor DC MTs
    mt_maj = la2 * (-np.outer(v1, v1) + np.outer(v2, v2))
    mt_min = la3 * (-np.outer(v1, v1) + np.outer(v3, v3))

    return mt_iso, mt_dev, mt_maj, mt_min


# -----------------------------------------------------------------------------
# Main function
def main():
    """
    Decomposes a non-DC seismic moment tensor into two DC moment tensors while
    preserving the dominant eigenvector (def. by Hallo et al., 2017, 2019).

    - Read non-DC moment tensors from the INPUT_FILE.
    - Decomposes a non-DC seismic moment tensor.
    - Plot trinity of beach-balls.
    - Save results.
    """
    print("-" * 50)

    # Constants
    real_M0_exp = 5  # Minimum exponent for real M0 units (10^real_M0_exp)

    # Get the directory where the current script is located
    proj_root = Path(__file__).parent.resolve()

    # Create directory for results
    res_dir = proj_root / OUT_FOLDER
    res_dir.mkdir(parents=True, exist_ok=True)

    # Prepare timestamp (Format: yyyyMMdd_HHmmss)
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")

    # -------------------------------------------
    # Read input non-DC MTs from the ASCII text file
    print("[*] Read input file")
    input_path = Path(INPUT_FILE)
    if not input_path.is_file():
        print(f"[!] ERROR: Input file '{INPUT_FILE}' not found!")
        return

    try:
        mt_rows = []
        labels = []
        with input_path.open('r', encoding='utf-8') as f:
            for line in f:
                # Remove comments (#) and white spaces on edges
                clean_line = line.split('#', 1)[0].strip()
                if not clean_line:
                    continue
                # Split to 6 numbers + string
                parts = clean_line.split(maxsplit=6)
                if len(parts) < 6:
                    raise ValueError(
                        f"Line has fewer than 6 columns: '{clean_line}'"
                    )
                nums = []
                for x in parts[:6]:
                    nums.append(float(x))
                mt_rows.append(nums)
                # String labels
                if len(parts) > 6:
                    labels.append(parts[6])
                else:
                    labels.append("")

        mt_array = np.array(mt_rows, dtype=float)
        total = len(mt_array)
        num_digits = max(len(str(total)), 2)
        if total == 0:
            print("[!] ERROR: No moment tensors in the input file")
            return
    except Exception as e:
        print(f"[!] ERROR reading file: {e}")
        return

    # -------------------------------------------
    print("[*] Process all moment tensors")
    major_sdr1_all = []
    major_sdr2_all = []
    minor_sdr1_all = []
    minor_sdr2_all = []

    for eve in range(total):
        # Prepare moment tensor
        mt_raw = mt_array[eve]
        max_val = float(np.max(np.abs(mt_raw)))
        if max_val > 0.0 and (max_val >= 10.0 or max_val < 0.1):
            exponent = int(np.floor(np.log10(max_val)))
            scale_factor = 10.0 ** exponent
            scale_str = f", scaled by 1e{exponent:+d}"
        else:
            exponent = 0
            scale_factor = 1.0
            scale_str = ""
        mt_full_hrv = mt_raw / scale_factor

        # Prepare event string - number
        eve_num = str(eve + 1).zfill(num_digits)
        # Prepare event string - label
        raw_text = "_".join(labels[eve].split())
        eve_name = ""
        for char in raw_text:
            if char.isalnum() or char == "_":
                eve_name += char
        if eve_name:
            eve_name = f"{eve_num}_{eve_name}"
        else:
            eve_name = f"{eve_num}"

        # Convert MT from Harvard (GCMT) to Aki and Richards notation
        mt = hrv2ar(mt_full_hrv)

        # Full MT as 3x3 matrix (Aki & Richards notation)
        mt3 = vec2ten(mt)

        # Decompose MT into ISO, CLVD, DC
        strikes_f, dips_f, rakes_f, iso_f, clvd_f, dc_f = decomposition(mt3)
        iso_pct = iso_f * 100.0
        clvd_pct = clvd_f * 100.0
        dc_pct = dc_f * 100.0

        # Decompose MT into ISO, Major_DC, and Minor_DC (by Hallo et al., 2017)
        mt_iso, mt_dev, mt_maj, mt_min = maj_min_dc_decomp(mt3)

        iso_trace_val = float(mt_iso[0, 0])

        if not (np.any(mt_maj) or np.any(mt_min)):
            if not np.any(mt_iso):
                print(f"[!] WARNING: MT {eve_name} has zero moment tensor!")
            else:
                max_orig = float(np.max(np.abs(np.linalg.eigvalsh(mt3))))
                iso = iso_trace_val / max_orig
                print(f"[!] WARNING: MT {eve_name} is purely isotropic {iso}!")
            continue

        # Convert 3x3 Aki & Richards matrices to 1x6 Harvard vectors
        mt_dev_hrv = ar2hrv(ten2vec(mt_dev))
        mt_maj_hrv = ar2hrv(ten2vec(mt_maj))
        mt_min_hrv = ar2hrv(ten2vec(mt_min))

        # Decompose deviatoric, Major, and Minor MTs
        strikes0, dips0, rakes0, iso0, clvd0, dc0 = decomposition(mt_dev)
        strikes1, dips1, rakes1, iso1, clvd1, dc1 = decomposition(mt_maj)
        strikes2, dips2, rakes2, iso2, clvd2, dc2 = decomposition(mt_min)

        # Save Strike, Dip, Rake for joint output ASCII text files
        major_sdr1_all.append((strikes1[0], dips1[0], rakes1[0]))
        major_sdr2_all.append((strikes1[1], dips1[1], rakes1[1]))
        minor_sdr1_all.append((strikes2[0], dips2[0], rakes2[0]))
        minor_sdr2_all.append((strikes2[1], dips2[1], rakes2[1]))

        # Ratio of scalar moments of Major and Minor DC MTs
        major_m0raw = float(np.max(np.abs(np.linalg.eigvalsh(mt_maj))))
        minor_m0raw = float(np.max(np.abs(np.linalg.eigvalsh(mt_min))))
        dev_m0raw = major_m0raw + minor_m0raw
        cdc1 = major_m0raw / dev_m0raw
        cdc2 = minor_m0raw / dev_m0raw

        # Ratio of scalar moments of ISO, Major, and Minor DC MTs
        # M0 = M0_iso + M0_dev (Bowers and Hudson, 1999)
        iso_m0raw = float(np.abs(iso_trace_val))
        full_m0raw = iso_m0raw + dev_m0raw
        iso_pct2 = 100.0 * iso_trace_val / full_m0raw
        maj_pct2 = 100.0 * major_m0raw / full_m0raw
        min_pct2 = 100.0 * minor_m0raw / full_m0raw

        # Compute scalar seismic moments (M0)
        # M0 = M0_iso + M0_dev (Bowers and Hudson, 1999)
        m0_ful = (iso_m0raw + dev_m0raw) * scale_factor
        m0_dev = dev_m0raw * scale_factor
        m0_maj = major_m0raw * scale_factor
        m0_min = minor_m0raw * scale_factor

        # Open text file for results
        res_file = res_dir / f"{timestamp}_{eve_name}_results.txt"

        with res_file.open("w", encoding="utf-8", newline="\n") as f:
            f.write("# DECOMPOSITION OF NON-DC MOMENT TENSOR INTO MAJOR AND "
                    "MINOR DC MOMENT TENSORS BY HALLO et al. (2017)\n")
            f.write(f"# Timestamp: {timestamp}, Event: {eve_name}\n")
            f.write("# ----------------------------------------------------\n")

            f.write("# INPUT MT:\n")
            # --- Harvard Moment Tensors ---
            f.write(f"# Full MT (Harvard{scale_str}):\n")
            f.write("  ".join(f"{val:9.6f}" for val in mt_full_hrv) + "\n")

            # --- ISO / CLVD / DC decomposition ---
            f.write("# Full MT - ISO/CLVD/DC decomposition [%]:\n")
            f.write(f"{iso_pct:7.2f}  {clvd_pct:7.2f}  {dc_pct:7.2f}\n")
            f.write("# ----------------------------------------------------\n")

            f.write("# DECOMPOSITION:\n")
            # --- Harvard Moment Tensors ---
            f.write(f"# Deviatoric MT (Harvard{scale_str}):\n")
            f.write("  ".join(f"{val:9.6f}" for val in mt_dev_hrv) + "\n")

            f.write(f"# Major DC MT (Harvard{scale_str}):\n")
            f.write("  ".join(f"{val:9.6f}" for val in mt_maj_hrv) + "\n")

            f.write(f"# Minor DC MT (Harvard{scale_str}):\n")
            f.write("  ".join(f"{val:9.6f}" for val in mt_min_hrv) + "\n")

            # --- Strike / Dip / Rake ---
            f.write("# Deviatoric MT - Strike/Dip/Rake [deg]:\n")
            f.write(f"{strikes0[0]:7.2f}  {dips0[0]:7.2f}  {rakes0[0]:7.2f}\n")
            f.write(f"{strikes0[1]:7.2f}  {dips0[1]:7.2f}  {rakes0[1]:7.2f}\n")

            f.write("# Major DC - Strike/Dip/Rake [deg]:\n")
            f.write(f"{strikes1[0]:7.2f}  {dips1[0]:7.2f}  {rakes1[0]:7.2f}\n")
            f.write(f"{strikes1[1]:7.2f}  {dips1[1]:7.2f}  {rakes1[1]:7.2f}\n")

            f.write("# Minor DC - Strike/Dip/Rake [deg]:\n")
            f.write(f"{strikes2[0]:7.2f}  {dips2[0]:7.2f}  {rakes2[0]:7.2f}\n")
            f.write(f"{strikes2[1]:7.2f}  {dips2[1]:7.2f}  {rakes2[1]:7.2f}\n")

            # --- Scalar seismic moment ratio ---
            f.write("# Deviatoric MT - Scalar seismic moment ratio "
                    "Major_DC/Minor_DC [-]:\n")
            f.write(f"{cdc1:7.5f}  {cdc2:7.5f}\n")

            # --- ISO / Major_DC / Minor_DC decomposition ---
            f.write("# Full MT - Scalar seismic moment ratio "
                    "ISO/Major_DC/Minor_DC [%]:\n")
            f.write(f"{iso_pct2:7.2f}  {maj_pct2:7.2f}  {min_pct2:7.2f}\n")
            f.write("# ----------------------------------------------------\n")

            # --- Scalar seismic moments (only if input is in real units) ---
            if exponent >= real_M0_exp:
                f.write("# Scalar seismic moments M0 (in input units):\n")
                f.write("# Full MT, Deviatoric MT, Major DC MT, Minor DC MT\n")
                f.write(f"{m0_ful:.4e}  {m0_dev:.4e}  "
                        f"{m0_maj:.4e}  {m0_min:.4e}\n")

        print(f"[+] SUCCESS: Results saved to '{res_file}'")

        # Prepare data for plotting
        trinity_data = TrinityClass(
            sdr=np.array([strikes0[0], dips0[0], rakes0[0]]),
            mt_deviatoric=mt_dev_hrv,
            mt_major=mt_maj_hrv,
            mt_minor=mt_min_hrv,
            ratio_major=cdc1,
            ratio_minor=cdc2,
            facecolor='crimson',
        )

        # Build base path without trailing underscore
        base_out_path = res_dir / f"{timestamp}_{eve_name}"

        # Plot trinity of beach-balls
        plot_bb_trinity(trinity_data, base_out_path, DPI, True, True)

    # -------------------------------------------
    # Save combined Major and Minor DC focal mechanisms
    print("[*] Save combined Major and Minor DCs")

    # Convert lists of (strike, dip, rake) tuples to [N x 3] NumPy arrays
    major_sdr1_all = np.asarray(major_sdr1_all, dtype=float)
    major_sdr2_all = np.asarray(major_sdr2_all, dtype=float)
    minor_sdr1_all = np.asarray(minor_sdr1_all, dtype=float)
    minor_sdr2_all = np.asarray(minor_sdr2_all, dtype=float)

    # Sort pairs of nodal planes to be consistent with the 1st event
    if major_sdr1_all.shape[0] > 1:
        res_maj = sortnodals(*major_sdr1_all.T, *major_sdr2_all.T)
        major_sdr1_all = np.column_stack(res_maj[:3])
        major_sdr2_all = np.column_stack(res_maj[3:])

        res_min = sortnodals(*minor_sdr1_all.T, *minor_sdr2_all.T)
        minor_sdr1_all = np.column_stack(res_min[:3])
        minor_sdr2_all = np.column_stack(res_min[3:])

    summary_outputs = [
        ("major_DC_sdr1.txt", "MAJOR", "1st nodal plane", major_sdr1_all),
        ("major_DC_sdr2.txt", "MAJOR", "2nd nodal plane", major_sdr2_all),
        ("minor_DC_sdr1.txt", "MINOR", "1st nodal plane", minor_sdr1_all),
        ("minor_DC_sdr2.txt", "MINOR", "2nd nodal plane", minor_sdr2_all),
    ]
    for suffix, kind, plane, rows in summary_outputs:
        out_file = res_dir / f"{timestamp}_{suffix}"
        with out_file.open("w", encoding="utf-8", newline="\n") as f:
            f.write("# DECOMPOSITION OF NON-DC MOMENT TENSOR INTO MAJOR AND "
                    "MINOR DC MOMENT TENSORS BY HALLO et al. (2017)\n")
            f.write(f"# {kind} double-couple focal mechanisms ({plane})\n")
            f.write("# Strike, Dip, Rake [deg]\n")
            for s, d, r in rows:
                f.write(f"{s:7.2f}  {d:7.2f}  {r:7.2f}\n")
        print(f"[+] SUCCESS: Combined {kind.title()} DC saved to '{out_file}'")

    print("[*] SUCCESS: All done.")


# -----------------------------------------------------------------------------
# Entry point
if __name__ == "__main__":
    main()
