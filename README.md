# Major and Minor decomposition of non-DC earthquake source

Major and Minor double-couple decomposition of complex moment tensor preserving dominant PT-axis.

<a href="#cite"><img src="https://img.shields.io/badge/CITE%20AS-grey?style=flat" alt="Cite As"></a>
[![PAPER](https://img.shields.io/badge/PAPER-10.1186%2Fs40623--017--0721--4-%23007EC6?style=flat)](https://doi.org/10.1186/s40623-017-0721-4)
[![SOFTWARE](https://img.shields.io/badge/SOFTWARE-10.5281%2Fzenodo.19342063-%23007EC6?style=flat)](https://doi.org/10.5281/zenodo.19342063)

![Python](https://img.shields.io/badge/Python-%233776AB?style=flat&logo=python&logoColor=white)
[![PEP8](https://img.shields.io/badge/code%20style-pep8-brightgreen?style=flat&labelColor=%233776AB)](https://www.python.org/dev/peps/pep-0008/)
![MATLAB](https://img.shields.io/badge/MATLAB-%23ED7D31?style=flat)

---

This software package decomposes a non-double-couple (non-DC) seismic moment tensor
into two double-couple (DC) seismic moment tensors consistent with the tectonic
stress field (by preserving the dominant eigenvector, i.e., P or T axis).  The tool
is particularly useful for complex tectonic earthquakes characterized by significant
CLVD and DC components, where the isotropic (ISO) is negligible. This package features a
dual-language implementation (users can use either Python or MATLAB interchangeably).
Input files accept moment tensors in either normalized/relative values or real physical
units (e.g., N·m or dyn·cm). The software also plots trinity of beach-balls (DC + DC = non-DC).

## 1 METHODOLOGY

The suite implements a tectonics-compatible decomposition of non-double-couple
(non-DC) seismic moment tensors (MT) following Hallo et al. (2017, 2019). This approach 
decomposes an MT with a **significant CLVD** component into **major DC** and **minor DC** sub-sources 
while **preserving** the orientation of the dominant principal stress axis (P or T axis, i.e., 
a physically compatible decomposition). Rather than representing tensile crack opening or closing 
(which would require a significant ISO component), the non-DC part is interpreted here as complex 
shear faulting across differently oriented fault segments.

Adopting the notation of Hallo et al. (2017), assuming eigenvalues of the non-DC MT as |L1| ≥ |L2| ≥ |L3| 
with respective eigenvectors V1, V2, and V3, the major and minor DC moment tensors are defined as
MT<sub>major</sub> = L2(-V1<sup>T</sup>V1 + V2<sup>T</sup>V2) and
MT<sub>minor</sub> = L3(-V1<sup>T</sup>V1 + V3<sup>T</sup>V3). In this formulation, the major MT is 
the dominant double-couple (DC) approximation of a shear seismic source, under the additional constraint that 
the dominant principal stress axis (axis associated with L1) is preserved for both the major and minor MTs.
The full potential of this method was demonstrated by Hallo et al. (2019) on 
the 2018 northern Osaka M6.1 earthquake.

This tectonics-compatible decomposition scheme, as utilized by Hallo et al. (2017),
fundamentally differs from conventional approaches such as standard ISO/CLVD/DC or classical
major/minor DC decompositions. Unlike the classical major/minor DC approach (which merely 
maximizes the scalar seismic moment of the major DC without preserving the dominant principal eigenvector, 
leaving the minor DC as a purely mathematical, non-physical remainder), 
this method preserves the dominant eigenvector and yields two physically meaningful DC mechanisms 
that remain fully consistent with the regional tectonic stress field.

Next, there are two main tectonic regimes allowing complex faulting, both of which
are encompassed by the decomposition definition above (based on the sign of L1):

*   **Dominant horizontal σ<sub>1</sub>**
    *   σ<sub>1</sub> >> σ<sub>2</sub> ≥ σ<sub>3</sub>.
    *   Allows for occurrence of active strike-slip and reverse faults.
    *   Eigenvalue L1 < 0.
    *   Preserved P-axis of the major and minor MTs.
    *   E.g., northern Osaka area (Hallo et al., 2019).

*   **Dominant horizontal σ<sub>3</sub>**
    *   σ<sub>1</sub> ≥ σ<sub>2</sub> >> σ<sub>3</sub>.
    *   Allows for occurrence of active strike-slip and normal faults.
    *   Eigenvalue L1 > 0.
    *   Preserved T-axis of the major and minor MTs.
    *   E.g., Kumamoto area (Hallo et al., 2017).

  Hallo, M., Asano, K., Gallovic, F. (2017). Bayesian inference and
interpretation of centroid moment tensors of the 2016 Kumamoto earthquake
sequence, Kyushu, Japan, Earth, Planets and Space, 69:134. [https://doi.org/10.1186/s40623-017-0721-4](https://doi.org/10.1186/s40623-017-0721-4)

  Hallo, M., Oprsal, I., Asano, K., Gallovic, F. (2019). Seismotectonics
of the 2018 Northern Osaka M6.1 earthquake and its aftershocks: joint
movements on strike-slip and reverse faults in inland Japan, Earth,
Planets and Space, 71:34. [https://doi.org/10.1186/s40623-019-1016-8](https://doi.org/10.1186/s40623-019-1016-8)

## 2 TECHNICAL IMPLEMENTATION

Python or MATLAB, Matrix Methods, Cross-Platform (Windows, Linux, macOS)

*  Dual-language implementation: users can use either Python or MATLAB interchangeably
*  Robust ASCII input parser
*  Support for both relative and physical units (normalized, N·m, or dyn·cm)
*  High-quality figures and standard output ASCII text files

## 3 PACKAGE CONTENT

1. `maj_min_dc.py` - Main Python execution script for the Major and Minor decomposition
2. `maj_min_dc_plot.py` - Python script for plotting trinity of beach-balls (both Standalone or Library mode)
3. `maj_min_dc.m` - Main MATLAB execution script for the Major and Minor decomposition
4. `example_mt.txt` - Example of ASCII text file with input moment tensors
5. `requirements.txt` - Pip requirements file for automated installation of dependencies (Python)

## 4 RELEASE HISTORY (MAJOR VERSIONS)

*   **3.0 — Python Release** | December 2026
    *   Dual-Language Implementation: Complete transition from MATLAB to Python 3.9+ architecture.

*   **2.0 — Refactored Release** | April 2026
    *   Modernization: Fully ported to MATLAB R2020b+ with industry-standard directory structure
    *   UX/I-O: Robust ASCII parser, intuitive variable naming, and refined graphical reports

*   **1.3 — Initial Release** | March 2019
    *   Core implementation used by paper published in Earth, Planets and Space (Hallo et al., 2019)

## 5 REQUIREMENTS

Python: Version 3.9 or higher (tested on 3.9.23 - 3.14.4)

Python Libraries: matplotlib, numpy, obspy

Install Python dependencies via pip:

```bash
pip install -r requirements.txt
```

MATLAB: R2020b or higher (tested on R2023b and R2025b)

MATLAB Toolboxes: Codes do not require any additional Matlab Toolboxes.

## 6 USAGE

### 6.1. Python Execution

1. Prepare your `example_mt.txt` input ASCII file
2. Execute the main script: `python3 maj_min_dc.py`
3. Check the `results` directory for output figures and the ASCII text files

*  Optional: Set and run the python plotting tool: `python3 maj_min_dc_plot.py`

### 6.2. MATLAB Execution

1. Prepare your `example_mt.txt` input ASCII file
1. Open MATLAB
3. Run the main script: `maj_min_dc.m`
4. Check the `results_matlab` directory for output figures and the ASCII text files

### 6.3. Server Execution
If you run scripts on a server without a graphical user interface (e.g., Linux cluster, Docker container, or cloud instance):
* **Python:** Set `export MPLBACKEND=Agg` (Linux)  or `$env:MPLBACKEND="Agg"` (Windows) before execution
* **MATLAB:** Run with `matlab -nodisplay -nosplash -nodesktop -r "run('maj_min_dc.m'); exit;"`

## 7 EXAMPLE OUTPUT

This tool extracts Major and Minor sub-sources from a complex seismic source.
The trinity of beach-balls shows two sub-sources with their sum (complex source mechanism).
Results are automatically plotted and saved.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/trinity_MT_dark.png">
  <source media="(prefers-color-scheme: light)" srcset="img/trinity_MT_light.png">
  <img alt="Trinity of Beach-balls" src="img/trinity_MT_light.png">
</picture>

```text
# INPUT MT:
# Full MT (Harvard, scaled by 1e+17):
 1.100000   1.530000  -2.650000   0.260000   0.080000  -0.720000
# Full MT - ISO/CLVD/DC decomposition [%]:
  -0.24   -73.39    26.37
# ----------------------------------------------------
# DECOMPOSITION:
# Deviatoric MT (Harvard, scaled by 1e+17):
 1.106667   1.536667  -2.643333   0.260000   0.080000  -0.720000
# Major DC MT (Harvard, scaled by 1e+17):
 0.219212   1.443353  -1.662566   0.583364  -0.035697  -0.521606
# Minor DC MT (Harvard, scaled by 1e+17):
 0.887454   0.093313  -0.980768  -0.323364   0.115697  -0.198394
# Deviatoric MT - Strike/Dip/Rake [deg]:
 146.20    74.12    13.77
  52.36    76.76   163.68
# Major DC - Strike/Dip/Rake [deg]:
 146.20    74.12    13.77
  52.36    76.76   163.68
# Minor DC - Strike/Dip/Rake [deg]:
 350.54    50.34    62.51
 209.73    46.93   119.11
# Deviatoric MT - Scalar seismic moment ratio Major_DC/Minor_DC [-]:
0.63217  0.36783
# Full MT - Scalar seismic moment ratio ISO/Major_DC/Minor_DC [%]:
  -0.24    63.07    36.69
# ----------------------------------------------------
# Scalar seismic moments M0 (in input units):
# Full MT, Deviatoric MT, Major DC MT, Minor DC MT
2.7744e+17  2.7677e+17  1.7497e+17  1.0180e+17
```

## 8 COPYRIGHT

Copyright (C) 2017,2018,2026 Miroslav Hallo

This program is published under the GNU General Public License (GNU GPL).

This program is free software: you can modify it and/or redistribute it
or any derivative version under the terms of the GNU General Public
License as published by the Free Software Foundation, either version 3
of the License, or (at your option) any later version.

This code is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY. We would like to kindly ask you to acknowledge the authors
and don't remove their names from the code.

You should have received a copy of the GNU General Public License along
with this program. If not, see <http://www.gnu.org/licenses/>.

<a name="cite"></a>
## 9 CITE AS

If you use this tools suite, please cite both the original methodology papers (preferred) and the software version as follows:

### For the methodology and implementation:
> Hallo, M., Asano, K., Gallovic, F. (2017). Bayesian inference and interpretation of centroid moment tensors of the 2016 Kumamoto earthquake sequence, Kyushu, Japan. Earth, Planets and Space, 69:134. [https://doi.org/10.1186/s40623-017-0721-4](https://doi.org/10.1186/s40623-017-0721-4)

> Hallo, M., Oprsal, I., Asano, K., Gallovic, F. (2019). Seismotectonics of the 2018 Northern Osaka M6.1 earthquake and its aftershocks: joint movements on strike-slip and reverse faults in inland Japan. Earth, Planets and Space, 71:34. [https://doi.org/10.1186/s40623-019-1016-8](https://doi.org/10.1186/s40623-019-1016-8)

### For the specific software version:
> Hallo, M. (2026). Major and Minor decomposition of non-DC earthquake source (v3.1.2) [Software]. Zenodo. [https://doi.org/10.5281/zenodo.19342063](https://doi.org/10.5281/zenodo.19342063)
