# AtomGrid Toolkit

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19405799.svg)](https://doi.org/10.5281/zenodo.19405799)

## English Introduction

A powerful post-processing tool for handling, analyzing, and converting 3D grid data in computational chemistry, with comprehensive support for various formats including DMol³ `.grd`, VASP `CHGCAR`, and Gaussian `.cube`.

The development background and applications of this tool are detailed in our research paper:

> Wang, X., Zhang, R., et al. (2026). Theoretical Insights into Pd and Sc-Decorated PtS₂ Monolayer for Strain-Tunable Sensing of Toxic Gases from LIB Thermal Runaway. DOI: [].

`AtomGrid Toolkit` is designed to address the interoperability challenges of volumetric data in the field of computational chemistry, particularly for users of DMol³. By providing robust format conversion and quantitative analysis capabilities, it bridges the data gap between DMol³ and other mainstream analysis and visualization software such as Bader, Critic2, VESTA, and VMD.

### Key Features

* **Arithmetic on Grid Data**: Supports addition and subtraction on volumetric data files, including `.grd`, VASP `CHGCAR`, and Gaussian `.cube` formats.
* **1D Profile Analysis**: Performs quantitative analyses along any lattice axis (x, y, z), including the calculation of plane-integrated charge density Δρ(z) and charge displacement curves ΔQ(z).
* **Universal Format Conversion**: Provides conversion between DMol³ `.grd`, VASP `CHGCAR`, and standard scalar-field Gaussian `.cube` formats.
* **Structural Information Integration**: Allows integration of atomic structural information from an external `.cif` file into the output `CHGCAR` or `.cube` files during conversion.
* **Geometric Robustness**: Supports non-orthogonal cells, with correct handling of unit conversions (Å/Bohr) and coordinate system definitions across different formats.

### Quick Start

```bash
# Ensure Python 3 and NumPy are installed
pip install numpy

# Run the toolkit
python AtomGrid_Toolkit.py
```

### Usage Example: CDD Analysis with DMol³

```
Step 1:  Run DMol3 for total system, fragment A, fragment B
         → total.grd, frag_A.grd, frag_B.grd

Step 2:  Choose [a], enter: total.grd-frag_A.grd-frag_B.grd
         → Provide structure.cif → Choose output format

Step 3:  Visualize the .cube output in VESTA or VMD

Step 4:  Choose [b], enter: CDD_result.grd z
         → Plot the .dat file for publication figures
```

### Output Columns (Function [b])

| Column | Name | Unit | Description |
|--------|------|------|-------------|
| 1 | Position | L | Coordinate along the axis |
| 2 | LineDensity | e/L | Plane-integrated charge density, Δρ(z) |
| 3 | ChargeDisplacement | e | Cumulative charge transfer, ΔQ(z) |
| 4 | rho_avg | e/L³ | Plane-averaged volumetric density |
| 5 | n_slice | e | Total charge in each slab |
| 6 | n_per_S | e/L² | Surface charge density per slab |

Where L = Å or Bohr, depending on user selection.

---

## 中文介绍

一个功能强大的后处理工具，用于处理、分析和转换计算化学中的三维网格数据，全面支持 DMol³ `.grd`、VASP `CHGCAR` 和 Gaussian `.cube` 等多种格式。

该工具的开发背景和应用已在我们的研究论文中详细介绍：

> Wang, X., Zhang, R., et al. (2026). Theoretical Insights into Pd and Sc-Decorated PtS₂ Monolayer for Strain-Tunable Sensing of Toxic Gases from LIB Thermal Runaway. DOI: [].

`AtomGrid Toolkit` 旨在解决计算化学领域，特别是 DMol³ 用户面临的体数据（volumetric data）互操作性挑战。它通过提供稳健的格式转换和定量分析功能，打通了 DMol³ 与 Bader、Critic2、VESTA、VMD 等主流分析和可视化软件之间的数据壁垒。

### 主要功能

* **网格数据计算**：支持对体积数据文件（`.grd`、VASP `CHGCAR` 和 Gaussian `.cube`）进行加减运算。
* **一维曲线分析**：可沿任意晶格轴（x, y, z）进行定量分析，包括平面积分电荷密度 Δρ(z) 和电荷位移曲线 ΔQ(z)。
* **通用格式转换**：在 DMol³ 输出的非标准 `.grd` 格式、VASP `CHGCAR` 和 Gaussian `.cube` 格式之间进行相互转换。
* **结构信息整合**：在转换过程中，可以从外部 `.cif` 文件读入原子结构信息，并将其整合到输出的 `CHGCAR` 或 `.cube` 文件中。
* **几何鲁棒性**：支持非正交晶胞，并能正确处理不同格式间的单位换算（Å/Bohr）和坐标系定义。

### 安装与运行

```bash
# 确保已安装 Python 3 和 NumPy
pip install numpy

# 运行工具
python AtomGrid_Toolkit.py
```

---

## Requirements

* Python ≥ 3.8
* NumPy ≥ 1.20

## Citation

If you use this tool in your research, please cite our paper:

> Wang, X., Zhang, R., et al. Theoretical Insights into Pd and Sc-Decorated PtS₂ Monolayer for Strain-Tunable Sensing of Toxic Gases from LIB Thermal Runaway. *Journal Name*, 2026. DOI: [Pending]

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.
