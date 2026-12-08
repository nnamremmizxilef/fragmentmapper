# Third-Party Notices and License Compliance

FragmentMapper is copyright (c) 2026 Felix Zimmermann and licensed under the MIT License (see `LICENSE`).

FragmentMapper uses and (in standalone binary installers) bundles the following third-party open-source libraries. Full license texts and source-code access details are summarized below.

## Runtime Dependencies

### PySide6 / Qt for Python (LGPLv3)
- **Project:** The Qt Company — Qt 6 / PySide6 (<https://www.qt.io/qt-for-python>)
- **License:** GNU Lesser General Public License version 3 (LGPLv3) / GPLv2 / GPLv3
- **Compliance notes for standalone installers:**
  - FragmentMapper dynamically links against unmodified PySide6 / Qt 6 shared libraries (`*.dll`, `*.dylib`, `*.so`).
  - Standalone distributions ship PySide6/Qt as separate dynamically loaded shared libraries (never statically linked into FragmentMapper), enabling end users to replace or relink the Qt/PySide6 shared libraries in accordance with LGPLv3 Section 4(d).
  - Source code for FragmentMapper is published under the MIT License at <https://github.com/nnamremmizxilef/fragmentmapper>, and corresponding Qt / PySide6 source archives are available from <https://download.qt.io/official_releases/QtForPython/>.

### PyQtGraph (MIT)
- **Project:** PyQtGraph Developers (<https://www.pyqtgraph.org/>)
- **License:** MIT License

### NumPy (BSD-3-Clause)
- **Project:** NumPy Developers (<https://numpy.org/>)
- **License:** 3-Clause BSD License

### SciPy (BSD-3-Clause)
- **Project:** SciPy Developers (<https://scipy.org/>)
- **License:** 3-Clause BSD License

## Build, Packaging, and Optional Benchmark Dependencies

### Pillow (MIT-CMU / HPND)
- **Project:** Python Imaging Library (Pillow) (<https://python-pillow.org/>)
- **License:** MIT-CMU License (used for application icon generation and documentation figures)

### PyInstaller (GPLv2 with Bootloader Exception)
- **Project:** PyInstaller Development Team (<https://pyinstaller.org/>)
- **License:** GPLv2 with special exception allowing bundling of non-GPL Python applications (used only at build time to create standalone bundles)

### Matplotlib (PSF-based)
- **Project:** Matplotlib Development Team (<https://matplotlib.org/>)
- **License:** Matplotlib License (optional, used only for generating validation benchmark figures in `benchmarks/`)
