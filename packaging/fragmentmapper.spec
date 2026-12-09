# PyInstaller spec: builds FragmentMapper.app (macOS) or FragmentMapper/ (Windows, Linux).
# Run from the repository root:
#   pyinstaller packaging/fragmentmapper.spec --noconfirm
import os
import sys

ROOT = os.path.abspath(os.path.join(SPECPATH, ".."))
icon_file = os.path.join(ROOT, "packaging", "icon.icns" if sys.platform == "darwin" else "icon.ico")

a = Analysis(
    [os.path.join(ROOT, "packaging", "launch.py")],
    pathex=[ROOT],
    datas=[
        (os.path.join(ROOT, "fragmentmapper", "resources"), "fragmentmapper/resources"),
        (os.path.join(ROOT, "LICENSE"), "."),
        (os.path.join(ROOT, "THIRD_PARTY_NOTICES.md"), "."),
    ],
    hiddenimports=[
        "scipy.signal",
        "scipy.ndimage",
        "scipy.interpolate",
        "PySide6.QtPrintSupport",
        "PySide6.QtSvg",
    ],
    excludes=[
        "tkinter",
        "matplotlib",
        "PyQt5",
        "PyQt6",
        "PySide2",
        "IPython",
        "pytest",
        # Unused Qt modules (keeps standalone installer bundle compact)
        "PySide6.QtWebEngineCore",
        "PySide6.QtWebEngineWidgets",
        "PySide6.QtWebEngineQuick",
        "PySide6.QtWebChannel",
        "PySide6.QtWebSockets",
        "PySide6.QtQuick",
        "PySide6.QtQuick3D",
        "PySide6.QtQuickWidgets",
        "PySide6.QtQml",
        "PySide6.Qt3DCore",
        "PySide6.Qt3DRender",
        "PySide6.QtMultimedia",
        "PySide6.QtMultimediaWidgets",
        "PySide6.QtCharts",
        "PySide6.QtDataVisualization",
        "PySide6.QtGraphs",
        "PySide6.QtPdf",
        "PySide6.QtPdfWidgets",
        "PySide6.QtBluetooth",
        "PySide6.QtNfc",
        "PySide6.QtPositioning",
        "PySide6.QtLocation",
        "PySide6.QtSensors",
        "PySide6.QtSerialPort",
        "PySide6.QtRemoteObjects",
        "PySide6.QtScxml",
        "PySide6.QtSql",
        "PySide6.QtTextToSpeech",
        "PySide6.QtDesigner",
        "PySide6.QtHelp",
        "PySide6.QtSpatialAudio",
        "PySide6.QtHttpServer",
    ],
)

pyz = PYZ(a.pure)
exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="FragmentMapper",
    console=False,
    icon=icon_file,
    upx=False,
)
coll = COLLECT(exe, a.binaries, a.datas, name="FragmentMapper", upx=False)

if sys.platform == "darwin":
    app = BUNDLE(
        coll,
        name="FragmentMapper.app",
        icon=icon_file,
        bundle_identifier="io.github.nnamremmizxilef.fragmentmapper",
        info_plist={
            "CFBundleName": "FragmentMapper",
            "CFBundleDisplayName": "FragmentMapper",
            "CFBundleShortVersionString": "0.4.1",
            "NSHighResolutionCapable": True,
            "CFBundleDocumentTypes": [
                {
                    "CFBundleTypeName": "Capillary Electrophoresis Trace File",
                    "CFBundleTypeExtensions": ["fsa", "hid"],
                    "CFBundleTypeRole": "Viewer",
                }
            ],
        },
    )
