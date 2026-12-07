#!/usr/bin/env bash
# Build FragmentMapper.app and FragmentMapper-<version>-<arch>.dmg on macOS.
set -euo pipefail

cd "$(dirname "$0")/.."
VERSION="0.2.1"
ARCH="$(uname -m)"

if ! lipo -info /bin/ls >/dev/null 2>&1; then
    echo "ERROR: macOS Xcode license has not been accepted yet (required by PyInstaller's lipo tool)."
    echo "Please run once in Terminal:  sudo xcodebuild -license accept"
    exit 1
fi

PYTHON_BIN="${PYTHON_BIN:-python3}"
if [ -x ".venv/bin/python" ]; then
    PYTHON_BIN=".venv/bin/python"
fi

echo "==> Generating application icons..."
"$PYTHON_BIN" packaging/make_icons.py

echo "==> Ensuring PyInstaller is installed..."
if ! "$PYTHON_BIN" -c "import PyInstaller" >/dev/null 2>&1; then
    "$PYTHON_BIN" -m pip install -q "pyinstaller>=6.6" || uv pip install --python "$PYTHON_BIN" "pyinstaller>=6.6"
fi

echo "==> Building FragmentMapper.app bundle..."
export PYINSTALLER_CONFIG_DIR="$PWD/build/.pyinstaller_cache"
mkdir -p "$PYINSTALLER_CONFIG_DIR"
"$PYTHON_BIN" -m PyInstaller packaging/fragmentmapper.spec --noconfirm --clean

echo "==> Packaging macOS .dmg installer..."
DMG_STAGE="$(mktemp -d)"
cp -R "dist/FragmentMapper.app" "$DMG_STAGE/"
ln -s /Applications "$DMG_STAGE/Applications"
ICON_ICNS="$PWD/packaging/icon.icns"
if [ -f "$ICON_ICNS" ]; then
    cp "$ICON_ICNS" "$DMG_STAGE/.VolumeIcon.icns"
    if command -v SetFile >/dev/null 2>&1; then
        SetFile -a C "$DMG_STAGE" || true
    fi
fi

DMG_OUT="dist/FragmentMapper-${VERSION}-macos-${ARCH}.dmg"
rm -f "$DMG_OUT"
hdiutil create -volname "FragmentMapper" -srcfolder "$DMG_STAGE" -ov -format UDZO "$DMG_OUT"
rm -rf "$DMG_STAGE"

# Apply the FragmentMapper icon to the .dmg file itself in Finder
if [ -f "$ICON_ICNS" ]; then
    osascript -l JavaScript -e '
        ObjC.import("AppKit");
        var icon = $.NSImage.alloc.initWithContentsOfFile("'"$ICON_ICNS"'");
        $.NSWorkspace.sharedWorkspace.setIconForFileOptions(icon, "'"$PWD/$DMG_OUT"'", 0);
    ' >/dev/null 2>&1 || true
fi

echo "==> Done! Installer written to: $DMG_OUT"
