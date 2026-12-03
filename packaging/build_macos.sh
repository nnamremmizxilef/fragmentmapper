#!/usr/bin/env bash
# Build FragmentMapper.app and FragmentMapper-<version>-<arch>.dmg on macOS.
set -euo pipefail

cd "$(dirname "$0")/.."
VERSION="0.1.0"
ARCH="$(uname -m)"

PYTHON_BIN="${PYTHON_BIN:-python3}"
if [ -x ".venv/bin/python" ]; then
    PYTHON_BIN=".venv/bin/python"
fi

echo "==> Generating application icons..."
"$PYTHON_BIN" packaging/make_icons.py

echo "==> Ensuring PyInstaller is installed..."
"$PYTHON_BIN" -m pip install -q "pyinstaller>=6.6" || uv pip install --python "$PYTHON_BIN" "pyinstaller>=6.6"

echo "==> Building FragmentMapper.app bundle..."
"$PYTHON_BIN" -m PyInstaller packaging/fragmentmapper.spec --noconfirm --clean

echo "==> Packaging macOS .dmg installer..."
DMG_STAGE="$(mktemp -d)"
cp -R "dist/FragmentMapper.app" "$DMG_STAGE/"
ln -s /Applications "$DMG_STAGE/Applications"

DMG_OUT="dist/FragmentMapper-${VERSION}-macos-${ARCH}.dmg"
rm -f "$DMG_OUT"
hdiutil create -volname "FragmentMapper" -srcfolder "$DMG_STAGE" -ov -format UDZO "$DMG_OUT"
rm -rf "$DMG_STAGE"

echo "==> Done! Installer written to: $DMG_OUT"
