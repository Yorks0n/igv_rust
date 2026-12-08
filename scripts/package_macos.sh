#!/usr/bin/env bash
set -euo pipefail

# Package IGV-Rust into a signed (and optionally notarized) macOS .app and .dmg
# Usage:
#   SIGN_IDENTITY="Developer ID Application: ..." NOTARY_PROFILE="my-notary" ./scripts/package_macos.sh

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
APP_NAME="IGV-Rust"
BIN_NAME="igv-rust"
VERSION="$(awk -F '"' '/^version[[:space:]]*=/ {print $2; exit}' "$ROOT_DIR/Cargo.toml")"
ARCH="$(uname -m)"
DIST_DIR="$ROOT_DIR/dist"
APP_BUNDLE="$DIST_DIR/${APP_NAME}.app"
DMG_STAGING="$DIST_DIR/dmg_staging"
DMG_PATH="$DIST_DIR/${APP_NAME}-${VERSION}-macOS-${ARCH}.dmg"

SIGN_IDENTITY="${SIGN_IDENTITY:-}"
NOTARY_PROFILE="${NOTARY_PROFILE:-}"

echo "==> Building release binary ($VERSION / $ARCH)..."
cd "$ROOT_DIR"
cargo build --release

echo "==> Assembling $APP_BUNDLE..."
rm -rf "$APP_BUNDLE" "$DMG_STAGING" "$DMG_PATH"
mkdir -p "$APP_BUNDLE/Contents/MacOS" "$APP_BUNDLE/Contents/Resources"

cp "$ROOT_DIR/target/release/$BIN_NAME" "$APP_BUNDLE/Contents/MacOS/$BIN_NAME"
chmod +x "$APP_BUNDLE/Contents/MacOS/$BIN_NAME"
cp "$ROOT_DIR/macos/Info.plist" "$APP_BUNDLE/Contents/Info.plist"
cp "$ROOT_DIR/assets/AppIcon.icns" "$APP_BUNDLE/Contents/Resources/AppIcon.icns"

# Sync version from Cargo.toml into Info.plist
/usr/libexec/PlistBuddy -c "Set :CFBundleShortVersionString $VERSION" "$APP_BUNDLE/Contents/Info.plist"

if [[ -n "$SIGN_IDENTITY" ]]; then
    echo "==> Signing $APP_BUNDLE with '$SIGN_IDENTITY' (Hardened Runtime)..."
    codesign --force --deep --options runtime --timestamp \
        --entitlements "$ROOT_DIR/macos/entitlements.plist" \
        --sign "$SIGN_IDENTITY" \
        "$APP_BUNDLE"
    codesign --verify --deep --strict --verbose=2 "$APP_BUNDLE"
else
    echo "==> No SIGN_IDENTITY provided; applying ad-hoc signature..."
    codesign --force --deep --sign - "$APP_BUNDLE"
fi

echo "==> Creating DMG installer at $DMG_PATH..."
mkdir -p "$DMG_STAGING"
cp -R "$APP_BUNDLE" "$DMG_STAGING/"
ln -s /Applications "$DMG_STAGING/Applications"

hdiutil create \
    -volname "$APP_NAME $VERSION" \
    -srcfolder "$DMG_STAGING" \
    -ov -format UDZO \
    "$DMG_PATH"

rm -rf "$DMG_STAGING"

if [[ -n "$SIGN_IDENTITY" ]]; then
    echo "==> Signing DMG with '$SIGN_IDENTITY'..."
    codesign --force --timestamp --sign "$SIGN_IDENTITY" "$DMG_PATH"
    codesign --verify --verbose=2 "$DMG_PATH"
fi

if [[ -n "$NOTARY_PROFILE" ]]; then
    echo "==> Submitting $DMG_PATH for Apple Notarization (profile: $NOTARY_PROFILE)..."
    xcrun notarytool submit "$DMG_PATH" --keychain-profile "$NOTARY_PROFILE" --wait
    echo "==> Stapling notarization ticket..."
    xcrun stapler staple "$DMG_PATH"
    xcrun stapler validate "$DMG_PATH"
    echo "==> Gatekeeper assessment..."
    spctl -a -t open --context context:primary-signature -v "$DMG_PATH"
fi

echo "==> Done!"
echo "    App Bundle: $APP_BUNDLE"
echo "    DMG Image : $DMG_PATH"
