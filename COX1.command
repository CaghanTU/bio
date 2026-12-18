#!/bin/bash
set -eu
cd "$(dirname "$0")"
trap 'echo "Setup failed. Check the error above and your internet connection."; if [ -t 0 ]; then read -rp "Press Return to exit." _; fi' ERR
case "$(uname -m)" in
  arm64) arch=aarch64; digest=9f29a3f22aff771cb5695eb5e3f77e359177e6d09ea0278b0aa3928ec6b63fb1 ;;
  x86_64) arch=x86_64; digest=07fdb9ee2c47f75a690aa112499a47795d16f4d4c6003e1fb039d129a7f75f45 ;;
  *) echo "Unsupported Mac architecture."; exit 1 ;;
esac
base="$PWD/.runtime/mac-$arch"
mkdir -p "$base"
uv="$base/uv-0.14.0"
if [ ! -x "$uv" ]; then
  echo "Downloading the Python environment manager..."
  pkg="uv-$arch-apple-darwin"
  curl -fL --retry 3 "https://github.com/astral-sh/uv/releases/download/0.14.0/$pkg.tar.gz" -o "$base/uv.tar.gz"
  echo "$digest  $base/uv.tar.gz" | shasum -a 256 -c -
  tar -xzf "$base/uv.tar.gz" -C "$base" --strip-components 1 "$pkg/uv"
  mv "$base/uv" "$uv"
  rm "$base/uv.tar.gz"
fi
export UV_PYTHON_INSTALL_DIR="$base/python" UV_PYTHON_BIN_DIR="$base/bin"
export UV_NO_PROGRESS=1
python="$base/env/bin/python"
if [ ! -x "$python" ]; then
  "$uv" venv --python 3.12 "$base/env"
fi
"$uv" pip install --python "$python" --only-binary :all: -r requirements.txt
"$python" -B -X utf8 arayuz.py "$@"
