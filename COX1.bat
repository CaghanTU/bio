@echo off
setlocal
cd /d "%~dp0" || exit /b 1
set "BASE=%CD%\.runtime\windows"
set "UV=%BASE%\uv-0.14.0.exe"
set "UV_PYTHON_INSTALL_DIR=%BASE%\python"
set "UV_PYTHON_BIN_DIR=%BASE%\bin"
set "UV_NO_PROGRESS=1"
set "PY=%BASE%\env\Scripts\python.exe"
if not exist "%BASE%" mkdir "%BASE%" || goto fail
if exist "%UV%" goto setup
echo Downloading the Python environment manager...
curl.exe -fL --retry 3 "https://github.com/astral-sh/uv/releases/download/0.14.0/uv-x86_64-pc-windows-msvc.zip" -o "%BASE%\uv.zip" || goto fail
powershell.exe -NoProfile -NonInteractive -Command "$ErrorActionPreference='Stop'; $zip=Join-Path $env:BASE 'uv.zip'; if ((Get-FileHash -LiteralPath $zip -Algorithm SHA256).Hash -ne '4599e5fcab7f4eb1c1524c2ead0a95f825971b5d32015cdc22477193b4b7e27f') {throw 'Download checksum mismatch'}; Expand-Archive -LiteralPath $zip -DestinationPath $env:BASE -Force; Move-Item -LiteralPath (Join-Path $env:BASE 'uv.exe') -Destination $env:UV -Force; Remove-Item -LiteralPath $zip" || goto fail
:setup
if not exist "%PY%" "%UV%" venv --python 3.12 "%BASE%\env" || goto fail
"%UV%" pip install --python "%PY%" --only-binary :all: -r requirements.txt || goto fail
"%PY%" -B -X utf8 arayuz.py %* || goto fail
exit /b 0
:fail
echo Setup failed. Check the error above and your internet connection.
if not defined CI pause
exit /b 1
