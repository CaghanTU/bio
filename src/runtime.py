"""Install only blastn and its runtime files from a verified NCBI archive."""
import hashlib
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile

from src.blast_comparison import BLAST_ENVIRONMENT, resolve_blast_executable

VERSION = "2.17.0"
ARCHIVES = {
    "x64-win64": "ccde8788641e8f4137536aaadedfeac2f3599dbbc6166e701b5d89d19fa79038",
    "aarch64-macosx": "8d6739fa133107bce91dbb6b143ec993c9983416244fe502f9c36d585850dc00",
    "x64-macosx": "0f4cc34dec108ac92a55df676365ce6751171f8377d195c13ee2f59f5e01770c",
}


def install_blast():
    if sys.platform == "win32":
        target = "x64-win64"
        binary = "blastn.exe"
    elif sys.platform == "darwin":
        target = "aarch64-macosx" if platform.machine() == "arm64" else "x64-macosx"
        binary = "blastn"
    else:
        raise RuntimeError("Install BLAST+ and set BLASTN_PATH to the blastn executable.")
    package = f"ncbi-blast-{VERSION}+"
    root = Path(__file__).resolve().parents[1] / ".runtime"
    dest = root / f"{package}-{target}"
    if (dest / binary).is_file():
        return dest / binary
    url = f"https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/{VERSION}/{dest.name}.tar.gz"
    print(f"Downloading NCBI BLAST+ {VERSION} for {target} (one time)...", flush=True)
    root.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        archive = Path(tmp) / "blast.tar.gz"
        subprocess.run(["curl.exe" if sys.platform=="win32" else "/usr/bin/curl",
                        "-fL", "--retry", "3", "--connect-timeout", "30", "--progress-bar",
                        "--proto", "=https", url, "-o", str(archive)], check=True)
        with archive.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != ARCHIVES[target]:
                raise ValueError("BLAST+ archive checksum mismatch. Please retry.")
        stage = Path(tmp) / "files"
        stage.mkdir()
        with tarfile.open(archive, "r:gz") as bundle:
            for member in bundle:
                name = Path(member.name).name
                if member.name not in (f"{package}/LICENSE", f"{package}/bin/{binary}",
                                       f"{package}/bin/{binary}.manifest") and not (
                        member.name == f"{package}/bin/{name}" and name.endswith(".dll")):
                    continue
                if not member.isfile():
                    raise ValueError("Invalid archive member")
                with bundle.extractfile(member) as src, (stage/name).open("wb") as out:
                    shutil.copyfileobj(src, out)
        (stage / binary).chmod(0o755)
        stage.rename(dest)
    return dest / binary


def ensure_blast():
    try:
        executable = resolve_blast_executable()
    except ValueError:
        if os.environ.get("BLASTN_PATH"):
            raise
        executable = install_blast()
    version = subprocess.check_output([str(executable), "-version"], text=True, timeout=20,
                                      env={**os.environ, **BLAST_ENVIRONMENT})
    if not version.startswith("blastn:"):
        raise ValueError("Please check BLASTN_PATH.")
    os.environ["BLASTN_PATH"] = str(executable)
    print(version.splitlines()[0], flush=True)
