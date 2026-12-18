"""Serve the COX1 dashboard on the loopback interface."""

import argparse
import json
from pathlib import Path
import re
import secrets
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlsplit


ROOT = Path(__file__).resolve().parent
STATIC = {"/": "index.html", "/ui.css": "ui.css", "/ui.js": "ui.js", "/portraits.svg": "portraits.svg"}
STATIC.update({"/live.js": "live.js", "/experiments.js": "experiments.js", "/live.css": "live.css"})
MIME = {".html": "text/html", ".css": "text/css", ".js": "text/javascript",
        ".svg": "image/svg+xml", ".csv": "text/csv", ".tsv": "text/tab-separated-values",
        ".png": "image/png", ".txt": "text/plain"}
TOKEN = secrets.token_urlsafe(24)


class Handler(BaseHTTPRequestHandler):
    def send_bytes(self, content, media, status=200, attachment=None):
        self.send_response(status)
        self.send_header("Content-Type", media)
        self.send_header("Content-Length", str(len(content)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Content-Security-Policy", "default-src 'self'; img-src 'self' data:; style-src 'self' 'unsafe-inline'; frame-ancestors 'none'; base-uri 'none'; object-src 'none'")
        if attachment:
            self.send_header("Content-Disposition", f'attachment; filename="{attachment}"')
        self.end_headers()
        self.wfile.write(content)

    def respond(self, obj, status=200):
        self.send_bytes(json.dumps(obj, ensure_ascii=False).encode(), "application/json", status)

    def check_host(self):
        return self.headers.get("Host") == f"127.0.0.1:{self.server.server_port}"

    def do_GET(self):
        if not self.check_host():
            return self.send_error(403)
        path = urlsplit(self.path).path
        if (path == "/study/Jackson2020_SupplementaryMaterial.pdf"
                or re.fullmatch(r"/study/page[1-6]\.png", path)):
            file = ROOT / "data" / "study" / Path(path).name
            try:
                media = "application/pdf" if file.suffix == ".pdf" else "image/png"
                return self.send_bytes(file.read_bytes(), media)
            except OSError:
                return self.send_error(404)
        if path in ("/study/records.csv", "/study/COX1.fasta"):
            file = ROOT / "data" / "study" / Path(path).name
            try:
                return self.send_bytes(file.read_bytes(), MIME.get(file.suffix, "text/plain"), attachment=file.name)
            except OSError:
                return self.send_error(404)
        if path == "/api/study":
            try:
                from src.live_demo import choices
                return self.respond({"samples": choices(), "token": TOKEN})
            except (ImportError, OSError, KeyError, ValueError) as exc:
                return self.respond({"error": str(exc)}, 503)
        if path not in STATIC:
            return self.send_error(404)
        file = ROOT / "web" / STATIC[path]
        try:
            content = file.read_bytes()
        except OSError:
            return self.send_error(404)
        self.send_bytes(content, MIME[file.suffix])

    def do_POST(self):
        if self.path not in ("/api/compare", "/api/experiments"):
            return self.send_error(404)
        if (not self.check_host() or self.headers.get("X-COX1-Token") != TOKEN
                or self.headers.get("Origin") != f"http://{self.headers.get('Host')}"):
            return self.respond({"error": "Refresh the page and try again."}, 403)
        try:
            from src.live_demo import compare, experiment_sweeps
            size = int(self.headers.get("Content-Length", 0))
            if not 0 < size <= 2048 or self.headers.get_content_type() != "application/json":
                raise ValueError("Invalid comparison request.")
            payload = json.loads(self.rfile.read(size))
            calculate = {"/api/compare": compare,
                         "/api/experiments": experiment_sweeps}[self.path]
            result = calculate(payload)
        except (ValueError, TypeError, KeyError, OverflowError) as exc:
            return self.respond({"error": str(exc)}, 400)
        except (ImportError, OSError) as exc:
            return self.respond({"error": str(exc)}, 503)
        try:
            return self.respond(result)
        except (BrokenPipeError, ConnectionResetError):
            return


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=4610)
    parser.add_argument("--no-browser", action="store_true")
    parser.add_argument("--check", action="store_true", help="Verify setup and exit")
    args = parser.parse_args()
    from src.runtime import ensure_blast
    from src.live_demo import choices, compare
    ensure_blast()
    samples = choices()
    if args.check:
        import unittest
        from itertools import combinations
        for a, b in combinations(("AP008299.1", "HM068570.1", "KF914214.1"), 2):
            result = compare(dict(a=a, b=b, window="full", match=2, mismatch=-1,
                                  word=11, evalue=10, gap=-2))
            if not result["hits"]:
                raise RuntimeError(result.get("blastError", "No BLAST hits for default pair"))
            print(a, b, "global identity", round(result["global"]["identity_percent"], 3))
        print(len(samples), "sequences loaded")
        suite = unittest.defaultTestLoader.discover(str(ROOT / "tests"))
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise SystemExit(1)
        return
    try:
        server = ThreadingHTTPServer(("127.0.0.1", args.port), Handler)
    except OSError:
        if args.port != 4610:
            raise
        server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    with server:
        url = f"http://127.0.0.1:{server.server_port}/"
        print(f"COX1 Lab  •  {url}\nPress Ctrl+C to stop the server", flush=True)
        if not args.no_browser:
            webbrowser.open(url)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass


if __name__ == "__main__":
    main()
