"""A one-session localhost map for selecting a study boundary."""
import json
import secrets
import webbrowser
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path

import geopandas as gpd
from shapely.geometry import shape

from .district import study_boundary


def draw_boundary(open_browser=webbrowser.open):
    route = "/" + secrets.token_urlsafe(24) + "/"
    page = Path(__file__).with_name("boundary.html").read_bytes()

    class Handler(BaseHTTPRequestHandler):
        def reply(self, status, data, mime="text/plain; charset=utf-8"):
            self.send_response(status)
            self.send_header("Content-Type", mime)
            self.send_header("Content-Length", str(len(data)))
            self.send_header("Cache-Control", "no-store")
            self.send_header("Referrer-Policy", "strict-origin-when-cross-origin")
            self.end_headers()
            self.wfile.write(data)

        def do_GET(self):
            if self.path == route:
                self.reply(200, page, "text/html; charset=utf-8")
            else:
                self.reply(404, b"Unknown map session")

        def do_POST(self):
            if self.headers.get("Origin") != origin or self.path not in (route+"boundary", route+"cancel"):
                return self.reply(403, b"Unknown map session")
            if self.path.endswith("/cancel"):
                server.finished = True
                return self.reply(200, b"Selection cancelled")
            try:
                size = int(self.headers.get("Content-Length", 0))
                if not 0 < size <= 1024 * 1024:
                    raise ValueError("Invalid boundary size")
                geometry = shape(json.loads(self.rfile.read(size)))
                region = study_boundary(gpd.GeoDataFrame(geometry=[geometry], crs=4326))
            except Exception:
                return self.reply(400, b"Draw a polygon with at least three corners and no crossing edges.")
            server.region = region
            server.finished = True
            self.reply(200, b"Boundary received. Return to EUReCA to follow the download.")

        def log_message(self, *args):
            pass

    with HTTPServer(("127.0.0.1", 0), Handler) as server:
        server.finished = False
        server.region = None
        origin = f"http://127.0.0.1:{server.server_port}"
        print(f"Draw the study boundary at {origin}{route} (Ctrl+C to cancel).", flush=True)
        open_browser(origin + route)
        while not server.finished:
            server.handle_request()
        if server.region is None:
            raise ValueError("Boundary selection cancelled.")
        return server.region
