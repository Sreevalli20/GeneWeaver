"""Allow ``python -m geneware`` to launch the application.

By default this starts the GeneWeaver web workspace (FastAPI + static
SPA in ``geneware/static``). Pass ``--streamlit`` for the legacy
Streamlit dashboard or ``--textual`` for the terminal dashboard.
Subcommands (``parse``, ``scan``, ``bench``, ``analyze``, ``report``,
``gpu-status``) are forwarded to the argparse CLI.

The web app binds port 8501 by default. If the port is already in use
the launcher stops with a clear message instead of silently attaching
to a stale process; pass ``--port <N>`` to use another port.
"""

import hashlib
import json
import socket
import subprocess
import sys
import threading
import time
import urllib.request
import webbrowser
from pathlib import Path

_WEBAPP = Path(__file__).resolve().parent / "webapp.py"
_STATIC_DIR = Path(__file__).resolve().parent / "static"
_CLI_COMMANDS = {"parse", "scan", "bench", "analyze", "report",
                 "gpu-status", "--help", "-h"}
_DEFAULT_PORT = 8501


def _frontend_version() -> str:
    """Content hash for cache-busting the launched SPA URL."""
    digest = hashlib.sha256()
    for name in ("index.html", "styles.css", "app.js"):
        try:
            digest.update((_STATIC_DIR / name).read_bytes())
        except OSError:
            pass
    return digest.hexdigest()[:16]


def _port_in_use(port: int) -> bool:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.settimeout(1.0)
        return sock.connect_ex(("127.0.0.1", port)) == 0


def _is_http_app(port: int) -> bool:
    """True if something HTTP is already serving on ``port``."""
    for path in ("/api/system", "/healthz"):
        try:
            with urllib.request.urlopen(
                f"http://127.0.0.1:{port}{path}", timeout=2
            ) as resp:
                if resp.status == 200:
                    return True
        except Exception:
            continue
    return False


def _remote_frontend_version(port: int) -> str | None:
    """Frontend content hash reported by an existing GeneWeaver server."""
    try:
        with urllib.request.urlopen(
            f"http://127.0.0.1:{port}/api/system", timeout=2
        ) as resp:
            if resp.status != 200:
                return None
            return json.loads(resp.read()).get("frontend_version")
    except Exception:
        return None


def _open_browser_when_ready(url: str, port: int,
                             timeout: float = 30.0) -> None:
    """Wait for the API health endpoint, then open the URL.

    Runs in a daemon thread so it never blocks shutdown. If the server
    never becomes healthy the browser is simply not opened.
    """
    deadline = time.time() + timeout
    while time.time() < deadline:
        try:
            with urllib.request.urlopen(
                f"http://127.0.0.1:{port}/api/system", timeout=1
            ) as resp:
                if resp.status == 200:
                    break
        except Exception:
            time.sleep(0.4)
    else:
        return
    try:
        webbrowser.open(url)
    except Exception:
        pass


def _launch_server(port: int) -> int:
    url = f"http://localhost:{port}"
    local_version = _frontend_version()
    browser_url = f"{url}/?v={local_version}"
    if _port_in_use(port):
        remote_version = _remote_frontend_version(port)
        if remote_version == local_version:
            print(
                f"Port {port} is already serving the current GeneWeaver "
                f"app at {url}.\nOpening it in your browser.",
                file=sys.stderr,
            )
            webbrowser.open(browser_url)
        elif remote_version is not None:
            print(
                f"Port {port} is already serving a different GeneWeaver "
                f"frontend (running {remote_version}, local {local_version}).\n"
                "Stop that process first so the corrected interface is used, "
                f"or start another instance: python -m geneware --port {port + 1}",
                file=sys.stderr,
            )
        elif _is_http_app(port):
            print(
                f"Port {port} is already serving an app without matching "
                "GeneWeaver frontend metadata—likely a stale or unrelated "
                "process.\nStop it first so the corrected interface is used, "
                f"or start another instance: python -m geneware --port {port + 1}",
                file=sys.stderr,
            )
        else:
            print(
                f"Port {port} is already in use by another process, so "
                f"GeneWeaver cannot start at {url}.\n"
                f"Free the port or use another one: "
                f"python -m geneware --port {port + 1}",
                file=sys.stderr,
            )
        return 1

    import uvicorn
    from .server import app

    print(f"Starting GeneWeaver web workspace at {url} …", flush=True)
    print("The app will open in your browser automatically. "
          "Press Ctrl+C to stop.", flush=True)
    threading.Thread(
        target=_open_browser_when_ready, args=(browser_url, port), daemon=True
    ).start()
    config = uvicorn.Config(
        app, host="127.0.0.1", port=port, log_level="warning"
    )
    uvicorn.Server(config).run()
    return 0


def _launch_streamlit(port: int) -> int:
    url = f"http://localhost:{port}"
    if _port_in_use(port):
        print(
            f"Port {port} is already in use; cannot start Streamlit at "
            f"{url}. Use --port <N> for another port.",
            file=sys.stderr,
        )
        return 1
    cmd = [
        sys.executable, "-m", "streamlit", "run", str(_WEBAPP),
        "--server.headless", "true",
        "--server.port", str(port),
        "--browser.gatherUsageStats", "false",
    ]
    print(f"Starting GeneWeaver (Streamlit) at {url} …", flush=True)
    return subprocess.call(cmd)


def main() -> int:
    argv = sys.argv[1:]
    if "--textual" in argv:
        from .app import main as textual_main
        return textual_main()
    if "--streamlit" in argv:
        argv = [a for a in argv if a != "--streamlit"]
        port = _DEFAULT_PORT
        if "--port" in argv:
            idx = argv.index("--port")
            try:
                port = int(argv[idx + 1])
            except (IndexError, ValueError):
                print("Usage: python -m geneware [--port N]", file=sys.stderr)
                return 2
        return _launch_streamlit(port)
    if argv and argv[0] in _CLI_COMMANDS:
        from .cli import main as cli_main
        return cli_main(argv)
    port = _DEFAULT_PORT
    if "--port" in argv:
        idx = argv.index("--port")
        try:
            port = int(argv[idx + 1])
        except (IndexError, ValueError):
            print("Usage: python -m geneware [--port N]", file=sys.stderr)
            return 2
    # Default: the web workspace.
    return _launch_server(port)


if __name__ == "__main__":
    sys.exit(main())
