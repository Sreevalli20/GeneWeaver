"""Allow ``python -m geneware`` to launch the application.

By default this starts the GeneWeaver web application — a FastAPI
backend plus the React frontend built into ``geneware/static/``
(see ``web/`` for the frontend sources). Pass ``--textual`` for the
terminal dashboard. Subcommands (``parse``, ``scan``, ``bench``,
``analyze``, ``report``, ``gpu-status``) are forwarded to the
argparse CLI.

The app binds port 8000 by default. If the port is already in use
the launcher stops with a clear message instead of silently attaching
to a stale process; pass ``--port <N>`` to use another port.
"""

import os
import socket
import sys

_CLI_COMMANDS = {"parse", "scan", "bench", "analyze", "report",
                 "gpu-status", "--help", "-h"}
_DEFAULT_PORT = 8000


def _port_in_use(port: int) -> bool:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.settimeout(1.0)
        return sock.connect_ex(("127.0.0.1", port)) == 0


def _launch_server(port: int) -> int:
    if _port_in_use(port):
        print(
            f"Port {port} is already in use; cannot start GeneWeaver at "
            f"http://localhost:{port}. Use --port <N> for another port.",
            file=sys.stderr,
        )
        return 1
    try:
        import uvicorn
    except ImportError:
        print(
            "uvicorn is required for the web application. Install it with:\n"
            "    pip install -r requirements.txt",
            file=sys.stderr,
        )
        return 1
    url = f"http://localhost:{port}"
    print(f"Starting GeneWeaver at {url} …", flush=True)
    uvicorn.run("geneware.server:app", host="0.0.0.0", port=port)
    return 0


def main() -> int:
    argv = sys.argv[1:]
    if "--textual" in argv:
        from .app import main as textual_main
        return textual_main()
    if argv and argv[0] in _CLI_COMMANDS:
        from .cli import main as cli_main
        return cli_main(argv)
    port = int(os.environ.get("PORT", str(_DEFAULT_PORT)))
    if "--port" in argv:
        idx = argv.index("--port")
        try:
            port = int(argv[idx + 1])
        except (IndexError, ValueError):
            print("Usage: python -m geneware [--port N]", file=sys.stderr)
            return 2
    return _launch_server(port)


if __name__ == "__main__":
    sys.exit(main())
