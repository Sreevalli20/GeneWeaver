"""Allow ``python -m geneware`` to launch the application.

By default this starts the GeneWeaver Streamlit application
(``geneware/webapp.py``). Pass ``--textual`` for the terminal dashboard.
Subcommands (``parse``, ``scan``, ``bench``, ``analyze``, ``report``,
``gpu-status``) are forwarded to the argparse CLI.

The app binds port 8501 by default. If the port is already in use
the launcher stops with a clear message instead of silently attaching
to a stale process; pass ``--port <N>`` to use another port.
"""

import socket
import subprocess
import sys
from pathlib import Path

_WEBAPP = Path(__file__).resolve().parent / "webapp.py"
_CLI_COMMANDS = {"parse", "scan", "bench", "analyze", "report",
                 "gpu-status", "--help", "-h"}
_DEFAULT_PORT = 8501


def _port_in_use(port: int) -> bool:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.settimeout(1.0)
        return sock.connect_ex(("127.0.0.1", port)) == 0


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
    # Default: the Streamlit customer application.
    return _launch_streamlit(port)


if __name__ == "__main__":
    sys.exit(main())
