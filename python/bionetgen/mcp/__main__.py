"""CLI entrypoint for `python -m bionetgen.mcp`."""

from __future__ import annotations

import argparse

from bionetgen.mcp.server import serve_stdio


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="BioNetGen 3 Scientific MCP Server (stdio)"
    )
    parser.add_argument(
        "--profile",
        choices=["stable", "full"],
        default="full",
        help="Tool profile to expose over MCP (default: full)",
    )
    args = parser.parse_args(argv)
    serve_stdio(profile=args.profile)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
