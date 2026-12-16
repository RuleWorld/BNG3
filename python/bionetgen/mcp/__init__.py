"""Native BioNetGen 3 Scientific MCP Server package."""

from __future__ import annotations

from bionetgen.mcp.server import handle_jsonrpc_request, serve_stdio
from bionetgen.mcp.tools import TOOL_REGISTRY, dispatch_tool, list_tools
from bionetgen.mcp.validation import RETIRED_SOLVERS, validate_solver

__all__ = [
    "RETIRED_SOLVERS",
    "TOOL_REGISTRY",
    "dispatch_tool",
    "handle_jsonrpc_request",
    "list_tools",
    "serve_stdio",
    "validate_solver",
]
