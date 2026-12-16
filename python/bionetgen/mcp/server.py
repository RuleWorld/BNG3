"""Pure-stdlib JSON-RPC 2.0 stdio transport for the BNG3 MCP server.

Supports both `@modelcontextprotocol/sdk` newline-delimited JSON-RPC framing
and LSP-style `Content-Length` framing cleanly on stdin/stdout.
"""

from __future__ import annotations

import json
import sys
from typing import Any, BinaryIO, Dict, Optional, Tuple

from bionetgen.mcp.tools import dispatch_tool, list_tools

PROTOCOL_VERSION = "2024-11-05"
SERVER_INFO = {"name": "bionetgen-mcp", "version": "3.0.0a1"}


def _read_message(stream: BinaryIO) -> Optional[Tuple[Dict[str, Any], str]]:
    """Read one JSON-RPC message; returns (payload, framing_mode) or None on EOF."""
    while True:
        first_line = stream.readline()
        if not first_line:
            return None
        stripped = first_line.strip()
        if not stripped:
            continue
        if stripped.startswith(b"{"):
            return json.loads(stripped.decode("utf-8")), "newline"

        # Content-Length header framing
        headers: Dict[str, str] = {}
        line = first_line
        while line and line.strip():
            decoded = line.decode("ascii", errors="replace").strip()
            if ":" in decoded:
                k, v = decoded.split(":", 1)
                headers[k.strip().lower()] = v.strip()
            line = stream.readline()
        if "content-length" not in headers:
            continue
        length = int(headers["content-length"])
        body = stream.read(length)
        if not body:
            return None
        return json.loads(body.decode("utf-8")), "content-length"


def _write_message(stream: BinaryIO, payload: Dict[str, Any], framing: str) -> None:
    """Write one JSON-RPC response using the detected framing mode."""
    encoded = json.dumps(payload).encode("utf-8")
    if framing == "content-length":
        header = f"Content-Length: {len(encoded)}\r\n\r\n".encode("ascii")
        stream.write(header)
        stream.write(encoded)
    else:
        stream.write(encoded + b"\n")
    stream.flush()


def handle_jsonrpc_request(
    request: Dict[str, Any], profile: str = "full"
) -> Optional[Dict[str, Any]]:
    """Process one JSON-RPC 2.0 request dict and return response dict (or None for notifications)."""
    req_id = request.get("id")
    method = request.get("method")
    params = request.get("params") or {}

    if method == "notifications/initialized" or req_id is None:
        return None

    try:
        if method == "initialize":
            result = {
                "protocolVersion": PROTOCOL_VERSION,
                "capabilities": {"tools": {"listChanged": False}},
                "serverInfo": SERVER_INFO,
            }
        elif method == "ping":
            result = {}
        elif method == "tools/list":
            result = {"tools": list_tools(profile=profile)}
        elif method == "tools/call":
            tool_name = str(params.get("name") or "")
            tool_args = params.get("arguments") or {}
            try:
                tool_output = dispatch_tool(tool_name, tool_args)
                result = {
                    "content": [{"type": "text", "text": json.dumps(tool_output)}],
                    "structuredContent": tool_output,
                    "isError": False,
                }
            except Exception as exc:
                err_payload = {"error": str(exc), "tool": tool_name}
                result = {
                    "content": [{"type": "text", "text": json.dumps(err_payload)}],
                    "structuredContent": err_payload,
                    "isError": True,
                }
        else:
            return {
                "jsonrpc": "2.0",
                "id": req_id,
                "error": {"code": -32601, "message": f"Method not found: {method}"},
            }
        return {"jsonrpc": "2.0", "id": req_id, "result": result}
    except Exception as exc:
        return {
            "jsonrpc": "2.0",
            "id": req_id,
            "error": {"code": -32603, "message": str(exc)},
        }


def serve_stdio(
    in_stream: Optional[BinaryIO] = None,
    out_stream: Optional[BinaryIO] = None,
    profile: str = "full",
) -> None:
    """Run the MCP JSON-RPC 2.0 server loop over stdio."""
    reader = in_stream if in_stream is not None else sys.stdin.buffer
    writer = out_stream if out_stream is not None else sys.stdout.buffer
    while True:
        item = _read_message(reader)
        if item is None:
            break
        request, framing = item
        response = handle_jsonrpc_request(request, profile=profile)
        if response is not None:
            _write_message(writer, response, framing)
