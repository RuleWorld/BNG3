"""Vulture whitelist for dynamic, CLI, MCP, and entry-point symbols.

Used by:
    vulture python/bionetgen tools/vulture_whitelist.py --min-confidence 80 \
        --exclude "python/bionetgen/assets,python/bionetgen/atomizer"
"""

# Public CLI entry point declared in pyproject.toml [project.scripts]
from bionetgen.cli import main

_ = main
