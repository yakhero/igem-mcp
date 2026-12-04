"""Smoke test: the server starts over stdio, lists its tools, and executes an
offline tool end-to-end through the real MCP protocol.
"""

import sys

import pytest
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client

EXPECTED = {
    "igem_get_part",
    "igem_search_parts",
    "igem_get_composition",
    "igem_get_authors",
    "igem_find_twins",
    "igem_check_standards",
    "igem_screen_sequence",
    "igem_assemble_rfc10",
    "igem_design_biobrick_primers",
}


@pytest.mark.asyncio
async def test_server_lists_and_calls_tools():
    params = StdioServerParameters(
        command=sys.executable, args=["-m", "igem_mcp.server"]
    )
    async with stdio_client(params) as (read, write):
        async with ClientSession(read, write) as session:
            await session.initialize()

            tools = await session.list_tools()
            names = {t.name for t in tools.tools}
            assert EXPECTED <= names, EXPECTED - names

            # Every tool must carry a description for the model to route on.
            for t in tools.tools:
                assert t.description and len(t.description) > 30, t.name

            # Offline tool, executed through the protocol.
            res = await session.call_tool(
                "igem_check_standards",
                {"sequence": "AAAAGAATTCAAAA", "standards": ["RFC10"]},
            )
            assert not res.isError
            text = res.content[0].text
            assert "EcoRI" in text
            assert "false" in text.lower()  # compatible: false

            # Assembly through the protocol, with the dict-shaped parts argument.
            res2 = await session.call_tool(
                "igem_assemble_rfc10",
                {"parts": [{"name": "rbs", "sequence": "AAAGAGGAGAAA"}]},
            )
            assert not res2.isError
            assert "GAATTCGCGGCCGC" in res2.content[0].text
