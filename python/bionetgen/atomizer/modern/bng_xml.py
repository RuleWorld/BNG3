"""Convert BioNetGen BNG-XML (BNG-SBML extension) into BNGL via C++."""

from __future__ import annotations

from .helpers import logger
from .types import _native_cpp


def convert_bng_xml_to_bngl(xml: str) -> str:
    """Parse a BNG-XML string and return the equivalent BNGL model."""

    res = _native_cpp().convert_bng_xml_to_bngl_with_diagnostics(xml)
    for msg in res.get("messages") or []:
        level = str(msg.get("level", "WARNING")).upper()
        code = str(msg.get("code", "BNGXML000"))
        text = str(msg.get("message", ""))
        if level == "ERROR":
            logger.error(code, text)
        elif level == "INFO":
            logger.info(code, text)
        else:
            logger.warning(code, text)
    return str(res.get("bngl", ""))


convertBNGXmlToBNGL = convert_bng_xml_to_bngl

__all__ = ["convertBNGXmlToBNGL", "convert_bng_xml_to_bngl"]
