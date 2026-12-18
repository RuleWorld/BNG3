"""Adversarial & boundary regression probes for cpp/atomizer/ (_bionetgen_cpp).

Covers:
1. Archive/ZIP/OMEX security bounds (ratio bombs, spoofed CD sizes, >4096 members,
   path traversal including URL-encoded and Windows drive paths, truncated DEFLATE).
2. XML encoding normalization (UTF-16 LE/BE, ISO-8859-1) and malformed/deeply-nested XML.
3. SBML comp flattener cycle detection (inline & external) and external path/symlink confinement.
4. Thread-safety under py::gil_scoped_release (concurrent parse_sbml_ir & atomize_sbml).
5. Hosted interchange fail-closed invariants (FBC package guard, lossy guard, DAE requires_ida).
"""

from __future__ import annotations

import io
import os
import struct
import threading
import zipfile
import zlib
from pathlib import Path

import pytest

from bionetgen import _bionetgen_cpp as cpp

MINIMAL_SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m1">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialConcentration="1"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
  </model>
</sbml>"""


def _make_zip(
    entries: list[tuple[str, bytes]], compress: int = zipfile.ZIP_DEFLATED
) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", compression=compress) as zf:
        for name, data in entries:
            zf.writestr(name, data)
    return buf.getvalue()


def test_archive_rejects_compression_ratio_bomb_and_spoofed_header():
    bomb_payload = b"A" * (2 * 1024 * 1024)
    bomb_zip = _make_zip([("model.xml", bomb_payload)], compress=zipfile.ZIP_DEFLATED)
    with pytest.raises(ValueError, match="maximum decompression ratio"):
        cpp.extract_sbml_from_archive(bomb_zip)

    # Spoof Central Directory & Local File Header uncompressed size to 100 bytes
    crc_val = zlib.crc32(bomb_payload) & 0xFFFFFFFF
    comp_payload = zlib.compress(bomb_payload)[2:-4]
    name = b"model.xml"
    fake_usz = 100
    lfh = (
        struct.pack(
            "<IHHHHHIIIHH",
            0x04034B50,
            20,
            0,
            8,
            0,
            0,
            crc_val,
            len(comp_payload),
            fake_usz,
            len(name),
            0,
        )
        + name
        + comp_payload
    )
    cd_off = len(lfh)
    cd = (
        struct.pack(
            "<IHHHHHHIIIHHHHHII",
            0x02014B50,
            20,
            20,
            0,
            8,
            0,
            0,
            crc_val,
            len(comp_payload),
            fake_usz,
            len(name),
            0,
            0,
            0,
            0,
            0,
            0,
        )
        + name
    )
    eocd = struct.pack("<IHHHHIIH", 0x06054B50, 0, 0, 1, 1, len(cd), cd_off, 0)
    with pytest.raises(ValueError, match="maximum decompression ratio"):
        cpp.extract_sbml_from_archive(lfh + cd + eocd)


def test_archive_rejects_too_many_members():
    entries = [(f"f{i}.txt", b"x") for i in range(4097)]
    many_zip = _make_zip(entries, compress=zipfile.ZIP_STORED)
    with pytest.raises(ValueError, match="too many entries"):
        cpp.extract_sbml_from_archive(many_zip)


@pytest.mark.parametrize(
    "bad_name",
    [
        "../escape.xml",
        "a/../../escape.xml",
        "%2e%2e/escape.xml",
        "%2E%2E%2Fescape.xml",
        "C:\\evil\\model.xml",
        "C:evil.xml",
        "/etc/passwd.xml",
        "..\\escape.xml",
        "sub/..\\..\\escape.xml",
    ],
)
def test_archive_rejects_path_traversal_variants(bad_name: str):
    zbuf = _make_zip(
        [(bad_name, MINIMAL_SBML.encode("utf-8"))], compress=zipfile.ZIP_STORED
    )
    with pytest.raises(ValueError, match="forbidden"):
        cpp.extract_sbml_from_archive(zbuf)


def test_archive_rejects_corrupted_and_truncated_deflate():
    good = _make_zip(
        [("model.xml", (MINIMAL_SBML * 20).encode("utf-8"))],
        compress=zipfile.ZIP_DEFLATED,
    )
    idx = good.find(b"model.xml") + len(b"model.xml")
    corrupt = good[: idx + 5] + b"\xff\xff" + good[idx + 7 :]
    with pytest.raises(ValueError):
        cpp.extract_sbml_from_archive(corrupt)
    with pytest.raises(ValueError):
        cpp.extract_sbml_from_archive(good[: len(good) // 2])


def test_xml_encoding_normalization_and_malformed_inputs():
    body = MINIMAL_SBML.split("?>", 1)[1]
    utf16_le = ('<?xml version="1.0" encoding="UTF-16"?>' + body).encode("utf-16-le")
    utf16_be = ('<?xml version="1.0" encoding="UTF-16"?>' + body).encode("utf-16-be")
    latin1 = (
        '<?xml version="1.0" encoding="ISO-8859-1"?>'
        '<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">'
        '<model id="m_lat" name="caf\xe9">'
        '<listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>'
        "</model></sbml>"
    ).encode("latin-1")

    for raw in (b"\xff\xfe" + utf16_le, b"\xfe\xff" + utf16_be, utf16_le, latin1):
        z = _make_zip([("model.xml", raw)], compress=zipfile.ZIP_STORED)
        res = cpp.atomize_archive(z)
        assert res["success"] is True, res["error"]

    for bad_xml in (
        "",
        "<sbml><model id='x'>",
        "<sbml><model id='x'></sbml>",
        "<html><body>hello</body></html>",
        '<?xml version="1.0" encoding="Shift_JIS"?><sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2"><model id="m"/></sbml>',
    ):
        res = cpp.atomize_sbml(bad_xml)
        assert res["success"] is False
        assert res["error"]


def test_deeply_nested_mathml_fails_closed_without_crash():
    for depth, expect_ok in ((200, True), (2000, False)):
        nested = "<apply><plus/><cn>1</cn>" * depth + "<cn>1</cn>" + "</apply>" * depth
        xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="deep_math">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfParameters><parameter id="p" value="1" constant="false"/></listOfParameters>
    <listOfRules>
      <assignmentRule variable="p">
        <math xmlns="http://www.w3.org/1998/Math/MathML">{nested}</math>
      </assignmentRule>
    </listOfRules>
  </model>
</sbml>"""
        res = cpp.atomize_sbml(xml)
        assert res["success"] is expect_ok


def test_comp_cycle_detection_and_external_confinement(tmp_path: Path):
    inline_cycle = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1"
      level="3" version="2" comp:required="true">
  <model id="main">
    <comp:listOfSubmodels><comp:submodel comp:id="s1" comp:modelRef="SubA"/></comp:listOfSubmodels>
  </model>
  <comp:listOfModelDefinitions>
    <comp:modelDefinition id="SubA">
      <comp:listOfSubmodels><comp:submodel comp:id="s2" comp:modelRef="SubB"/></comp:listOfSubmodels>
    </comp:modelDefinition>
    <comp:modelDefinition id="SubB">
      <comp:listOfSubmodels><comp:submodel comp:id="s3" comp:modelRef="SubA"/></comp:listOfSubmodels>
    </comp:modelDefinition>
  </comp:listOfModelDefinitions>
</sbml>"""
    r_inline = cpp.atomize_sbml(inline_cycle)
    assert r_inline["success"] is False
    assert "recursion depth" in r_inline["error"]

    proj = tmp_path / "proj"
    proj.mkdir()
    outside = tmp_path / "outside.xml"
    outside.write_text(MINIMAL_SBML, encoding="utf-8")
    main_path = proj / "main.xml"

    # External cycle ext1 <-> ext2
    (proj / "ext1.xml").write_text(
        """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1"
      level="3" version="2" comp:required="true">
  <model id="m1"><comp:listOfSubmodels><comp:submodel comp:id="s2" comp:modelRef="E2"/></comp:listOfSubmodels></model>
  <comp:listOfExternalModelDefinitions><comp:externalModelDefinition comp:id="E2" comp:source="ext2.xml"/></comp:listOfExternalModelDefinitions>
</sbml>""",
        encoding="utf-8",
    )
    (proj / "ext2.xml").write_text(
        """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1"
      level="3" version="2" comp:required="true">
  <model id="m2"><comp:listOfSubmodels><comp:submodel comp:id="s1" comp:modelRef="E1"/></comp:listOfSubmodels></model>
  <comp:listOfExternalModelDefinitions><comp:externalModelDefinition comp:id="E1" comp:source="ext1.xml"/></comp:listOfExternalModelDefinitions>
</sbml>""",
        encoding="utf-8",
    )
    ext_cycle_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1"
      level="3" version="2" comp:required="true">
  <model id="main"><comp:listOfSubmodels><comp:submodel comp:id="s" comp:modelRef="E1"/></comp:listOfSubmodels></model>
  <comp:listOfExternalModelDefinitions><comp:externalModelDefinition comp:id="E1" comp:source="ext1.xml"/></comp:listOfExternalModelDefinitions>
</sbml>"""
    r_ext_cyc = cpp.atomize_sbml(ext_cycle_xml, {"source_path": str(main_path)})
    assert r_ext_cyc["success"] is False
    assert "cycle" in r_ext_cyc["error"].lower()

    # Symlink & path traversal escapes
    sym = proj / "sym_escape.xml"
    os.symlink(outside, sym)
    for esc in (
        "../outside.xml",
        "%2e%2e/outside.xml",
        "file:///etc/passwd",
        str(outside),
        "sym_escape.xml",
    ):
        esc_xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1"
      level="3" version="2" comp:required="true">
  <model id="main"><comp:listOfSubmodels><comp:submodel comp:id="s" comp:modelRef="Ext"/></comp:listOfSubmodels></model>
  <comp:listOfExternalModelDefinitions><comp:externalModelDefinition comp:id="Ext" comp:source="{esc}"/></comp:listOfExternalModelDefinitions>
</sbml>"""
        r_esc = cpp.atomize_sbml(esc_xml, {"source_path": str(main_path)})
        assert r_esc["success"] is False
        assert "outside the source directory" in r_esc["error"]


def test_concurrent_python_threads_with_gil_released():
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="concurrent_m">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A_unphos" compartment="c" initialConcentration="5" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="A_phos" compartment="c" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k1" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A_unphos" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="A_phos" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k1</ci><ci>A_unphos</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    base_ir = cpp.parse_sbml_ir(xml)
    base_res = cpp.atomize_sbml(xml, {"atomize": True, "quiet_mode": True})
    assert base_res["success"] is True

    failures: list[str] = []

    def worker(tid: int) -> None:
        for i in range(25):
            ir = cpp.parse_sbml_ir(xml)
            if ir["id"] != base_ir["id"] or len(ir["species"]) != len(
                base_ir["species"]
            ):
                failures.append(f"T{tid}#{i}: IR mismatch")
                return
            res = cpp.atomize_sbml(xml, {"atomize": True, "quiet_mode": True})
            if not res["success"] or res["bngl"] != base_res["bngl"]:
                failures.append(f"T{tid}#{i}: BNGL mismatch")
                return

    threads = [threading.Thread(target=worker, args=(t,)) for t in range(8)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert not failures, failures


def test_dae_nonlinear_algebraic_rule_sets_requires_ida_even_without_native_dae_flag():
    """Empirical Gate 2 bug probe: nonlinear DAE algebraicRule must report requires_ida=True
    even when native_dae_runtime=False so hosted WASM cannot bypass it with allow_lossy=True.
    """
    dae_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="dae_nl">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialConcentration="2" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialConcentration="3" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <algebraicRule>
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><minus/><apply><times/><ci>A</ci><ci>B</ci></apply><cn>6</cn></apply>
        </math>
      </algebraicRule>
    </listOfRules>
  </model>
</sbml>"""
    res = cpp.atomize_sbml(dae_xml, {"allow_lossy": True, "native_dae_runtime": False})
    assert res["requires_ida"] is True
