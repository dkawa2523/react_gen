"""Tests for the acquisition package and its handoff to `rgen ingest`."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from acquire.cli import main


def test_a_web_page_is_never_accepted_as_a_release():
    """A single-page site answers 200 for every path; the body decides."""

    from acquire.download import _wrong_content

    page = b"<!DOCTYPE html>\n<html><body>UDfA</body></html>"
    assert "web page" in (_wrong_content(page, "csv") or "")


def test_a_body_that_is_not_the_declared_format_is_refused():
    from acquire.download import _wrong_content

    assert _wrong_content(b"not a table\n", "csv")
    assert _wrong_content(b"energy,cross_section\n1,2\n", "csv") is None


def test_only_https_is_fetched():
    from acquire import download

    got = download.fetch("http://example.invalid/data.csv", "csv")
    assert not got.ok
    assert "https" in (got.error or "")


def test_chemicals_is_optional_and_says_so_when_absent(monkeypatch):
    from acquire import chemicals

    monkeypatch.setattr(chemicals, "available", lambda: False)
    found = chemicals.fetch(["CF4"], quantities=chemicals.THERMODYNAMIC_QUANTITIES)
    assert not found[0].known
    assert "not installed" in (found[0].error or "")


def test_enthalpy_is_converted_to_eV_per_molecule():
    from acquire import chemicals

    pytest.importorskip("chemicals")
    found = chemicals.fetch(["CF4"], quantities=chemicals.THERMODYNAMIC_QUANTITIES)
    assert found[0].known
    # -933.38 kJ/mol for CF4; the registry records eV per molecule.
    assert found[0].enthalpy_eV == pytest.approx(-933380.0 / 96485.33212, rel=1e-6)


def test_records_carry_the_source_and_the_cas():
    from acquire import chemicals

    pytest.importorskip("chemicals")
    found = chemicals.fetch(["CF4"], quantities=chemicals.THERMODYNAMIC_QUANTITIES)
    assert found[0].known
    written = chemicals.records(found, "chemicals")
    assert {item["property"] for item in written} == {"enthalpy_formation_eV", "entropy_J_mol_K"}
    assert found[0].cas in written[0]["source"]["citation"]
    enthalpy = next(item for item in written if item["property"] == "enthalpy_formation_eV")
    assert enthalpy["source"]["collection"] == found[0].enthalpy_method
    assert enthalpy["source"]["release"] == found[0].package_version
    assert enthalpy["source"]["record_id"] == f"{found[0].cas}:enthalpy_formation_eV"
    assert enthalpy["formation_reference"] == {
        "temperature_K": 298.15,
        "basis": "standard_elements",
    }


def test_package_thermochemical_record_preserves_an_unstated_reference():
    from acquire import chemicals

    original = chemicals.Chemical(
        "synthetic",
        "example",
        "F",
        enthalpy_eV=1,
        enthalpy_method="another_table",
        package_version="test",
    )
    written = chemicals.records([original], "chemicals")[0]
    assert written["formation_reference"]["temperature_K"] is None
    assert "standard_pressure_Pa" not in written["formation_reference"]
    assert "electron_convention" not in written["formation_reference"]


def test_a_fuzzy_name_match_is_refused(monkeypatch):
    """`CF` resolves to fluoromethane; a wrong enthalpy would corrupt the screen."""

    from acquire import chemicals

    pytest.importorskip("chemicals")
    found = chemicals.fetch(["CF"], {"CF": {"C": 1, "F": 1}})[0]
    assert not found.known
    assert "different compound" in (found.error or "")


def test_a_correct_match_still_passes():
    from acquire import chemicals

    pytest.importorskip("chemicals")
    found = chemicals.fetch(["CF4"], {"CF4": {"C": 1, "F": 4}})[0]
    assert found.known
    assert found.formula == "CF4"


BURCAT = """\
CF3               J 6/77C   1F   3    0    0G   300.000  5000.000 1000.00      1
 0.55563634E+01 0.22149130E-02-0.89000000E-06 0.16000000E-09-0.11000000E-13    2
-0.58000000E+04-0.42000000E+01 0.29000000E+01 0.11000000E-01-0.10000000E-04    3
 0.44000000E-08-0.70000000E-12-0.57000000E+04 0.10000000E+02                   4
"""


def test_a_chemkin_block_yields_both_temperature_ranges():
    from acquire import chemkin

    (entry,) = chemkin.parse_text(BURCAT)

    assert entry.name == "CF3"
    assert entry.composition == {"C": 1, "F": 3}
    assert (entry.t_min, entry.t_mid, entry.t_max) == (300.0, 1000.0, 5000.0)
    assert len(entry.low) == 7
    assert len(entry.high) == 7
    # The file writes the high range first.
    assert entry.high[0] == pytest.approx(5.5563634)
    assert entry.low[0] == pytest.approx(2.9)
    (record,) = chemkin.records([entry], "synthetic CHEMKIN source")
    assert record["thermo"] == {
        "low": list(entry.low),
        "high": list(entry.high),
        "t_min": entry.t_min,
        "t_mid": entry.t_mid,
        "t_max": entry.t_max,
        "phase": "gas",
        "standard_pressure_Pa": None,
    }
    assert record["composition"] == entry.composition


def test_an_incomplete_block_is_dropped():
    from acquire import chemkin

    assert chemkin.parse_text("\n".join(BURCAT.splitlines()[:2]) + "\n") == []


@pytest.mark.parametrize(("marker", "phase"), [("G", "gas"), ("L", "liquid"), ("S", "solid")])
def test_chemkin_retains_the_declared_phase_on_state_and_thermo(marker, phase):
    from acquire import chemkin
    from reactgen.evidence import snapshot_state

    lines = BURCAT.splitlines()
    lines[0] = lines[0][:44] + marker + lines[0][45:]
    (entry,) = chemkin.parse_text("\n".join(lines))
    (declaration,) = chemkin.records([entry], "synthetic source", 100000)
    record = snapshot_state(declaration, {})
    assert record.candidate.phase == phase
    assert record.thermo.phase == phase
    assert record.thermo.standard_pressure_Pa == 100000


def test_chemkin_uses_the_source_common_midpoint_when_individual_field_is_blank(tmp_path):
    lines = BURCAT.splitlines()
    lines[0] = lines[0][:65] + " " * 8 + lines[0][73:]
    original = "THERMO\n   300.000  1200.000  5000.000\n" + "\n".join(lines) + "\nEND\n"
    path = tmp_path / "chemicals.dat"
    raw = original.encode("utf-8")
    path.write_bytes(raw)
    output = tmp_path / "imported"
    assert (
        main(["chemkin", str(path), "--out", str(output), "--standard-pressure-pa", "100000"]) == 0
    )
    snapshot = yaml.safe_load((output / "snapshot.yaml").read_bytes())
    (saved,) = snapshot["records"]
    assert (output / snapshot["acquisition"]["raw_path"]).read_bytes() == raw
    assert saved["thermo"]["t_mid"] == 1200
    assert saved["phase"] == saved["thermo"]["phase"] == "gas"
    assert saved["thermo"]["standard_pressure_Pa"] == 100000


@pytest.mark.parametrize("global_midpoint", [False, True])
def test_chemkin_reads_adjacent_full_width_temperatures(global_midpoint):
    from acquire import chemkin

    lines = BURCAT.splitlines()
    lines[0] = (
        lines[0][:45]
        + "300.0000005000.00000"
        + (" " * 8 if global_midpoint else "1000.000")
        + lines[0][73:]
    )
    prefix = "THER\n300.0000001000.000005000.00000\n" if global_midpoint else ""
    (entry,) = chemkin.parse_text(prefix + "\n".join(lines))
    assert (entry.t_min, entry.t_mid, entry.t_max) == (300, 1000, 5000)


@pytest.mark.parametrize("count", ["1.5", "nan", "inf", "-1"])
def test_chemkin_does_not_round_invalid_nuclear_counts_into_another_species(count):
    from acquire import chemkin

    lines = BURCAT.splitlines()
    lines[0] = lines[0][:26] + f"{count:>3}" + lines[0][29:]
    with pytest.raises(ValueError, match="count"):
        chemkin.parse_text("\n".join(lines))


def test_chemkin_preserves_the_optional_fifth_element_and_rejects_extended_layout():
    from acquire import chemkin

    lines = BURCAT.splitlines()
    lines[0] = f"{'CHF3':<18}" + lines[0][18:73] + "H   1" + lines[0][78:]
    (entry,) = chemkin.parse_text("\n".join(lines))
    assert entry.composition == {"C": 1, "F": 3, "H": 1}
    assert chemkin.records([entry], "synthetic source")[0]["composition"] == entry.composition
    lines[0] += "He  1"
    with pytest.raises(ValueError, match="extended compositions"):
        chemkin.parse_text("\n".join(lines))


ARGON_LEVELS = "\n".join(
    [
        "Configuration\tTerm\tJ\tPrefix\tLevel (eV)\tSuffix",
        '"3s2.3p6"\t"1S"\t"0"\t""\t"0.00000000"\t""',
        '"3s2.3p5.(2P*<3/2>).4s"\t"2[3/2]*"\t"2"\t""\t"11.54835442"\t""',
        '"3s2.3p5.(2P*<3/2>).4s"\t"2[3/2]*"\t"1"\t""\t"11.62359272"\t""',
    ]
)

OXYGEN_LEVELS = "\n".join(
    [
        "Configuration\tTerm\tJ\tPrefix\tLevel (eV)\tSuffix",
        '"2s2.2p4"\t"3P"\t"2"\t""\t"0.0000000"\t""',
        '"2s2.2p4"\t"3P"\t"1"\t""\t"0.0196224"\t""',
        '"2s2.2p4"\t"1D"\t"2"\t""\t"1.9673642"\t""',
    ]
)


def _levels(monkeypatch, text):
    from acquire import asd

    monkeypatch.setattr(
        asd.http,
        "get",
        lambda url, **_kwargs: asd.http.Response(url, text.encode("utf-8"), ()),
    )
    return asd.fetch(["X"])[0]


def test_e1_summaries_name_the_parity_j_candidates(monkeypatch):
    """Argon's J=2 fails the E1 ground constraint; J=1 passes that constraint."""

    found = _levels(monkeypatch, ARGON_LEVELS)
    assert found.no_lower_e1_candidate_eV == pytest.approx(11.548354)
    assert found.ground_e1_candidate_eV == pytest.approx(11.623593)


def test_ground_term_fine_structure_is_not_an_excited_state(monkeypatch):
    """Oxygen's 3P1 sits 0.02 eV up and is the same chemical species as 3P2."""

    found = _levels(monkeypatch, OXYGEN_LEVELS)
    assert found.lowest_eV == pytest.approx(1.9673642)  # 1D, not 3P1


def test_levels_are_recorded_against_the_ground_state_atom(monkeypatch):
    from acquire import asd

    records = asd.records([_levels(monkeypatch, ARGON_LEVELS)], "NIST ASD")
    assert {item["species"] for item in records} == {"X"}
    assert "no_lower_e1_candidate_energy_eV" in {item["property"] for item in records}
    assert "lowest_excitation_energy_eV" in {item["property"] for item in records}
    assert "excitation_energy_eV" not in {item["property"] for item in records}
    assert all(item["phase"] == "gas" and item["status"] == "imported" for item in records)


def test_competing_structures_are_not_chosen_by_source_order(monkeypatch):
    from acquire import nasa

    entries = [
        {"name": "ethanol", "thermo": {}, "source_phase": "gas"},
        {"name": "dimethyl ether", "thermo": {}, "source_phase": "gas"},
    ]
    key = ((("C", 2), ("H", 6), ("O", 1)), 0)
    item = {"id": "C2H6O", "composition": {"C": 2, "H": 6, "O": 1}, "charge": 0}
    for choices in (entries, list(reversed(entries))):
        result = nasa._one(item, {key: choices})
        assert not result.known
        assert "ambiguous" in result.error


def test_molecular_lookup_rejects_a_formula_alias_for_another_compound():
    from acquire import chemicals

    pytest.importorskip("chemicals")
    radical = chemicals.fetch(["CF"])[0]
    assert not radical.known
    assert "different compound" in radical.error


def test_cccbdb_cli_does_not_assign_neutral_values_to_ions(tmp_path):
    states = tmp_path / "species.yaml"
    states.write_text(
        yaml.safe_dump({"states": [{"id": "Ar+@ground", "composition": {"Ar": 1}, "charge": 1}]}),
        encoding="utf-8",
    )
    page = Path(__file__).parent / "fixtures" / "cccbdb_polarizability.html"
    output = tmp_path / "acquired"
    assert main(["cccbdb", str(states), "--page", str(page), "--out", str(output)]) == 1
    assert yaml.safe_load((output / "snapshot.yaml").read_text(encoding="utf-8"))["records"] == []


def test_nasa9_is_refused_rather_than_truncated():
    """Seven of nine terms is a different function, not a rounder one."""

    from acquire import nasa

    item = nasa.Polynomial(
        "X",
        model="NASA9",
        temperature_ranges=[200.0, 1000.0, 6000.0],
        coefficients=[[0.0] * 9, [0.0] * 9],
    )
    assert item.nasa7 == (None, None)
    assert not item.known
    assert "NASA9" in item.unusable


def test_chemicals_answers_for_a_polar_molecule():
    """The value that unblocks ion-dipole capture, where symmetry gives nothing."""

    from acquire import chemicals

    pytest.importorskip("chemicals")
    found = {item.species: item for item in chemicals.fetch(["SO2", "CF4"])}
    assert found["SO2"].dipole_D == pytest.approx(1.63, abs=0.1)
    assert found["CF4"].dipole_D == pytest.approx(0.0, abs=0.01)
    # Half the Lennard-Jones diameter, so of the order of an atomic radius.
    assert 1.0 < found["CF4"].collision_radius_A < 4.0


def test_atomic_polarizability_is_read_not_estimated():
    """The one place polarizability can be looked up; argon is measured at 1.641."""

    from acquire import atoms

    pytest.importorskip("mendeleev")
    found = {item.symbol: item for item in atoms.fetch(["Ar", "F"])}
    assert found["Ar"].polarizability_A3 == pytest.approx(1.641, abs=0.01)
    assert found["F"].polarizability_A3 == pytest.approx(0.557, abs=0.02)


def test_cccbdb_synthetic_rows_are_recognised_by_shape_not_position():
    """Invented values check HTML extraction, including navigation and incomplete rows."""

    from acquire import cccbdb

    page = (Path(__file__).parent / "fixtures" / "cccbdb_polarizability.html").read_text(
        encoding="utf-8"
    )
    found = {item.formula: item for item in cccbdb.parse(page)}
    assert set(found) == {"Ar", "F", "F2SO"}
    assert found["Ar"].polarizability_A3 == 9.25
    assert found["F"].polarizability_A3 == 4.5
    assert found["F2SO"].electronic_state == "1A"
    assert found["F2SO"].point_group == "Cs"
    assert found["F2SO"].reference == "synthetic-molecule"


def test_a_formula_is_matched_on_its_atoms():
    """CCCBDB spells thionyl fluoride F2SO and this registry spells it SOF2."""

    from acquire import cccbdb

    assert cccbdb.composition("F2SO") == cccbdb.composition("SOF2")
    assert cccbdb.composition("CF4") == (("C", 1), ("F", 4))
    # A charged or structural formula is refused rather than guessed at.
    assert cccbdb.composition("CF3+") is None
    assert cccbdb.composition("CH3(CH2)2OH") is None


def test_only_what_the_caller_allows_takes_a_value():
    """The caller selects a target; synthetic fixture values are not measurements."""

    from acquire import cccbdb

    page = (Path(__file__).parent / "fixtures" / "cccbdb_polarizability.html").read_text(
        encoding="utf-8"
    )
    found = cccbdb.parse(page)
    written = cccbdb.records(found, {(("Ar", 1),): "Ar"}, "a list")
    assert [item["species"] for item in written] == ["Ar"]
    assert written[0]["unit"] == "A3"
    assert written[0]["value"] == 9.25


def test_cccbdb_competing_structures_require_an_explicit_source_identity():
    from acquire import cccbdb

    key = (("C", 2), ("H", 6), ("O", 1))
    found = [
        cccbdb.Listed("C2H6O", "ethanol", 5.2, electronic_state="1A"),
        cccbdb.Listed("C2H6O", "dimethyl ether", 5.1, electronic_state="1A1"),
    ]
    assert cccbdb.records(found, {key: "C2H6O"}, "list") == []
    result = cccbdb.records(found, {key: "C2H6O"}, "list", {key: "ethanol"})
    assert len(result) == 1
    assert result[0]["source_species"] == "ethanol"
    assert result[0]["structure"] == "ethanol"


def test_nasa7_rows_must_match_one_or_two_declared_temperature_regions():
    from acquire import nasa

    invalid = nasa.Polynomial("Ar", "NASA7", [200.0, 1000.0, 6000.0], [[1.0] * 7])
    assert not invalid.known
    invalid = nasa.Polynomial("Ar", "NASA7", [200.0, 1000.0, 2000.0, 6000.0], [[1.0] * 7] * 3)
    assert not invalid.known
