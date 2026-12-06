"""Acquisition boundaries preserve meaning instead of renaming source values."""

from __future__ import annotations

import hashlib
from dataclasses import replace
from fractions import Fraction
from http.client import IncompleteRead
from itertools import permutations
from urllib.parse import parse_qs, urlparse

import pytest

from acquire import asd, operation, snapshot
from acquire.cli import main
from reactgen import yamlio
from reactgen.case import Case, Conditions, Limits, RequestedReaction, Screening
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.pipeline import analyze

HEADER = "Configuration\tTerm\tJ\tPrefix\tLevel (eV)\tSuffix\tUncertainty (eV)\tReferences"
GROUND = "closed\t1S\t0\t\t0.000000000\t\t\tL1"


def response_text(monkeypatch, text):
    monkeypatch.setattr(
        asd.http,
        "get",
        lambda url, **_kwargs: asd.http.Response(url, text.encode("utf-8"), ()),
    )


def test_asd_charge_specific_ground_term_requires_review_and_retains_original(
    monkeypatch, tmp_path
):
    text = "\n".join(
        (
            HEADER + "\tLevel ID",
            "2s2.2p4\t3P\t2\t\t0\t\t\tL1\t009002.000001",
            "2s2.2p4\t3P\t1\t\t0.042\t\t\tL2\t009002.000002",
            "F III (2s2.2p3 4S*)\tLimit\t---\t\t34.97\t\t\tL3\t009002.Lim001",
        )
    )
    response_text(monkeypatch, text)
    request = DataRequest("F+@ground", "electronic_state_assignment")
    jobs, blocked = operation.prepare_jobs("asd", (request,), {})
    assert len(jobs) == 1
    assert not blocked
    result = operation.execute_job(jobs[0], tmp_path)
    assert result.attempts[0].status == "produced"
    path = result.artifacts["snapshot"]
    doc = yamlio.load(path.read_bytes())
    row = next(r for r in doc["records"] if r.get("term"))
    assert row["source_declaration"]["spectrum"] == "F+"
    assert row["source_declaration"]["ground"]["level_id"] == "009002.000001"
    assert row["source_declaration"]["response_sha256"] == hashlib.sha256(text.encode()).hexdigest()
    case = Case("F term", ("F",), screening=Screening(families=(), layers=()))
    raw = analyze(case, EvidenceCatalog.load_paths((path,)))
    assert raw.query(request).status == "review_required"
    assert raw.query(DataRequest("F", request.quantity)).status != "available"
    row["status"] = "reviewed"
    path.write_text(yamlio.dump(doc), encoding="utf-8")
    adopted = analyze(case, EvidenceCatalog.load_paths((path,))).query(request).document()
    assert (adopted["electronic_state"], adopted["multiplicity"], adopted["j"]) == ("3P", 3, 2)
    assert adopted["selected_record_refs"]


def acquired(monkeypatch, row, *, extra=()):
    text = "\n".join((HEADER, GROUND, row, *extra))
    response_text(monkeypatch, text)
    return asd.fetch(["Ar"])[0], text


@pytest.mark.parametrize(
    ("prefix", "energy", "suffix", "origin"),
    [
        ("[", "1.234567891", "]", "semi_empirical"),
        ("", "[1.234567891]", "", "semi_empirical"),
        ("(", "1.234567891", ")", "calculated"),
        ("", "(1.234567891)", "", "calculated"),
        ("", "1.234567891", "", "unknown"),
    ],
)
def test_asd_preserves_origin_reference_uncertainty_and_precision(
    monkeypatch, tmp_path, prefix, energy, suffix, origin
):
    row = f"open\t3P*\t1\t{prefix}\t{energy}\t{suffix}\t0.000000007\tL2,L3"
    found, text = acquired(monkeypatch, row)
    assert found.lowest_eV == 1.234567891
    assert found.levels[-1].energy_origin == origin
    written = asd.records([found], "NIST ASD")
    path = snapshot.write(tmp_path, "state_property", {}, written)
    stored = yamlio.load(path.read_text(encoding="utf-8"))["records"]
    raw = stored[0]["source_levels"][-1]
    assert raw["declared"]["References"] == "L2,L3"
    assert raw["declared"]["Prefix"] == prefix
    assert raw["declared"]["Level (eV)"] == energy
    assert raw["declared"]["Suffix"] == suffix
    assert raw["uncertainty"]["absolute"] == 0.000000007
    assert stored[0]["source_response"] == {
        "text": text,
        "sha256": hashlib.sha256(text.encode()).hexdigest(),
    }
    assert all(item["status"] == "imported" and "existence" not in item for item in stored)


@pytest.mark.parametrize(
    ("energy", "suffix", "reason"),
    [
        ("1.2", "+x", "unknown absolute energy offset"),
        ("1.2+y", "", "unknown absolute energy offset"),
        ("(1.2)", "+z", "unknown absolute energy offset"),
        ("1.2?", "", "doubtful"),
        ("1.2", "†", "doubtful"),
        ("1.2", "unexpected", "unsupported level annotation"),
        ("nan", "", "unsupported level declaration"),
        ("", "", "missing"),
    ],
)
def test_asd_does_not_promote_a_component_or_next_row_to_a_minimum(
    monkeypatch, energy, suffix, reason
):
    found, _ = acquired(
        monkeypatch,
        f"open\t3P*\t1\t\t{energy}\t{suffix}\t\tL2",
        extra=("other\t1P*\t1\t\t2.0\t\t\tL4",),
    )
    assert not found.known
    assert reason in found.error
    records = asd.records([found], "NIST ASD")
    assert all(item["value"] is None for item in records)
    assert len(records[0]["source_levels"]) == 3
    assert reason in records[0]["qualifier"]


def test_asd_missing_j_only_withholds_the_e1_classifications(monkeypatch):
    found, _ = acquired(monkeypatch, "open\t3P*\t1 or 2\t\t1.25\t\t\tL2")
    assert found.lowest_eV == 1.25
    assert found.ground_e1_candidate_eV is None
    assert found.no_lower_e1_candidate_eV is None
    assert "unresolved J" in found.notes[0]
    with pytest.raises(ValueError, match="definite absolute levels and J"):
        asd.no_lower_e1_candidates(list(found.levels))


def test_asd_grouped_configuration_and_its_doubt_are_inherited(monkeypatch):
    found, _ = acquired(
        monkeypatch,
        "open?\t3P*\t1\t\t1.25\t\t\tL2",
        extra=("\t\t2\t\t1.30\t\t\tL2",),
    )
    assert not found.known
    assert found.levels[-1].configuration == "open?"
    assert found.levels[-1].term == "3P*"
    assert "doubtful configuration" in found.levels[-1].withheld_reason


def test_asd_new_configuration_does_not_inherit_the_previous_term(monkeypatch):
    found, _ = acquired(monkeypatch, "open\t\t1\t\t1.25\t\t\tL2")
    assert not found.known
    assert found.levels[-1].term == ""
    assert "missing or doubtful configuration/term" in found.error


@pytest.mark.parametrize(
    "text",
    [
        "Configuration\tTerm\tJ\tLevel (cm-1)\nclosed\t1S\t0\t0",
        HEADER + "\nclosed\t1S\t0\t\t0",
        HEADER.replace("Uncertainty (eV)", "Uncertainty (cm-1)") + "\n" + GROUND,
        "<html>A server response is not an ASD table</html>",
    ],
)
def test_asd_unsupported_formats_return_the_response_and_a_concrete_reason(monkeypatch, text):
    response_text(monkeypatch, text)
    found = asd.fetch(["Ar"])[0]
    assert not found.known
    assert "unsupported ASD" in found.error
    assert asd.records([found], "NIST")[0]["source_response"]["text"] == text


def test_asd_blank_uncertainty_is_unknown_not_zero(monkeypatch):
    found, _ = acquired(monkeypatch, "open\t3P*\t1\t\t1.25\t\t\tL2")
    assert asd.records([found], "NIST")[0]["source_levels"][-1]["uncertainty"]["absolute"] is None
    query = parse_qs(urlparse(found.query_url).query)
    assert query["unc_out"] == ["1"]
    assert query["biblio"] == ["on"]


def test_asd_parser_can_read_named_reordered_columns_and_spreadsheet_text(monkeypatch):
    text = (
        'J\tTerm\tConfiguration\tLevel (eV)\tReferences\n0\t1S\tclosed\t="0"\tL1\n'
        '1\t3P*\topen\t="1.25"\tL2'
    )
    response_text(monkeypatch, text)
    found = asd.fetch(["Ar"])[0]
    assert found.lowest_eV == 1.25


def test_asd_equal_energy_levels_are_not_lower_transitions_in_any_input_order():
    """A zero energy difference cannot be a photon emission; E1 needs A too.

    NIST ASD Lines Help gives the parity/J candidate constraints and positive
    upper-minus-lower photon energy, not transition-strength guarantees:
    https://physics.nist.gov/PhysRefData/ASD/Html/lineshelp.html
    """
    ground = asd.Level("closed", "1S", Fraction(0), 0)
    odd = asd.Level("odd", "3P*", Fraction(2), 1)
    even = asd.Level("even", "1P", Fraction(1), 1)
    direct = asd.Level("direct", "¹Po", Fraction(1), 2)
    for levels in permutations((ground, odd, even, direct)):
        assert asd.no_lower_e1_candidates(list(levels)) == [even, odd]
        found = asd._summaries("Ar", list(levels), "", "")
        assert found.error is None
        assert found.lowest_eV == 1
        assert found.no_lower_e1_candidate_eV == 1
        assert found.ground_e1_candidate_eV == 2
        assert found.no_lower_e1_candidate_levels == (even, odd)


def test_asd_ground_e1_minimum_does_not_follow_input_order():
    ground = asd.Level("closed", "1S", Fraction(0), 0)
    near = asd.Level("near", "1P*", Fraction(1), 1)
    far = asd.Level("far", "1P*", Fraction(1), 3)
    tied = asd.Level("tied", "1P*", Fraction(1), 0)
    assert asd._lowest(ground, [far, near, tied]) == 1
    assert asd._summaries("Ar", [tied, near, ground], "", "").error == (
        "ambiguous zero-energy ground term returned"
    )


def test_asd_snapshot_reports_selection_rule_quantities_without_claiming_existence(
    monkeypatch, tmp_path
):
    text = "\n".join((HEADER, GROUND, "open\t3P*\t1\t\t1.25\t\t\tL2"))
    response_text(monkeypatch, text)
    assert main(["asd", "Ar", "--out", str(tmp_path)]) == 0
    records = yamlio.load((tmp_path / "snapshot.yaml").read_bytes())["records"]
    assert {record["property"] for record in records if "property" in record} == {
        "ground_e1_candidate_energy_eV",
        "lowest_excitation_energy_eV",
    }
    assert all(record["status"] == "imported" and "existence" not in record for record in records)


def test_asd_resolved_ion_level_is_used_after_explicit_quantity_review(monkeypatch, tmp_path):
    text = "\n".join(
        (
            HEADER,
            "2s2.2p\t2P*\t1/2\t\t0.0\t\t\tL1",
            "\t\t3/2\t\t0.007859989\t\t0.000000003\tL1",
            "other\t1P\t1\t\t1.1\t+x\t\tL2",
            "doubled\t3P\t1\t\t2.0\t\t\tL3",
            "\t\t1\t\t2.1\t\t\tL3",
            "broad\t3P\t2\t\t3.0\ta\t\tL4",
            "C III (2s2 1S<0>)\tLimit\t---\t\t24.383143\t\t0.000012\tL5",
            "above\t3P\t2\t\t25.0\t\t\tL6",
        )
    )
    response_text(monkeypatch, text)
    assert main(["asd", "C+", "--resolved-below", "30", "--out", str(tmp_path)]) == 0
    source = tmp_path / "snapshot.yaml"
    raw = yamlio.load(source.read_text(encoding="utf-8"))
    (row,) = [item for item in raw["records"] if item["property"] == "excitation_energy_eV"]
    assert row["status"] == "imported"
    assert row["related_state"] == "C+@ground"
    assert row["source_declaration"]["level"]["declared"]["References"] == "L1"
    assert row["source_declaration"]["response_sha256"] == hashlib.sha256(text.encode()).hexdigest()
    assert parse_qs(urlparse(row["source"]["url"]).query)["spectrum"] == ["C II"]
    assert row["uncertainty"] == {"absolute": 3e-9, "unit": "eV"}
    case = Case(
        "ion level",
        ("C",),
        Conditions(collision_energy_eV=1, collision_energy_frame="com"),
        limits=Limits(max_depth=1),
        supplies=("e", "C+"),
    )

    def collision_difference():
        result = analyze(case, EvidenceCatalog.load_paths((source,)))
        reaction = next(
            candidate
            for candidate in result.candidates.reactions.values()
            if candidate.process == "excitation"
            and {term.species for term in candidate.products} == {"e", row["species"]}
        )
        return result.query(DataRequest(reaction.id, "state_energy_difference_eV")).document()

    assert collision_difference().get("value") is None
    row["status"] = "reviewed"
    row["review_scope"] = ["excitation_energy_eV"]
    source.write_text(yamlio.dump(raw), encoding="utf-8")
    assert collision_difference()["value"] == pytest.approx(0.007859989)
    response_text(monkeypatch, text.replace("C III", "C II"))
    assert asd.resolved_records(asd.fetch(["C+"])[0], "NIST ASD", 30) == []


def _mapped_argon_response(monkeypatch):
    level_id = "018001.000002"
    text = "\n".join(
        (
            HEADER + "\tLevel ID",
            GROUND + "\t018001.000001",
            f"3s2.3p5.(2P*<3/2>).4s\t2[3/2]*\t2\t\t11.54835442\t\t\t\t{level_id}",
            "unresolved\t2P*\t1\t\t13.0\t+x\t\tL4\t018001.000004",
            "Ar II (3s2.3p5 2P*)\tLimit\t---\t\t15.75961190\t\t\tL5\t018001.Lim001",
        )
    )
    response_text(monkeypatch, text)
    return text, level_id


def test_state_only_keeps_explicit_assignments_referential_and_isolates_missing_rows(
    monkeypatch, tmp_path
):
    _, level_id = _mapped_argon_response(monkeypatch)
    target = "Ar@1s5"
    from reactgen.cli import main as rgen
    from reactgen.export import read
    from reactgen.presentation import registered_records

    inputs = {"assign": [[target, level_id], ["Ar@1s4", "018001.999999"]]}
    config = tmp_path / "run.yaml"
    config.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["Ar"]},
                "exploration": {"families": []},
                "assessments": [{"layer": "state"}],
                "data": {
                    "operations": [
                        {
                            "id": "levels",
                            "for": ["state"],
                            "operation": "acquire",
                            "source": "asd",
                            "inputs": inputs,
                        }
                    ]
                },
            }
        ),
        encoding="utf-8",
    )
    directory = tmp_path / "run"
    assert rgen(["run", "--config", str(config), "--out", str(directory)]) == 0
    saved = read(directory)
    assert [state["id"] for state in saved["states"]] == ["Ar@ground"]
    assert {
        (result["target"], result["quantity"], result["status"])
        for result in saved["quantity_results"].values()
    } == {
        (target, "electronic_state_assignment", "review_required"),
        ("Ar@1s4", "electronic_state_assignment", "unavailable"),
    }
    report = registered_records(saved, target, "electronic_state_assignment", detail=True)
    assert report["records"][0]["term"] == "2[3/2]*"
    assert report["records"][0]["j"] == "2"
    assert (
        rgen(
            [
                "records",
                str(directory),
                "--target",
                target,
                "--quantity",
                "electronic_state_assignment",
                "--format",
                "text",
            ]
        )
        == 0
    )
    supplement = yamlio.load((directory / "evidence-supplement.yaml").read_bytes())
    (term_only,) = supplement["records"]
    assert term_only["review_scope"] == ["electronic_state_assignment"]
    assert "property" not in term_only
    assert term_only["source_declaration"]["level"]["level_id"] == level_id
    manifest = yamlio.load((directory / "run.yaml").read_bytes())
    assert {
        (attempt["request"]["target"], attempt["status"])
        for provider in manifest["providers"]
        for attempt in provider["attempts"]
    } == {(target, "produced"), ("Ar@1s4", "not_found")}


def test_asd_assigns_official_level_to_existing_state_without_nominating(monkeypatch, tmp_path):
    text, level_id = _mapped_argon_response(monkeypatch)
    target = "Ar@1s5"
    command = ["asd", "Ar", "--assign", target, level_id, "--out", str(tmp_path)]
    assert main(command) == 0
    source = tmp_path / "snapshot.yaml"
    raw = yamlio.load(source.read_bytes())
    (row,) = raw["records"]
    assert row["species"] == target
    assert row["candidate_scope"] == "reference_only"
    assert row["definition"] == "level_energy_above_ground"
    assert row["related_state"] == "Ar@ground"
    declaration = row["source_declaration"]
    assert declaration["level"]["level_id"] == level_id
    assert declaration["level"]["J"] == "2"
    assert declaration["assigned_state"] == target
    response = (tmp_path / declaration["response_path"]).read_bytes()
    assert response.decode() == text
    assert hashlib.sha256(response).hexdigest() == declaration["response_sha256"]
    assert parse_qs(urlparse(row["source"]["url"]).query)["ids_out"] == ["1"]

    case = Case(
        "one level",
        ("Ar",),
        Conditions(collision_energy_eV=12, collision_energy_frame="com"),
        limits=Limits(max_depth=1, max_atoms=1),
        supplies=("e",),
        screening=Screening(layers=("state", "thermochemistry", "energy", "reaction_evidence")),
    )
    catalog = EvidenceCatalog.load_paths((source,))
    assert target not in analyze(case, catalog).candidates.states
    request = RequestedReaction(f"e + Ar -> e + {target}", "excitation")
    case = replace(case, reactions=(request,))
    draft = analyze(case, catalog)
    assert (
        draft.query(DataRequest(request.candidate.id, "state_energy_difference_eV"))
        .document()
        .get("value")
        is None
    )
    row["status"] = "reviewed"
    source.write_text(yamlio.dump(raw), encoding="utf-8")
    reviewed = analyze(case, EvidenceCatalog.load_paths((source,)))
    assigned = reviewed.query(DataRequest(target, "electronic_state_assignment")).document()
    assert assigned["electronic_state"] == "2[3/2]°"
    assert assigned["j"] == 2
    assert "multiplicity" not in assigned
    assert reviewed.query(
        DataRequest(request.candidate.id, "state_energy_difference_eV")
    ).document()["value"] == pytest.approx(11.54835442)
    assert (
        reviewed.evaluation.reaction_assessments[request.candidate.id]["reaction_evidence"].verdict
        == "unknown"
    )

    # Duplicate official rows and a requested charge absent from the fetched spectra
    # cannot replace any previously published evidence.
    saved = source.read_bytes()
    assert main(["asd", "Ar", "--assign", "Ar@v1%3D1", level_id, "--out", str(tmp_path)]) != 0
    assert source.read_bytes() == saved
    duplicate = text + "\n" + text.splitlines()[2]
    response_text(monkeypatch, duplicate)
    assert main(command) != 0
    assert source.read_bytes() == saved
    assert (
        main(
            ["asd", "Ar", "--assign", "Ar+@level;kind=electronic", level_id, "--out", str(tmp_path)]
        )
        != 0
    )
    assert source.read_bytes() == saved


def test_source_defined_property_is_retained_without_asserting_state_existence(tmp_path):
    quantity = "source_defined_energy_eV"
    path = snapshot.write(
        tmp_path,
        "state_property",
        {"citation": "external scientific record"},
        [{"species": "Ar", "phase": "gas", "property": quantity, "value": 1, "unit": "eV"}],
    )
    loaded = EvidenceCatalog.load_paths((path,)).state(parse_state_id("Ar@ground"))
    assert loaded.preferred is not None
    assert {name for record in loaded.records for name in record.properties} == {quantity}
    assert loaded.preferred.properties[quantity].value == 1
    assert loaded.preferred.properties[quantity].unit == "eV"
    assert all(record.existence == "unknown" for record in loaded.records)
    assert all(
        prop.tier == "imported" for record in loaded.records for prop in record.properties.values()
    )


def test_asd_uses_shared_transport_and_retains_retry_originals(monkeypatch):
    text = "\n".join((HEADER, GROUND, "upper\t1P*\t1\t\t1.0\t\t0.1\tL2"))
    bodies = [IncompleteRead(b"partial", 7), text.encode("utf-8")]
    requests = []

    class Response:
        def __init__(self, url, body):
            self.url, self.body = url, body

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return None

        def read(self):
            if isinstance(self.body, Exception):
                raise self.body
            return self.body

        def geturl(self):
            return self.url

        def getcode(self):
            return 200

    def retrieve(request, **_kwargs):
        requests.append(request.full_url)
        return Response(request.full_url, bodies.pop(0))

    monkeypatch.setattr(asd.http, "urlopen", retrieve)
    monkeypatch.setattr(asd.http.time, "sleep", lambda _delay: None)
    with asd.http.session():
        first = asd.fetch(["Ar"])[0]
        second = asd.fetch(["Ar"])[0]
    assert first.lowest_eV == 1.0
    assert first.raw_response == text
    assert second.response is first.response
    assert len(requests) == 2
    assert [attempt.kind for attempt in first.response.attempts] == ["network", "ok"]
    assert first.response.attempts[0].body == b"partial"


def test_assigned_asd_network_failure_is_an_acquisition_outcome(tmp_path, monkeypatch):
    monkeypatch.setattr(
        asd,
        "fetch",
        lambda _: [asd.Levels("Ar", error="response cut off", attempt_status="failed")],
    )
    assert main(["asd", "Ar", "--assign", "Ar@1s5", "018001.000002", "--out", str(tmp_path)]) == 1
    attempts = yamlio.load((tmp_path / "attempts.yaml").read_bytes())["attempts"]
    assert attempts
    assert all(attempt["status"] == "failed" for attempt in attempts)
    assert all(attempt["request"]["target"] == "Ar@1s5" for attempt in attempts)
    assert yamlio.load((tmp_path / "snapshot.yaml").read_bytes())["records"] == []
