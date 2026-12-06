"""HTTP failures, source identity refinement and retained originals have distinct outcomes."""

import hashlib
import io
import json
from http.client import IncompleteRead
from itertools import pairwise
from urllib.error import HTTPError, URLError

import pytest

from acquire import download, http, operation, pubchem
from reactgen import adopt, structure_inputs, yamlio
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.registry import Registry
from reactgen.selection import DataSelection
from reactgen.structure import StructureUnavailable, physical_state_id


class Response:
    def __init__(self, url, body):
        self.url, self.body = url, body

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return None

    def read(self):
        return self.body

    def geturl(self):
        return self.url

    def getcode(self):
        return 200


@pytest.fixture
def clock(monkeypatch):
    state = {"time": 0.0, "sleeps": []}

    def sleep(delay):
        state["sleeps"].append(delay)
        state["time"] += delay

    monkeypatch.setattr(http.time, "monotonic", lambda: state["time"])
    monkeypatch.setattr(http.time, "sleep", sleep)
    http._last_request.clear()
    return state


def properties():
    return {
        "PropertyTable": {
            "Properties": [
                {
                    "CID": 962,
                    "MolecularFormula": "H2O",
                    "MolecularWeight": "18.015",
                    "SMILES": "O",
                    "InChI": "InChI=1S/H2O/h1H2",
                }
            ]
        }
    }


def test_every_property_and_synonym_http_request_obeys_the_same_rate_limit(clock, monkeypatch):
    starts = []

    def get(request, **kwargs):
        starts.append(clock["time"])
        payload = (
            {"InformationList": {"Information": []}}
            if "/synonyms/" in request.full_url
            else properties()
        )
        return Response(request.full_url, json.dumps(payload).encode())

    monkeypatch.setattr(http, "urlopen", get)
    assert all(identity.resolved for identity in pubchem.fetch(["962", "962"]))
    assert len(starts) == 4
    assert all(second - first >= 0.25 for first, second in pairwise(starts))


def test_formula_to_graph_lookup_only_requests_the_compound_property_page(
    tmp_path, clock, monkeypatch
):
    pytest.importorskip("rdkit.Chem")
    queries = []

    def retrieve(request, **kwargs):
        queries.append(request.full_url)
        return Response(request.full_url, json.dumps(properties()).encode())

    monkeypatch.setattr(http, "urlopen", retrieve)
    result = operation.run(
        "pubchem",
        {"species": [{"id": "H2O", "query": "962"}]},
        tmp_path,
        (DataRequest("H2O@ground", "structure_identity"),),
    )
    assert [attempt.status for attempt in result.attempts] == ["produced"]
    assert queries == [f"{pubchem.BASE}/cid/962/property/{pubchem.PROPERTIES}/JSON"]


def test_transient_responses_use_finite_backoff_and_retain_each_original(clock, monkeypatch):
    bodies = [b"busy", b"unavailable", b"source table"]
    calls = []

    def get(request, **kwargs):
        index = len(calls)
        calls.append(clock["time"])
        if index < 2:
            status = (429, 503)[index]
            headers = {"Retry-After": "1"} if status == 429 else {}
            raise HTTPError(request.full_url, status, "fixture", headers, io.BytesIO(bodies[index]))
        return Response(request.full_url, bodies[index])

    monkeypatch.setattr(http, "urlopen", get)
    result = http.get("https://example.invalid/data")
    assert result.body == bodies[-1]
    assert [attempt.status for attempt in result.attempts] == [429, 503, 200]
    assert [attempt.body for attempt in result.attempts] == bodies
    assert calls == [0, 1, 2]


def test_redirects_are_paced_and_preserve_their_original_response(clock, monkeypatch):
    starts = []

    def get(request, **kwargs):
        starts.append((request.full_url, clock["time"]))
        if len(starts) == 1:
            raise HTTPError(
                request.full_url, 302, "moved", {"Location": "/final"}, io.BytesIO(b"redirect")
            )
        return Response(request.full_url, b"final source")

    monkeypatch.setattr(http, "urlopen", get)
    result = http.get("https://pubchem.ncbi.nlm.nih.gov/start")
    assert result.body == b"final source"
    assert result.url == "https://pubchem.ncbi.nlm.nih.gov/final"
    assert [attempt.status for attempt in result.attempts] == [302, 200]
    assert [attempt.body for attempt in result.attempts] == [b"redirect", b"final source"]
    assert starts[1][1] - starts[0][1] >= 0.25


@pytest.mark.parametrize(
    ("destination", "expected_calls"), [("http://example.invalid/data", 1), ("/loop", 6)]
)
def test_redirect_downgrades_and_loops_have_a_finite_failure(
    clock, monkeypatch, destination, expected_calls
):
    def get(request, **kwargs):
        raise HTTPError(
            request.full_url, 302, "moved", {"Location": destination}, io.BytesIO(b"original")
        )

    monkeypatch.setattr(http, "urlopen", get)
    result = http.get("https://example.invalid/data")
    assert result.body is None
    assert result.failure_kind == "redirect"
    assert len(result.attempts) == expected_calls
    assert all(attempt.body == b"original" for attempt in result.attempts)


@pytest.mark.parametrize(
    ("status", "retry_after", "kind"),
    [(404, None, "not_found"), (400, None, "http_400"), (429, "3600", "http_429")],
)
def test_permanent_failures_and_long_retry_after_do_not_start_extra_requests(
    clock, monkeypatch, status, retry_after, kind
):
    def get(request, **kwargs):
        headers = {} if retry_after is None else {"Retry-After": retry_after}
        raise HTTPError(request.full_url, status, "fixture", headers, io.BytesIO(b"original error"))

    monkeypatch.setattr(http, "urlopen", get)
    result = http.get("https://example.invalid/data")
    assert result.failure_kind == kind
    assert len(result.attempts) == 1
    assert result.attempts[0].body == b"original error"
    assert clock["sleeps"] == []


def test_timeout_retry_budget_ends_with_an_explicit_failure(clock, monkeypatch):
    def get(request, **kwargs):
        raise URLError(TimeoutError("fixture timeout"))

    monkeypatch.setattr(http, "urlopen", get)
    result = http.get("https://example.invalid/data")
    assert result.body is None
    assert result.failure_kind == "timeout"
    assert len(result.attempts) == 3


def test_truncated_body_is_a_finite_failure_with_partial_originals(clock, monkeypatch):
    class Truncated(Response):
        def read(self):
            raise IncompleteRead(b"partial source", 20)

    monkeypatch.setattr(http, "urlopen", lambda request, **_: Truncated(request.full_url, b""))
    result = http.get("https://example.invalid/table")
    assert result.body is None
    assert result.failure_kind == "network"
    assert len(result.attempts) == http.MAX_ATTEMPTS
    assert all(attempt.body == b"partial source" for attempt in result.attempts)


def test_successful_originals_are_reused_only_within_the_explicit_run(clock, monkeypatch):
    calls = []

    def retrieve(request, **_):
        calls.append(request.full_url)
        return Response(request.full_url, b"original")

    monkeypatch.setattr(http, "urlopen", retrieve)
    url = "https://example.invalid/table"
    with http.session():
        first = http.get(url)
        assert http.get(url) is first
    with http.session():
        fresh = http.get(url)
        assert fresh is not first
        assert fresh.body == first.body
    assert calls == [url, url]


def test_body_cutoff_records_failure_and_allows_the_next_configured_provider(
    tmp_path, clock, monkeypatch
):
    from reactgen_workflow.config import Config
    from reactgen_workflow.runner import run

    class Truncated(Response):
        def read(self):
            raise IncompleteRead(b"partial source", 20)

    def retrieve(request, **_):
        if "first" in request.full_url:
            return Truncated(request.full_url, b"")
        payload = {"InformationList": {"Information": []}}
        if "/property/" in request.full_url:
            payload = {
                "PropertyTable": {
                    "Properties": [
                        {"CID": 23968, "MolecularFormula": "Ar", "MolecularWeight": "39.948"}
                    ]
                }
            }
        return Response(request.full_url, json.dumps(payload).encode())

    monkeypatch.setattr(http, "urlopen", retrieve)
    config = tmp_path / "config.yaml"
    config.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["Ar"]},
                "exploration": {"families": []},
                "assessments": [],
                "data": {
                    "operations": [
                        {
                            "id": "cutoff",
                            "operation": "acquire",
                            "source": "pubchem",
                            "inputs": {"queries": {"Ar": "first"}},
                            "for": ["delivery"],
                        },
                        {
                            "id": "fallback",
                            "operation": "acquire",
                            "source": "pubchem",
                            "inputs": {"queries": {"Ar": "23968"}},
                            "for": ["delivery"],
                        },
                    ]
                },
                "output": {"directory": "run"},
                "delivery": {"quantities": {"per_state": ["mass_amu"]}},
            }
        ),
        encoding="utf-8",
    )
    report = run(Config.load(config)).report
    assert [row["status"] for row in report["providers"]] == ["failed", "completed"]
    assert report["providers"][0]["attempts"][0]["status"] == "failed"
    assert report["providers"][1]["attempts"][0]["status"] == "produced"
    assert report["status"] == "incomplete"  # Imported mass still requires scientific review.
    saved = yamlio.load((tmp_path / "run/run.yaml").read_bytes())
    assert saved["providers"] == report["providers"]


@pytest.mark.parametrize(
    "synonyms",
    [
        {"InformationList": [{}]},
        {"InformationList": {"Information": ["bad row"]}},
        {"InformationList": {"Information": [{"Synonym": "not a list"}]}},
        {"InformationList": {"Information": [{"CID": 1, "Synonym": ["wrong compound"]}]}},
    ],
)
def test_optional_synonym_schema_failure_keeps_primary_data_and_all_originals(
    tmp_path, clock, monkeypatch, synonyms
):
    originals = []

    def get(request, **kwargs):
        payload = synonyms if "/synonyms/" in request.full_url else properties()
        body = json.dumps(payload).encode()
        originals.append(body)
        return Response(request.full_url, body)

    def missing_graph(*args):
        raise StructureUnavailable("RDKit is unavailable")

    monkeypatch.setattr(http, "urlopen", get)
    monkeypatch.setattr(pubchem, "bind_structure", missing_graph)
    out = tmp_path / "acquired"
    result = operation.run(
        "pubchem",
        {"species": [{"id": "H2O", "query": "962"}]},
        out,
        (DataRequest("H2O@ground", "mass_amu"), DataRequest("H2O@ground", "structure_identity")),
    )
    mass, structure = result.attempts
    assert mass.status == "produced"
    assert mass.identified_target != mass.request.target
    assert structure.status == "identity_unresolved"
    assert "RDKit" in structure.reason
    document = yamlio.load(result.artifacts["snapshot"].read_bytes())
    record = next(row for row in document["records"] if row.get("property") == "mass_amu")
    graph = next(
        row for row in document["records"] if "structure_identity" in row.get("review_scope", ())
    )
    assert record["species"] == mass.identified_target
    assert record["value"] == 18.015
    assert graph["structure"] == "smiles:O"
    assert graph["status"] == "imported"
    assert graph["candidate_scope"] == "reference_only"
    assert physical_state_id(graph["species"]) == structure.identified_target
    monkeypatch.setattr(structure_inputs, "bind_structure", missing_graph)
    outcome = structure_inputs.structure_input(
        DataRequest("H2O@ground", "structure_identity"),
        EvidenceCatalog.load_paths((result.artifacts["snapshot"],)),
        DataSelection(),
    )
    assert outcome["status"] == "not_supported"
    assert "RDKit" in outcome["reason"]
    acquisition = record["source_declaration"]["acquisition"]
    assert acquisition["issues"][0]["kind"] == "schema"
    assert acquisition["issues"][0]["operation"] == "synonyms"
    for attempt, original in zip(acquisition["http_attempts"], originals, strict=True):
        reference = attempt["acquisition"]
        assert (out / reference["raw_path"]).read_bytes() == original
        assert hashlib.sha256(original).hexdigest() == reference["sha256"]
    registry = tmp_path / "registry"
    registry.mkdir()
    assert adopt.adopt(result.artifacts["snapshot"], registry).values == 2
    out.rename(tmp_path / "moved-source")
    stored = [
        record
        for item in Registry.load(registry).species.values()
        for record in item.records
        if physical_state_id(record.candidate.id)
        in {mass.identified_target, structure.identified_target}
    ]
    assert len(stored) == 2
    assert any(record.candidate.structure == "smiles:O" for record in stored)
    for saved in stored:
        assert saved.status == "imported"
        for attempt in saved.source_declaration["acquisition"]["http_attempts"]:
            reference = attempt["acquisition"]
            raw = (registry / reference["raw_path"]).read_bytes()
            assert hashlib.sha256(raw).hexdigest() == reference["sha256"]


@pytest.mark.parametrize(
    "body",
    [
        b"not JSON",
        b'{"PropertyTable":{"Properties":[{"CID":true}]}}',
        b'{"PropertyTable":{"Properties":[{"CID":962,"SMILES":{}}]}}',
        b'{"PropertyTable":{"Properties":[{"CID":1,"MolecularFormula":"H2O"}]}}',
        b'{"PropertyTable":{"Properties":[{"CID":962,"MolecularWeight":"nan"}]}}',
    ],
)
def test_invalid_primary_payload_is_failed_and_retains_the_response(
    tmp_path, clock, monkeypatch, body
):
    monkeypatch.setattr(http, "urlopen", lambda request, **kwargs: Response(request.full_url, body))
    result = operation.run(
        "pubchem",
        {"species": [{"id": "H2O", "query": "962"}]},
        tmp_path,
        (DataRequest("H2O@ground", "mass_amu"),),
    )
    assert result.attempts[0].status == "failed"
    document = yamlio.load(result.artifacts["snapshot"].read_bytes())
    assert document["records"] == []
    reference = document["source"]["acquisition"]["http_attempts"][0]["acquisition"]
    assert (tmp_path / reference["raw_path"]).read_bytes() == body
    identity = yamlio.load(result.artifacts["identity"].read_bytes())["identity"][0]
    assert identity["failure_kind"] == "schema"


@pytest.mark.parametrize(
    ("formula", "verdict"),
    [("H2O", "records_staged"), ("CO2", "wrong_compound"), (None, "unresolved")],
)
def test_source_mass_requires_an_independently_matching_composition(
    tmp_path, clock, monkeypatch, formula, verdict
):
    def get(request, **kwargs):
        payload = properties()
        if "/synonyms/" in request.full_url:
            payload = {"InformationList": {"Information": []}}
        else:
            payload["PropertyTable"]["Properties"][0]["MolecularFormula"] = formula
        return Response(request.full_url, json.dumps(payload).encode())

    monkeypatch.setattr(http, "urlopen", get)
    result = operation.run(
        "pubchem",
        {"species": [{"id": "H2O", "query": "962"}]},
        tmp_path,
        (DataRequest("H2O@ground", "mass_amu"),),
    )
    assert (
        yamlio.load(result.artifacts["identity"].read_bytes())["identity"][0]["verdict"] == verdict
    )
    records = yamlio.load(result.artifacts["snapshot"].read_bytes())["records"]
    if formula == "H2O":
        assert result.attempts[0].status == "produced"
        assert next(row["value"] for row in records if row.get("property") == "mass_amu") == 18.015
    else:
        assert result.attempts[0].status == "identity_unresolved"
        assert not records


def test_a_validated_source_graph_binds_all_its_quantities_without_changing_originals(
    tmp_path, clock, monkeypatch
):
    def get(request, **kwargs):
        payload = (
            {"InformationList": {"Information": []}}
            if "/synonyms/" in request.full_url
            else properties()
        )
        return Response(request.full_url, json.dumps(payload).encode())

    declared = parse_state_id("H2O@ground;structure=smiles:O")
    graph = parse_state_id(physical_state_id(declared.id))

    def water_graph(target, smiles):
        assert target.composition == graph.composition
        assert target.charge == 0
        assert smiles == "O"
        return graph

    monkeypatch.setattr(http, "urlopen", get)
    monkeypatch.setattr(pubchem, "bind_structure", water_graph)
    result = operation.run(
        "pubchem",
        {"species": [{"id": "H2O", "query": "962"}]},
        tmp_path,
        (DataRequest("H2O@ground", "mass_amu"), DataRequest(graph.id, "mass_amu")),
    )
    assert all(attempt.status == "produced" for attempt in result.attempts)
    assert result.attempts[0].identified_target == graph.id
    assert result.attempts[1].identified_target is None
    records = yamlio.load(result.artifacts["snapshot"].read_bytes())["records"]
    assert len(records) == 2
    for record in records:
        assert record["species"] == graph.id
        assert record["structure"] == graph.structure
        assert record["status"] == "imported"
        assert record["source_identity"]["inChI"] == "InChI=1S/H2O/h1H2"
        declaration = record["source_declaration"]
        assert declaration["smiles"] == "O"
        assert declaration["cid"] == 962
        assert declaration["acquisition"]["request"]["target"] == "H2O@ground"
    assert next(record for record in records if record.get("property"))["value"] == 18.015


def test_one_nominal_request_does_not_choose_between_two_identified_isomers(
    tmp_path, clock, monkeypatch
):
    def get(request, **kwargs):
        if "/synonyms/" in request.full_url:
            payload = {"InformationList": {"Information": []}}
        else:
            ethanol = "/702/" in request.full_url
            payload = {
                "PropertyTable": {
                    "Properties": [
                        {
                            "CID": 702 if ethanol else 8254,
                            "MolecularFormula": "C2H6O",
                            "MolecularWeight": "46.07",
                            "SMILES": "CCO" if ethanol else "COC",
                            "InChI": "InChI=1S/C2H6O/" + ("ethanol" if ethanol else "ether"),
                        }
                    ]
                }
            }
        return Response(request.full_url, json.dumps(payload).encode())

    def missing_graph(*args):
        raise StructureUnavailable("graph validation unavailable")

    monkeypatch.setattr(http, "urlopen", get)
    monkeypatch.setattr(pubchem, "bind_structure", missing_graph)
    result = operation.run(
        "pubchem",
        {
            "species": [
                {"id": "C2H6O", "query": "702"},
                {"id": "C2H6O", "query": "8254"},
            ]
        },
        tmp_path,
        (DataRequest("C2H6O@ground", "mass_amu"),),
    )
    assert result.attempts[0].status == "identity_unresolved"
    assert result.attempts[0].identified_target is None
    records = yamlio.load(result.artifacts["snapshot"].read_bytes())["records"]
    assert len({row["species"] for row in records if row.get("property") == "mass_amu"}) == 2


def test_a_known_graph_inventory_contradiction_does_not_create_a_structure_record(
    tmp_path, clock, monkeypatch
):
    def get(request, **kwargs):
        payload = (
            {"InformationList": {"Information": []}}
            if "/synonyms/" in request.full_url
            else properties()
        )
        return Response(request.full_url, json.dumps(payload).encode())

    def contradiction(*args):
        raise ValueError("SMILES composition or charge contradicts its input state")

    monkeypatch.setattr(http, "urlopen", get)
    monkeypatch.setattr(pubchem, "bind_structure", contradiction)
    result = operation.run(
        "pubchem",
        {"species": [{"id": "H2O", "query": "962"}]},
        tmp_path,
        (DataRequest("H2O@ground", "structure_identity"),),
    )
    assert result.attempts[0].status == "identity_unresolved"
    assert "contradicts" in result.attempts[0].reason
    assert yamlio.load(result.artifacts["snapshot"].read_bytes())["records"] == []


def test_source_nuclides_cannot_be_lost_through_an_otherwise_valid_graph(
    tmp_path, clock, monkeypatch
):
    originals = []

    def get(request, **kwargs):
        payload = (
            {"InformationList": {"Information": []}}
            if "/synonyms/" in request.full_url
            else properties()
        )
        if "PropertyTable" in payload:
            payload["PropertyTable"]["Properties"][0]["InChI"] += "/i1+1"
        body = json.dumps(payload).encode()
        originals.append(body)
        return Response(request.full_url, body)

    def graph_without_nuclides(*args):
        pytest.fail("known source isotope loss must be rejected before graph binding")

    monkeypatch.setattr(http, "urlopen", get)
    monkeypatch.setattr(pubchem, "bind_structure", graph_without_nuclides)
    result = operation.run(
        "pubchem",
        {"species": [{"id": "H2O", "query": "962"}]},
        tmp_path,
        (DataRequest("H2O@ground", "structure_identity"), DataRequest("H2O@ground", "mass_amu")),
    )
    assert all(attempt.status == "identity_unresolved" for attempt in result.attempts)
    assert all("nuclides" in attempt.reason for attempt in result.attempts)
    document = yamlio.load(result.artifacts["snapshot"].read_bytes())
    assert document["records"] == []
    for attempt, original in zip(
        document["source"]["acquisition"]["http_attempts"], originals, strict=True
    ):
        assert (tmp_path / attempt["acquisition"]["raw_path"]).read_bytes() == original
    goal = structure_inputs.structure_input(
        DataRequest("H2O@ground", "structure_identity"),
        EvidenceCatalog.load_paths((result.artifacts["snapshot"],)),
        DataSelection(),
    )
    assert goal["status"] != "available"


def test_download_conversion_and_adoption_retain_retry_responses(tmp_path, clock, monkeypatch):
    body = (
        b"phase: gas\nspecies:\n- name: Ar\n  composition: {Ar: 1}\n"
        b"  thermo: {model: NASA7, temperature-ranges: [200, 1000], "
        b"data: [[2.5, 0, 0, 0, 0, 0, 0]]}\n"
    )
    calls = []

    def get(request, **kwargs):
        calls.append(request.full_url)
        if len(calls) == 1:
            raise HTTPError(
                request.full_url, 503, "busy", {}, io.BytesIO(b"original retry response")
            )
        return Response(request.full_url, body)

    monkeypatch.setattr(http, "urlopen", get)
    catalog = tmp_path / "catalog.yaml"
    catalog.write_text(
        yamlio.dump(
            {
                "sources": [
                    {
                        "source_id": "rates",
                        "file": "https://example.invalid/rates.txt",
                        "format": "yaml",
                    }
                ]
            }
        ),
        encoding="utf-8",
    )
    out = tmp_path / "provider"
    download_dir = tmp_path / "download"
    receipt = download.fetch_file("rates", catalog, download_dir)
    failed, accepted = [entry["acquisition"] for entry in receipt["http_attempts"]]
    assert (download_dir / failed["raw_path"]).read_bytes() == b"original retry response"
    assert accepted["raw_path"] == receipt["file"]
    assert len([p for p in download_dir.rglob("*") if p.is_file() and p.read_bytes() == body]) == 1
    result = operation.run("nasa", {"file": download_dir / receipt["file"], "species": ["Ar"]}, out)
    document = yamlio.load(result.artifacts["snapshot"].read_bytes())
    attempts = document["acquisition"]["http_attempts"]
    assert [attempt["status"] for attempt in attempts] == [503, 200]
    assert attempts[1]["acquisition"]["raw_path"] == document["acquisition"]["raw_path"]
    for attempt in attempts:
        reference = attempt["acquisition"]
        assert (
            hashlib.sha256((out / reference["raw_path"]).read_bytes()).hexdigest()
            == reference["sha256"]
        )
    registry = tmp_path / "registry"
    registry.mkdir()
    assert adopt.adopt(result.artifacts["snapshot"], registry).values > 0
    out.rename(tmp_path / "moved-provider")
    record = EvidenceCatalog.load_paths((registry,)).state_records[0]
    saved = record.source_declaration["snapshot_source"]["acquisition"]["http_attempts"]
    assert [attempt["status"] for attempt in saved] == [503, 200]
    for attempt in saved:
        reference = attempt["acquisition"]
        assert (registry / reference["raw_path"]).is_file()
