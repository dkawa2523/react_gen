"""Selected workflow results remain useful after separation from their evidence directory."""

import shutil
from hashlib import sha256
from pathlib import Path

import pytest

from reactgen import delivery, export, yamlio
from reactgen.chemistry import candidate_state, parse_state_id
from reactgen.cli import main
from reactgen.evidence import EvidenceCatalog
from reactgen.presentation import registered_records
from reactgen.records import Property, StateRecord, Thermo
from reactgen.result_validation import validate_result
from reactgen.structure import StructureUnavailable, structure_key
from reactgen.text_output import records_text
from reactgen.units import JOULE_PER_EV
from reactgen_workflow import runner
from reactgen_workflow.config import Config
from reactgen_workflow.runner import run


def _hydrogen(tmp_path, registry, requirements, out="run", *, views=()):
    config = yamlio.load(Path("cases/h_ionization/config.yaml").read_bytes())
    config["data"]["initial"] = [str(registry.resolve())]
    config["delivery"]["quantities"] = requirements
    config["output"] = {"directory": out, "views": list(views)}
    path = tmp_path / "config.yaml"
    path.write_text(yamlio.dump(config), encoding="utf-8")
    return run(Config.load(path))


def test_nasa_pair_handoff_recomputes_both_values_from_the_same_state_models(tmp_path):
    config = yamlio.load(Path("cases/h2_thermochemistry/config.yaml").read_bytes())
    config["data"]["initial"] = [str(Path("registry").resolve())]
    config["delivery"]["quantities"] = {"per_reaction": ["standard_thermochemistry_pair"]}
    path = tmp_path / "pair.yaml"
    path.write_text(yamlio.dump(config), encoding="utf-8")
    result = run(Config.load(path, out=tmp_path / "run"))
    assert result.complete
    handoff = tmp_path / "portable"
    delivery.write_delivery(result.directory, handoff)
    package = delivery.read_delivery(handoff)
    values = package["quantities"]
    (pair,) = [value for value in values.values() if "components" in value]
    assert len(values) == 3
    assert pair["conditions"] == {"temperature_K": 500, "standard_pressure_Pa": 100000}
    assert pair["thermal_basis"]["model"] == "NASA7"
    assert sorted(row["coefficient"] for row in pair["thermal_basis"]["states"]) == [-1, 2]
    enthalpy, gibbs = (values[pair["components"][role]] for role in ("enthalpy", "gibbs"))
    saved = export.read(result.directory)
    listing = registered_records(saved, pair["request"]["target"], "standard_thermochemistry_pair")
    assert len(listing["quantity_results"]) == 3
    assert {row["quantity"] for row in listing["quantity_results"]} == {
        "standard_thermochemistry_pair",
        "delta_h_standard_eV",
        "delta_g_eV",
    }
    refs = [row["record_ref"] for row in listing["records"]]
    assert sorted(refs) == sorted(set(enthalpy["sources"]) | set(gibbs["sources"]))
    # Gas-phase H2 dissociation is endothermic. At 500 K its positive entropy
    # change puts Delta G below Delta H; the package retains the eV/event scale.
    assert 0 < gibbs["value"] < enthalpy["value"] < 5
    assert gibbs["unit"] == enthalpy["unit"] == "eV"
    mutable = handoff / "delivery.yaml"
    enthalpy["value"] += 0.1
    mutable.write_text(yamlio.dump(package), encoding="utf-8")
    with pytest.raises(ValueError, match="thermal model"):
        delivery.read_delivery(handoff)
    enthalpy["value"] -= 0.1
    pair["conditions"]["temperature_K"] = 600
    mutable.write_text(yamlio.dump(package), encoding="utf-8")
    with pytest.raises(ValueError, match="point"):
        delivery.read_delivery(handoff)
    pair["conditions"]["temperature_K"] = 500
    enthalpy["operation"] = "direct_standard_reaction_quantity"
    mutable.write_text(yamlio.dump(package), encoding="utf-8")
    with pytest.raises(ValueError, match="component operation"):
        delivery.read_delivery(handoff)


def test_thermochemical_method_survives_handoff_and_rejects_changed_comparison(tmp_path):
    config = yamlio.load(Path("cases/h2_thermochemistry/methods.yaml").read_bytes())
    del config["calculations"]
    for method in config["assessments"][1]["methods"]:
        del method["calculation"], method["judge_by"]
    config["data"]["initial"] = [str(Path("registry").resolve())]
    config["data"]["selection"] = {
        "quantities": {
            rule["quantity"]: {"mode": "only", "methods": ["calculated"]}
            for rule in config["assessments"][1]["methods"]
        }
    }
    config["output"] = {"directory": "run"}
    path = tmp_path / "config.yaml"
    path.write_text(yamlio.dump(config), encoding="utf-8")
    result = run(Config.load(path))
    assert result.complete
    assert all(
        item["reference_providers"] == ["NASA"] for item in result.report["assessment_methods"]
    )
    saved = export.read(result.directory, verify_views=True)
    key = saved["delivery"]["required_keys"][0]
    value = saved["quantity_results"][key]
    assert set(value["method_results"]) == {"reference"}
    assert value["selected_method"] == "reference"
    request = value["request"]
    text = records_text(
        registered_records(saved, request["target"], request["quantity"]), detail=True
    )
    assert "judge_by: reference" in text
    assert "reference selection:" in text
    assert "methods=calculated" in text
    assert "reference (selected): available" in text
    for name, point in value["method_results"]["reference"]["conditions"].items():
        assert f"{name}={point}" in text
    handoff = tmp_path / "delivery"
    delivery.write_delivery(result.directory, handoff)
    package = delivery.read_delivery(handoff)
    portable = package["quantities"][key]
    assert portable["selected_method"] == "reference"
    assert portable["selection_policy"]["reference_providers"] == ["NASA"]
    source_rules = portable["selection_policy"]["reference_selection"]
    assert source_rules == {"mode": "only", "methods": ["calculated"]}
    assert portable["value"] == value["method_results"]["reference"]["value"]
    value["method_results"]["reference"]["value"] += 1
    with pytest.raises(ValueError, match="method_results"):
        validate_result(saved)
    source_rules["methods"] = ["measured"]
    (handoff / "delivery.yaml").write_text(yamlio.dump(package), encoding="utf-8")
    with pytest.raises(ValueError, match="source selection"):
        delivery.read_delivery(handoff)
    source_rules["methods"] = ["calculated"]
    portable["selection_policy"]["reference_providers"] = ["nist_webbook"]
    (handoff / "delivery.yaml").write_text(yamlio.dump(package), encoding="utf-8")
    with pytest.raises(ValueError, match="selected database"):
        delivery.read_delivery(handoff)

    # ATcT supplies H and H2 formation enthalpies in the same registry; those
    # records cannot supply the selected NASA7 finite-temperature model.
    for method in config["assessments"][1]["methods"]:
        method["reference"] = {"local": True, "providers": ["ATcT"]}
    path.write_text(yamlio.dump(config), encoding="utf-8")
    restricted = run(Config.load(path, out=tmp_path / "restricted"))
    assert not restricted.complete
    saved = export.read(restricted.directory)
    for target in saved["delivery"]["required_keys"]:
        outcome = saved["quantity_results"][target]
        assert outcome["selection_policy"]["reference_providers"] == ["atct"]
        assert outcome["method_results"]["reference"]["status"] != "available"


def test_delivered_reaction_keeps_the_method_and_verdict_of_its_own_comparison(tmp_path):
    doc = yamlio.load(Path("cases/ar/energy_methods.yaml").read_bytes())
    rule = doc["assessments"][1]["methods"][0]
    del rule["calculation"]
    rule.update(reference={"local": True}, judge_by="reference")
    del doc["data"]["operations"]
    doc["data"]["initial"] = [str(Path("registry").resolve())]
    path = tmp_path / "config.yaml"
    path.write_text(yamlio.dump(doc), encoding="utf-8")
    result = run(Config.load(path, out=tmp_path / "run"))
    handoff = tmp_path / "delivery"
    package = delivery.write_delivery(result.directory, handoff)
    claims = [row["assessments"]["energy_relation"] for row in package["reactions"]]
    claim = next(row for row in claims if "method_verdicts" in row)
    assert claim["method_verdicts"] == {"reference": claim["verdict"]}
    assert (claim["selected_method"] == "reference") == (claim["verdict"] in {"pass", "fail"})
    claim["selected_method"] = "calculation"
    (handoff / "delivery.yaml").write_text(yamlio.dump(package), encoding="utf-8")
    with pytest.raises(ValueError, match="method verdict"):
        delivery.read_delivery(handoff)


@pytest.mark.parametrize("missing_scope", [False, True])
def test_mixed_network_delivers_branch_specific_quantities(tmp_path, missing_scope):
    config = yamlio.load(Path("cases/h_ionization/config.yaml").read_bytes())
    config["data"]["initial"] = [str(Path("registry").resolve())]
    config["exploration"].update(
        families=["neutral", "electron"], processes=["electron:ionization", "elastic"]
    )
    config["exploration"]["limits"]["max_depth"] = 3
    config["output"] = {"directory": "run"}
    # Ionization and its family-qualified spelling overlap, but only one curve is owed.
    # The neutral relaxation selector includes elastic H + H; it does not include e + H.
    rules = [
        {"quantity": "cross_section", "process": "ionization"},
        {"quantity": "cross_section", "family": "electron", "process": "ionization"},
        {"quantity": "state_energy_difference_eV", "process": "neutral:energy_relaxation"},
    ]
    if missing_scope:
        rules.extend(
            [
                {"quantity": "cross_section", "family": "ion"},
                {"quantity": "cross_section", "process": "ion:source:measurement/v2"},
            ]
        )
    config["delivery"] = {"quantities": {"per_reaction": rules}}
    path = tmp_path / "config.yaml"
    path.write_text(yamlio.dump(config), encoding="utf-8")
    result = run(Config.load(path))
    assert result.complete == (not missing_scope)
    saved = export.read(result.directory, verify_views=True)
    manifest = tmp_path / "handoff"
    delivery.write_delivery(result.directory, manifest)
    package = delivery.read_delivery(manifest)
    assert {row["id"] for row in package["reactions"]} == {row["id"] for row in saved["reactions"]}
    assert any(
        row["family"] == "electron" and row["process"] == "elastic" for row in package["reactions"]
    )
    (ionization,) = [
        row
        for row in package["reactions"]
        if row["family"] == "electron" and row["process"] == "ionization"
    ]
    (neutral,) = [
        row
        for row in package["reactions"]
        if row["family"] == "neutral" and row["process"] == "elastic"
    ]
    delivered = {
        (q["request"]["target"], q["request"]["quantity"]): q
        for q in package["quantities"].values()
    }
    assert delivered.keys() == {
        (ionization["id"], "cross_section"),
        (neutral["id"], "state_energy_difference_eV"),
    }
    assert set(package["quantities"]) == set(saved["delivery"]["required_keys"])
    assert delivered[neutral["id"], "state_energy_difference_eV"]["value"] == 0
    assert delivered[ionization["id"], "cross_section"]["curve"]["observable"] == "ionization"
    if missing_scope:
        issue = {
            "reason": "no_reactions_matching_quantity_scope",
            "family": "ion",
            "quantity": "cross_section",
        }
        issues = [issue, issue | {"process": "source:measurement/v2"}]
        assert saved["delivery"]["excluded"] == issues
        assert package["source_run"]["scope_issues"] == issues
        assert package["source_run"]["unavailable_requests"] == []
        package["source_run"]["scope_issues"][0]["family"] = "electron"
        (manifest / "delivery.yaml").write_text(yamlio.dump(package), encoding="utf-8")
        with pytest.raises(ValueError, match="overlaps eligible reactions"):
            delivery.read_delivery(manifest)


def test_selected_curve_is_movable_checksummed_and_preserves_the_original_notice(tmp_path):
    registry = tmp_path / "registry"
    shutil.copytree("registry", registry)
    result = _hydrogen(tmp_path, registry, {"per_reaction": ["cross_section"]})
    output = tmp_path / "delivery"
    assert main(["export", str(result.directory), "--out", str(output)]) == 0
    package = delivery.read_delivery(output)
    (value,) = package["quantities"].values()
    curve = value["curve"]
    entry = value["sources"][curve["id"]]
    assert curve["axis_unit"] == "eV"
    assert curve["unit"] == "m2"
    assert entry["declared_terms"]["record"]["license"]["name"] == "CC BY 4.0"
    assert entry["source"]["record_id"] == "D108105"
    assert curve["observable"] == "ionization"
    assert "evidence" not in package["reactions"][0]
    canonical = export.read(result.directory)
    assert [reaction["id"] for reaction in package["reactions"]] == canonical["delivery"][
        "reaction_ids"
    ]
    assert (
        package["source_run"]["result_sha256"]
        == sha256((result.directory / "candidates/result.yaml").read_bytes()).hexdigest()
    )
    original = registry / "assets/electron/iaea_D108105.csv"
    assert (output / curve["asset"]["path"]).read_bytes() == original.read_bytes()
    original.write_bytes(b"changed")
    retry = tmp_path / "retry"
    assert main(["export", str(result.directory), "--out", str(retry)]) == 2
    assert not retry.exists()
    original.unlink()
    retry.mkdir()
    assert main(["export", str(result.directory), "--out", str(retry)]) == 2
    assert not list(retry.iterdir())
    shutil.rmtree(registry)
    shutil.rmtree(result.directory)
    moved = tmp_path / "moved"
    output.rename(moved)
    assert delivery.read_delivery(moved) == package
    document = moved / "delivery.yaml"
    original_manifest = document.read_bytes()
    wrong_family = yamlio.load(original_manifest)
    wrong_family["reactions"][0]["family"] = "unknown_family"
    document.write_text(yamlio.dump(wrong_family), encoding="utf-8")
    with pytest.raises(ValueError, match="family"):
        delivery.read_delivery(moved)
    altered = yamlio.load(original_manifest)
    (altered_value,) = altered["quantities"].values()
    altered_curve = altered_value["curve"]
    altered_curve["validity"]["minimum"] = 13.6
    document.write_text(yamlio.dump(altered), encoding="utf-8")
    with pytest.raises(ValueError, match="curve contradicts its selected source"):
        delivery.read_delivery(moved)
    for field, replacement in (
        ("axis_unit", "J"),
        ("independent_variable", "ion_energy"),
        ("parameter_units", {"x": "J"}),
    ):
        altered = yamlio.load(original_manifest)
        (q,) = altered["quantities"].values()
        q["curve"][field] = replacement
        document.write_text(yamlio.dump(altered), encoding="utf-8")
        with pytest.raises(ValueError, match="selected source"):
            delivery.read_delivery(moved)
    altered = yamlio.load(original_manifest)
    (q,) = altered["quantities"].values()
    q["sources"][curve["id"]]["table_sha256"] = "0" * 64
    document.write_text(yamlio.dump(altered), encoding="utf-8")
    with pytest.raises(ValueError, match="table reference"):
        delivery.read_delivery(moved)
    document.write_bytes(original_manifest)
    (moved / curve["asset"]["path"]).write_bytes(b"modified after export")
    with pytest.raises(ValueError, match="checksum"):
        delivery.read_delivery(moved)


def test_curve_can_be_tabulated_in_joules_with_validity_in_electronvolts(tmp_path):
    registry = tmp_path / "registry"
    shutil.copytree("registry", registry)
    record = registry / "reactions/electron/e__H.yaml"
    document = yamlio.load(record.read_bytes())
    (dataset,) = document["channels"][0]["data"]["datasets"]
    table = registry / dataset["asset"]["path"]
    rows = table.read_text().splitlines()[1:]
    converted = "".join(
        f"{float(energy) * JOULE_PER_EV},{sigma}\n"
        for energy, sigma in (row.split(",") for row in rows)
    ).encode()
    table.write_bytes(converted)
    dataset.update(parameter_units={"x": "J"})
    dataset["asset"]["sha256"] = sha256(converted).hexdigest()
    record.write_text(yamlio.dump(document), encoding="utf-8")
    result = _hydrogen(tmp_path, registry, {"per_reaction": ["cross_section"]})
    out = tmp_path / "handoff"
    assert main(["export", str(result.directory), "--out", str(out)]) == 0
    (quantity,) = delivery.read_delivery(out)["quantities"].values()
    curve = quantity["curve"]
    assert (curve["axis_unit"], curve["validity"]["unit"]) == ("J", "eV")
    assert (out / curve["asset"]["path"]).read_bytes() == converted


def test_pending_branch_only_delivers_a_curve_if_independently_requested(tmp_path):
    required = {"per_reaction": ["cross_section", "rate_coefficient"]}
    pending = _hydrogen(tmp_path, Path("registry"), required)
    assert not pending.complete
    source = export.read(pending.directory)
    ((identifier, disposition),) = [
        (row["target"], row["disposition"]) for row in source["delivery"]["coverage"]
    ]
    assert disposition == "pending"
    assert any(
        row["quantity"] == "cross_section" and row["status"] == "available"
        for row in source["quantity_results"].values()
    )
    for explicit in (False, True):
        result = pending
        if explicit:
            required["targets"] = {"curve": {"target": identifier, "quantity": "cross_section"}}
            result = _hydrogen(tmp_path, Path("registry"), required, "explicit-run")
        dest = tmp_path / ("explicit" if explicit else "branch")
        assert main(["export", str(result.directory), "--out", str(dest)]) == 1
        package = delivery.read_delivery(dest)
        assert package["source_run"]["coverage"] == {"pending": 1}
        assert (
            package["source_run"]["unavailable_requests"][0]["request"]["quantity"]
            == "rate_coefficient"
        )
        assert package["reactions"] == []
        assert bool(package["quantities"]) == explicit
        assert [row["id"] for row in package["independent_reaction_targets"]] == (
            [identifier] if explicit else []
        )
        assert (dest / "assets").exists() == explicit


def test_handoff_recovers_an_intact_canonical_result_after_auxiliary_io_failure(
    tmp_path, monkeypatch
):
    def failed(*args, **kwargs):
        raise OSError("disk full writing configured view")

    dest = tmp_path / "delivery"
    monkeypatch.setattr(runner, "publish_view", failed)
    with pytest.raises(export.PartialOutputError):
        _hydrogen(
            tmp_path,
            Path("registry"),
            {"per_reaction": ["cross_section"]},
            views=({"kind": "report"},),
        )
    assert main(["export", str(tmp_path / "run"), "--out", str(dest)]) == 1
    result = delivery.read_delivery(dest)
    assert result["source_run"]["output_publication"] == "incomplete"
    assert result["source_run"]["completion"]["delivery"]
    assert result["source_run"]["completion"]["forced_providers"]
    assert len(result["reactions"]) == 1


def test_foreign_mass_and_nasa7_retain_the_requested_state_and_units(tmp_path, monkeypatch):
    state = parse_state_id("He")
    model = Thermo(
        (2.5, 0, 0, 0, 0, 0, 1),
        (2.5, 0, 0, 0, 0, 0, 1),
        200,
        1000,
        6000,
        phase="gas",
        standard_pressure_Pa=100000,
        tier="reviewed",
        review_scope=("thermochemical_model",),
    )
    mass = Property(4.0, "amu", tier="reviewed", status="reviewed", review_scope=("mass_amu",))
    record = StateRecord("He model", state, thermo=model, properties={"mass_amu": mass})
    catalog = EvidenceCatalog(state_records=(record,))
    monkeypatch.setattr(EvidenceCatalog, "load_paths", lambda *args: catalog)
    path = tmp_path / "config.yaml"
    path.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["Ar"]},
                "exploration": {"families": []},
                "assessments": [],
                "output": {"directory": "run"},
                "delivery": {
                    "quantities": {
                        "targets": {
                            "mass": {"target": state.id, "quantity": "mass_amu"},
                            "model": {
                                "target": state.id,
                                "quantity": "thermochemical_model",
                                "reference": {"temperature_K": 350, "standard_pressure_Pa": 100000},
                            },
                        }
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    result = run(Config.load(path))
    assert result.complete
    dest = tmp_path / "delivery"
    delivery.write_delivery(result.directory, dest)
    package = delivery.read_delivery(dest)
    states = {item["id"]: item for item in package["states"]}
    assert states[state.id]["composition"] == {"He": 1}
    assert state.id not in package["supply_state_ids"]
    values = {row["request"]["quantity"]: row for row in package["quantities"].values()}
    assert values["mass_amu"]["value"] == 4
    assert values["mass_amu"]["unit"] == "amu"
    thermal = values["thermochemical_model"]
    assert thermal["model"]["low"] == list(model.low)
    assert thermal["model"]["high"] == list(model.high)
    assert thermal["model"]["standard_pressure_Pa"] == 100000
    assert thermal["sources"][thermal["selected_record_refs"][0]]["target"] == state.id
    assert not (dest / "assets").exists()
    original = thermal["model"]
    for changes, error in (
        ({"standard_pressure_Pa": 101325}, "cover the requested"),
        ({"t_min": 400}, "cover the requested"),
        ({"high": [9, *model.high[1:]]}, "selected source"),
    ):
        thermal["model"] = original | changes
        (dest / "delivery.yaml").write_text(yamlio.dump(package), encoding="utf-8")
        with pytest.raises(ValueError, match=error):
            delivery.read_delivery(dest)
    thermal["model"] = original
    source = thermal["sources"][thermal["selected_record_refs"][0]]
    entry = source["quantities"]["thermochemical_model"]
    with monkeypatch.context() as change:
        change.setitem(entry, "review_scope", ["state_existence"])
        (dest / "delivery.yaml").write_text(yamlio.dump(package), encoding="utf-8")
        with pytest.raises(ValueError, match="reviewed thermal model"):
            delivery.read_delivery(dest)
    for policy in ({"record": "unselected"}, {"mode": "only", "methods": ["measured"]}):
        with monkeypatch.context() as change:
            change.setitem(thermal, "selection_policy", policy)
            (dest / "delivery.yaml").write_text(yamlio.dump(package), encoding="utf-8")
            with pytest.raises(ValueError, match="source selection"):
                delivery.read_delivery(dest)
    del thermal["model"]["high"]
    (dest / "delivery.yaml").write_text(yamlio.dump(package), encoding="utf-8")
    with pytest.raises(ValueError, match="high"):
        delivery.read_delivery(dest)


def test_state_model_keeps_the_selected_isomer_when_its_graph_spelling_changes(
    tmp_path, monkeypatch
):
    ethanol, alias, ether = (
        candidate_state({"C": 2, "H": 6, "O": 1}, 0, structure="smiles:" + graph)
        for graph in ("CCO", "OCC", "COC")
    )
    try:
        structure_key(ethanol)
    except StructureUnavailable as error:
        pytest.skip(str(error))
    coefficients = (3.5, 0, 0, 0, 0, 0, 0)
    model = Thermo(
        coefficients,
        coefficients,
        200,
        1000,
        2000,
        phase="gas",
        standard_pressure_Pa=100000,
        tier="reviewed",
        review_scope=("thermochemical_model",),
    )
    catalog = EvidenceCatalog(state_records=(StateRecord("ethanol fixture", alias, thermo=model),))
    monkeypatch.setattr(EvidenceCatalog, "load_paths", lambda *args: catalog)
    path, dest = tmp_path / "config.yaml", tmp_path / "handoff"
    path.write_text(
        yamlio.dump(
            {
                "case": {"gases": ["C2H6O"], "structures": {"C2H6O": "CCO"}},
                "exploration": {"families": []},
                "assessments": [],
                "delivery": {
                    "quantities": {
                        "targets": {
                            "fit": {"target": ethanol.id, "quantity": "thermochemical_model"}
                        }
                    }
                },
                "output": {"directory": "run"},
            }
        ),
        encoding="utf-8",
    )
    result = run(Config.load(path))
    assert result.complete
    delivery.write_delivery(result.directory, dest)
    accepted = delivery.read_delivery(dest)
    (value,) = accepted["quantities"].values()
    (source,) = value["sources"].values()
    assert source["target"] == alias.id
    binding = source["quantities"]["thermochemical_model"]["binding"]

    def unavailable():
        raise StructureUnavailable("standalone reader has no structure engine")

    with monkeypatch.context() as isolated:
        isolated.setattr("reactgen.structure._chem", unavailable)
        assert delivery.read_delivery(dest) == accepted
        source["target"] = binding["declared"] = ether.id
        (dest / "delivery.yaml").write_text(yamlio.dump(accepted), encoding="utf-8")
        with pytest.raises(ValueError, match="graph decision"):
            delivery.read_delivery(dest)
    # Even a claimed archived correspondence can be disproved by the structures.
    binding["graph_decision"][ether.id] = binding["graph_decision"].pop(alias.id)
    (dest / "delivery.yaml").write_text(yamlio.dump(accepted), encoding="utf-8")
    with pytest.raises(ValueError, match="source molecular structure"):
        delivery.read_delivery(dest)


def test_constant_cross_section_retains_native_units_without_an_asset(tmp_path):
    registry = tmp_path / "registry"
    shutil.copytree("registry", registry)
    channel = registry / "reactions/electron/e__H.yaml"
    data = yamlio.load(channel.read_bytes())
    curve = data["channels"][0]["data"]["datasets"][0]
    del curve["asset"]
    curve.update(
        form="constant",
        parameters={"value": 2e-18},
        unit="cm2",
        source_declaration={},
        source={"citation": "constant fixture"},
    )
    channel.write_text(yamlio.dump(data), encoding="utf-8")
    result = _hydrogen(tmp_path, registry, {"per_reaction": ["cross_section"]})
    assert result.complete
    dest = tmp_path / "delivery"
    delivery.write_delivery(result.directory, dest)
    (value,) = delivery.read_delivery(dest)["quantities"].values()
    assert value["unit"] == "m2"
    assert value["curve"]["unit"] == "cm2"
    assert value["curve"]["parameters"] == {"value": 2e-18}
    assert not (dest / "assets").exists()


def test_group_members_keep_identity_and_only_declared_closure_reaches_the_package(tmp_path):
    path = tmp_path / "config.yaml"
    path.write_text(
        yamlio.dump(
            {
                "case": {
                    "gases": ["Ar"],
                    "supplies": ["Ar+", "O@1D2", "Ar@4s;scope=group"],
                    "environment": {"gas_temperature_K": 300},
                    "explicit_reactions": [
                        {
                            "equation": "Ar+ + O@1D2 -> Ar+ + O@3P;scope=group",
                            "process": "level_transfer",
                        }
                    ],
                },
                "exploration": {
                    "families": ["ion"],
                    "processes": ["level_transfer"],
                    "limits": {"max_atoms": 1, "max_depth": 1},
                },
                "assessments": [
                    {"layer": "state"},
                    {"layer": "energy"},
                    {
                        "layer": "collision",
                        "single": {"collision_energy_eV": 6, "collision_energy_frame": "com"},
                    },
                ],
                "data": {"initial": [str(Path("registry").resolve())]},
                "output": {"directory": "run"},
                "delivery": {"quantities": {}, "level_resolution": "group"},
            }
        ),
        encoding="utf-8",
    )
    result = run(Config.load(path))
    dest = tmp_path / "package"
    delivery.write_delivery(result.directory, dest)
    package = delivery.read_delivery(dest)
    states = {row["id"]: row for row in package["states"]}
    oxygen = states["O@3P;scope=group"]
    argon = states["Ar@4s;scope=group"]
    assert oxygen["membership_source"]["source"]["record_id"] == "A7"
    assert oxygen["complete_membership_record"].startswith("record-ref:")
    assert "complete_membership_record" not in argon
    assert set(oxygen["members"] + argon["members"]) <= states.keys()
    assert set(oxygen["members"]).isdisjoint(package["supply_state_ids"])
