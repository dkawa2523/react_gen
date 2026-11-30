"""Selected workflow results remain useful after separation from their evidence directory."""

import shutil
from hashlib import sha256
from pathlib import Path

import pytest

from reactgen import delivery, export, yamlio
from reactgen.chemistry import parse_state_id
from reactgen.cli import main
from reactgen.evidence import EvidenceCatalog
from reactgen.records import Property, StateRecord, Thermo
from reactgen_workflow import runner
from reactgen_workflow.config import Config
from reactgen_workflow.runner import run


def _hydrogen(tmp_path, registry, requirements, out="run", *, views=()):
    config = yamlio.load(Path("cases/h_ionization/config.yaml").read_bytes())
    config.update(
        evidence=[str(registry.resolve())],
        requirements=requirements,
        output={"directory": out, "views": list(views)},
    )
    path = tmp_path / "config.yaml"
    path.write_text(yamlio.dump(config), encoding="utf-8")
    return run(Config.load(path))


def test_selected_curve_is_movable_checksummed_and_preserves_the_original_notice(tmp_path):
    registry = tmp_path / "registry"
    shutil.copytree("registry", registry)
    result = _hydrogen(tmp_path, registry, {"reactions": ["cross_section"]})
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
        == sha256((result.directory / "result/result.yaml").read_bytes()).hexdigest()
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
    altered = yamlio.load(original_manifest)
    (altered_value,) = altered["quantities"].values()
    altered_curve = altered_value["curve"]
    altered_curve["validity"] = {**altered_curve["validity"], "minimum": 13.6}
    document.write_text(yamlio.dump(altered), encoding="utf-8")
    with pytest.raises(ValueError, match="curve contradicts its selected source"):
        delivery.read_delivery(moved)
    document.write_bytes(original_manifest)
    (moved / curve["asset"]["path"]).write_bytes(b"modified after export")
    with pytest.raises(ValueError, match="checksum"):
        delivery.read_delivery(moved)


def test_pending_branch_only_delivers_a_curve_if_independently_requested(tmp_path):
    required = {"reactions": ["cross_section", "rate_coefficient"]}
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
    monkeypatch.setattr(runner, "view", failed)
    with pytest.raises(export.PartialOutputError):
        _hydrogen(
            tmp_path,
            Path("registry"),
            {"reactions": ["cross_section"]},
            views=({"kind": "network"},),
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
                "case": {"gases": ["Ar"], "screening": {"families": [], "layers": []}},
                "requirements": {
                    "targets": {
                        q: {"target": state.id, "quantity": q}
                        for q in ("mass_amu", "thermochemical_model")
                    }
                },
                "output": {"directory": "run"},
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
    del thermal["model"]["high"]
    (dest / "delivery.yaml").write_text(yamlio.dump(package), encoding="utf-8")
    with pytest.raises(ValueError, match="high"):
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
    result = _hydrogen(tmp_path, registry, {"reactions": ["cross_section"]})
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
                    "supplies": ["Ar+", "O@1D2"],
                    "reactions": [
                        {
                            "equation": "Ar+ + O@1D2 -> Ar+ + O@3P;scope=group",
                            "process": "level_transfer",
                        }
                    ],
                    "screening": {
                        "families": ["ion"],
                        "processes": ["level_transfer"],
                        "layers": ["state", "energy"],
                    },
                    "conditions": {
                        "gas_temperature_K": 300,
                        "collision_energy_eV": 6,
                        "collision_energy_frame": "com",
                    },
                    "limits": {"max_atoms": 1, "max_depth": 1},
                },
                "evidence": [str(Path("registry").resolve())],
                "requirements": {},
                "output": {"directory": "run", "selection": {"level_resolution": "group"}},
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
