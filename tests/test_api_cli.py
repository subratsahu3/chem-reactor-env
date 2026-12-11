"""Tests for FastAPI endpoints and CLI commands."""

from fastapi.testclient import TestClient

from chemsim.api import app
from chemsim.cli import main

client = TestClient(app)


def test_api_health_and_ui():
    r = client.get("/api/health")
    assert r.status_code == 200
    assert r.json()["status"] == "ok"
    assert r.json()["presets_count"] >= 11

    home = client.get("/")
    assert home.status_code == 200
    assert "ChemSimLab" in home.text


def test_api_balance_thermo_simulate_sweep():
    bal = client.post("/api/balance", json={"equation": "Fe + O2 -> Fe2O3"})
    assert bal.status_code == 200
    assert bal.json()["formatted"] == "4 Fe + 3 O2 -> 2 Fe2O3"

    th = client.post(
        "/api/thermo",
        json={"equation": "CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(g)", "temperature_k": 298.15},
    )
    assert th.status_code == 200
    assert th.json()["delta_h_t_kj"] < -700.0

    sim = client.post(
        "/api/simulate",
        json={
            "reactions": [{"equation": "H2(g) + I2(g) <=> 2 HI(g)", "pre_exp_a": 100.0, "ea_kj": 20.0}],
            "initial_concentrations": {"H2(g)": 1.0, "I2(g)": 1.0, "HI(g)": 0.0},
            "t_end_s": 10.0,
        },
    )
    assert sim.status_code == 200
    assert sim.json()["concentrations"]["HI(g)"][-1] > 0.1

    sw = client.post(
        "/api/sweep",
        json={
            "simulation": {
                "reactions": [{"equation": "A -> B", "pre_exp_a": 1.0e3, "ea_kj": 30.0, "auto_balance": False}],
                "initial_concentrations": {"A": 1.0, "B": 0.0},
                "t_end_s": 10.0,
            },
            "parameter": "temperature_k",
            "values": [280.0, 340.0],
            "target_species": "B",
        },
    )
    assert sw.status_code == 200
    pts = sw.json()["points"]
    assert pts[1]["target_final"] > pts[0]["target_final"]


def test_cli_commands(capsys):
    assert main(["presets"]) == 0
    assert main(["balance", "Fe + O2 -> Fe2O3", "--json"]) == 0
    assert main(["thermo", "N2(g) + 3 H2(g) <=> 2 NH3(g)", "--T", "500"]) == 0
    assert main(["simulate", "--preset", "haber_bosch", "--json"]) == 0
    out = capsys.readouterr().out
    assert "NH3(g)" in out
