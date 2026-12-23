from fastapi.testclient import TestClient

from dockassist.app import app, resolve_bind


client = TestClient(app)


def test_health_check_path_is_available():
    response = client.get("/api/health")
    assert response.status_code == 200
    assert response.json()["status"] == "ok"
    assert response.json()["version"] == "2.0.0"


def test_resolve_bind_defaults_to_localhost(monkeypatch):
    monkeypatch.delenv("HOST", raising=False)
    monkeypatch.delenv("PORT", raising=False)
    assert resolve_bind() == ("127.0.0.1", 8000)


def test_resolve_bind_uses_all_interfaces_when_port_is_set(monkeypatch):
    monkeypatch.delenv("HOST", raising=False)
    monkeypatch.setenv("PORT", "10000")
    assert resolve_bind() == ("0.0.0.0", 10000)


def test_resolve_bind_honours_explicit_host(monkeypatch):
    monkeypatch.setenv("HOST", "127.0.0.1")
    monkeypatch.setenv("PORT", "10000")
    assert resolve_bind() == ("127.0.0.1", 10000)
