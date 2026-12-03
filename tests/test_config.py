from wingman.config import load_env


def test_load_env_keeps_existing_values_and_skips_comments(tmp_path, monkeypatch):
    env = tmp_path / ".env"
    env.write_text("#NCBI_EMAIL=commented\nNCBI_API_KEY=from_file\nWINGMAN_CACHE_DIR=/from/file\n")
    monkeypatch.setenv("NCBI_API_KEY", "from_shell")
    monkeypatch.delenv("NCBI_EMAIL", raising=False)
    monkeypatch.setenv("WINGMAN_CACHE_DIR", "")
    monkeypatch.delenv("WINGMAN_CACHE_DIR")

    import os
    assert load_env(env) == env
    assert os.environ["NCBI_API_KEY"] == "from_shell"
    assert os.environ["WINGMAN_CACHE_DIR"] == "/from/file"
    assert "NCBI_EMAIL" not in os.environ
    monkeypatch.delenv("WINGMAN_CACHE_DIR")  # load_dotenv set it outside monkeypatch


def test_load_env_missing_file(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert load_env(tmp_path / ".env") is None
