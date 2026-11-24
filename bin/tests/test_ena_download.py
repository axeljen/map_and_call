import gzip
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from urllib.error import URLError

import pytest


ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("ena_download", ROOT / "bin/ena_download.py")
ena = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ena)
ACCESSION = "ERR123456"
FASTQ = gzip.compress(b"@read\nACGT\n+\nIIII\n")


def record():
    return {
        "run_accession": ACCESSION,
        "fastq_ftp": ";".join(
            f"ftp.sra.ebi.ac.uk/vol1/fastq/ERR123/{ACCESSION}_{mate}.fastq.gz"
            for mate in (1, 2)
        ),
        "fastq_md5": ";".join([hashlib.md5(FASTQ).hexdigest()] * 2),
        "fastq_bytes": ";".join([str(len(FASTQ))] * 2),
    }


def mock_responses(monkeypatch, metadata, second=FASTQ):
    requests = []

    def open_url(url, timeout):
        requests.append(url)
        if "/filereport?" in url:
            return io.BytesIO(json.dumps(metadata).encode())
        return io.BytesIO(second if "_2.fastq.gz" in url else FASTQ)

    monkeypatch.setattr(ena, "urlopen", open_url)
    return requests


def test_download_validates_and_publishes_both_mates(tmp_path, monkeypatch):
    metadata = record()
    metadata["fastq_ftp"] = ";".join(reversed(metadata["fastq_ftp"].split(";")))
    requests = mock_responses(monkeypatch, [metadata])
    ena.download(ACCESSION, tmp_path)
    assert len(requests) == 3
    assert all(url.startswith("https://") for url in requests)
    assert {file.name for file in tmp_path.iterdir()} == {
        f"{ACCESSION}_1.fastq.gz", f"{ACCESSION}_2.fastq.gz",
    }
    for file in tmp_path.iterdir():
        assert file.read_bytes() == FASTQ


@pytest.mark.parametrize("problem", ["unavailable", "single", "wrong_run", "wrong_layout", "invalid_json",
                                   "md5", "size", "network", "connection_reset"])
def test_ena_failure_logs_fallback_and_removes_partial_files(tmp_path, monkeypatch, capsys, problem):
    metadata = record()
    payload = [metadata]
    second = FASTQ
    if problem == "unavailable":
        payload = []
    elif problem == "single":
        metadata["fastq_ftp"] = metadata["fastq_ftp"].split(";")[0]
    elif problem == "wrong_run":
        metadata["run_accession"] = "ERR999"
    elif problem == "wrong_layout":
        metadata["fastq_ftp"] = metadata["fastq_ftp"].replace("_2.fastq.gz", ".fastq.gz")
    elif problem == "md5":
        second = bytes([FASTQ[0] ^ 1]) + FASTQ[1:]
    elif problem == "size":
        second = FASTQ[:-1]
    mock_responses(monkeypatch, payload, second)
    if problem == "invalid_json":
        monkeypatch.setattr(ena, "urlopen", lambda *args, **kwargs: io.BytesIO(b"not json"))
    elif problem == "network":
        def unavailable(*args, **kwargs):
            raise URLError("connection failed")
        monkeypatch.setattr(ena, "urlopen", unavailable)
    elif problem == "connection_reset":
        class InterruptedResponse(io.BytesIO):
            def read(self, *args):
                raise ConnectionResetError("connection reset during download")
        def interrupted(url, timeout):
            if "/filereport?" in url:
                return io.BytesIO(json.dumps(payload).encode())
            return InterruptedResponse()
        monkeypatch.setattr(ena, "urlopen", interrupted)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["ena_download.py", ACCESSION])
    ena.main()
    assert "falling back to SRA Toolkit" in capsys.readouterr().err
    assert {file.name for file in tmp_path.iterdir()} == {"ena_failed.txt"}
    assert ACCESSION in (tmp_path / "ena_failed.txt").read_text()


def test_local_storage_failure_does_not_trigger_sra_fallback(tmp_path, monkeypatch):
    mock_responses(monkeypatch, [record()])
    def no_space(*args, **kwargs):
        raise OSError("No space left on device")
    monkeypatch.setattr(ena.tempfile, "TemporaryDirectory", no_space)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["ena_download.py", ACCESSION])
    with pytest.raises(OSError, match="No space left"):
        ena.main()
    assert not (tmp_path / "ena_failed.txt").exists()


@pytest.mark.parametrize("fallback", [False, True])
def test_nextflow_routes_only_failed_runs_to_sra(tmp_path, fallback):
    if not shutil.which("nextflow"):
        pytest.skip("Download routing test requires Nextflow on PATH")
    mock_bin = tmp_path / "mock_bin"
    mock_bin.mkdir()
    provider = mock_bin / "provider"
    provider.write_text(f"""#!{sys.executable}
import gzip
import hashlib
import io
import json
from pathlib import Path
import runpy
import sys
from urllib.parse import parse_qs, urlsplit
import urllib.request

name = Path(sys.argv[0]).name
args = sys.argv[1:]
if name == "python3":
    payload = gzip.compress(b"@ena\\nACGT\\n+\\nIIII\\n")
    def open_url(url, timeout):
        if "/filereport?" in url:
            accession = parse_qs(urlsplit(url).query)["accession"][0]
            records = [] if accession == "ERR2" else [{{
                "run_accession": accession,
                "fastq_ftp": ";".join(f"ftp.sra.ebi.ac.uk/vol1/fastq/{{accession}}_{{mate}}.fastq.gz" for mate in (1, 2)),
                "fastq_md5": ";".join([hashlib.md5(payload).hexdigest()] * 2),
                "fastq_bytes": ";".join([str(len(payload))] * 2),
            }}]
            return io.BytesIO(json.dumps(records).encode())
        return io.BytesIO(payload)
    urllib.request.urlopen = open_url
    sys.argv = args
    runpy.run_path(args[0], run_name="__main__")
elif name == "prefetch":
    assert args[0] == "ERR2"
    output = Path(args[args.index("-O") + 1]) / args[0]
    output.mkdir()
    (output / "ERR2.sra").write_text("archive")
elif name == "fasterq-dump":
    assert Path(args[0]).name == "ERR2"
    output = Path(args[args.index("-O") + 1])
    for mate in (1, 2):
        (output / f"ERR2_{{mate}}.fastq").write_text("@sra\\nACGT\\n+\\nIIII\\n")
elif name == "pigz":
    sys.stdout.buffer.write(gzip.compress(Path(args[-1]).read_bytes()))
else:
    raise ValueError(name)
""")
    provider.chmod(0o755)
    for tool in ("python3", "prefetch", "fasterq-dump", "pigz"):
        (mock_bin / tool).symlink_to(provider)
    inputs = "tuple('ena', 'lane1', 1, 'lib1', 'ERR1')"
    if fallback:
        inputs += ", tuple('sra', 'lane2', 2, 'lib2', 'ERR2')"
    (tmp_path / "routing.nf").write_text(f"""
include {{ DOWNLOAD_READS }} from '{ROOT}/subworkflows/download_reads'
workflow {{
    DOWNLOAD_READS(Channel.of({inputs}))
    DOWNLOAD_READS.out.fastq_files.view {{ "READS=${{it[0]}}|${{it[1]}}|${{it[2]}}|${{it[3]}}" }}
}}
""")
    (tmp_path / "routing.config").write_text(f"""
params.use_scratch = false
params.scratch_dir = null
process.executor = 'local'
process.cpus = 1
process.memory = '512 MB'
env.PATH = '{mock_bin}:{ROOT}/bin:' + System.getenv('PATH')
""")
    result = subprocess.run(
        ["nextflow", "-C", "routing.config", "run", "routing.nf", "-ansi-log", "false"],
        cwd=tmp_path, env=dict(os.environ, NXF_OFFLINE="true"),
        text=True, capture_output=True, timeout=180,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert result.stdout.count("READS=ena|lane1|1|lib1") == 1
    assert result.stdout.count("READS=sra|lane2|2|lib2") == int(fallback)
    sra_commands = [
        command for command in (tmp_path / "work").glob("*/*/.command.sh")
        if "fasterq-dump" in command.read_text()
    ]
    assert len(sra_commands) == int(fallback)
    fastqs = list((tmp_path / "work").glob("*/*/*.fastq.gz"))
    assert len(fastqs) == (4 if fallback else 2)
    for file in fastqs:
        expected = "@sra" if file.name.startswith("ERR2") else "@ena"
        with gzip.open(file, "rt") as handle:
            assert handle.read().startswith(expected)
    assert not list((tmp_path / "work").glob("*/*/ena-download.*"))
    assert not list((tmp_path / "work").glob("*/*/map-and-call.*"))
